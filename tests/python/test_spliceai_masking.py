"""Masked custom SpliceAI columns: splice-site table builder and the row-transcript mask.

Synthetic transcripts only (public-style IDs used as labels, no patient data).
T1  chr1 '+'  exons 100-200, 300-400, 500-600   acceptors 300,500  donors 200,400  (TSS 100 and TES 600 are not sites)
T2  chr1 '-'  exons 1100-1200, 1300-1400, 1500-1600; transcript order is 1500-1600 first
              acceptors 1400,1200 (genomic end of exons 2..n)  donors 1500,1300 (genomic start of exons 1..n-1)
T3  chr1 '+'  single exon 2000-2100
"""
import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src/python"))
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src/python/parsing"))
import build_splice_boundary_table as bsb  # noqa: E402
from modules import splicing as sp  # noqa: E402


def gtf_line(chrom, start, end, strand, tid, gid, kind="exon"):
    return f'{chrom}\tHAVANA\t{kind}\t{start}\t{end}\t.\t{strand}\t.\tgene_id "{gid}"; transcript_id "{tid}";\n'


GTF = "".join([
    "#comment\n",
    gtf_line("chr1", 100, 600, "+", "ENST0001.5", "ENSG0001.2", "transcript"),
    gtf_line("chr1", 500, 600, "+", "ENST0001.5", "ENSG0001.2"),      # exons deliberately out of order
    gtf_line("chr1", 100, 200, "+", "ENST0001.5", "ENSG0001.2"),
    gtf_line("chr1", 300, 400, "+", "ENST0001.5", "ENSG0001.2"),
    gtf_line("chr1", 1100, 1200, "-", "ENST0002.1", "ENSG0002.1"),
    gtf_line("chr1", 1300, 1400, "-", "ENST0002.1", "ENSG0002.1"),
    gtf_line("chr1", 1500, 1600, "-", "ENST0002.1", "ENSG0002.1"),
    gtf_line("chr1", 2000, 2100, "+", "ENST0003.1", "ENSG0003.1"),
])


@pytest.fixture(scope="module")
def table(tmp_path_factory):
    d = tmp_path_factory.mktemp("sb")
    gtf, out = d / "t.gtf", d / "sb.tsv.gz"
    gtf.write_text(GTF)
    bsb.main(["--gtf", str(gtf), "--out", str(out)])
    return out


def run_mask(rows, table_path):
    df = pd.DataFrame(rows)
    return sp.mask_spliceai_custom(df, sp.load_splice_boundaries(str(table_path)))


def entry(feature, pos, ds, dp, chrom="chr1", raw_max=None):
    """One scored row; ds and dp are (AG, AL, DG, DL)."""
    r = {"Locus": f"{chrom}:{pos}-A-G", "Feature": feature, "spliceai_custom_MAX": max(ds) if raw_max is None else raw_max}
    for k, d, p in zip(("AG", "AL", "DG", "DL"), ds, dp):
        r[f"spliceai_custom_DS_{k}"], r[f"spliceai_custom_DP_{k}"] = d, p
    return r


# ------------------------------------------------------------------ builder
def test_builder_sites_follow_strand_and_exclude_tss_tes(table):
    t = pd.read_csv(table, sep="\t", dtype=str, keep_default_na=False).set_index("transcript_id")
    assert (t.loc["ENST0001", "acceptors"], t.loc["ENST0001", "donors"]) == ("300,500", "200,400")
    assert (t.loc["ENST0002", "acceptors"], t.loc["ENST0002", "donors"]) == ("1200,1400", "1300,1500")
    assert (t.loc["ENST0003", "acceptors"], t.loc["ENST0003", "donors"], t.loc["ENST0003", "n_exons"]) == ("", "", "1")
    assert (t.loc["ENST0001", "transcript_version"], t.loc["ENST0001", "gene_id"], t.loc["ENST0001", "n_exons"]) == ("5", "ENSG0001", "3")


def test_builder_manifest_and_reproducible_gzip(table, tmp_path):
    m = json.loads(Path(str(table) + ".manifest.json").read_text())
    assert (m["transcripts"], m["single_exon"]) == (3, 1) and len(m["gtf_sha256"]) == 64
    assert m["out_sha256"] == bsb.sha256(str(table))
    again = tmp_path / "again.tsv.gz"
    bsb.main(["--gtf", m["gtf"], "--out", str(again)])
    assert bsb.sha256(str(again)) == m["out_sha256"]


def test_builder_refuses_ambiguous_unversioned_ids(tmp_path):
    gtf = tmp_path / "dup.gtf"
    gtf.write_text(gtf_line("chrX", 10, 20, "+", "ENST0009.1", "G1") + gtf_line("chrX", 10, 20, "+", "ENST0009.1_PAR_Y", "G1"))
    with pytest.raises(SystemExit):
        bsb.main(["--gtf", str(gtf), "--out", str(tmp_path / "o.tsv")])


def test_loader_rejects_missing_columns_and_duplicates(tmp_path):
    bad = tmp_path / "bad.tsv"
    bad.write_text("transcript_id\tchrom\nENST1\tchr1\n")
    with pytest.raises(ValueError, match="lacks columns"):
        sp.load_splice_boundaries(str(bad))
    dup = tmp_path / "dup.tsv"
    dup.write_text("transcript_id\tchrom\tacceptors\tdonors\nENST1\tchr1\t\t\nENST1\tchr1\t\t\n")
    with pytest.raises(ValueError, match="repeats"):
        sp.load_splice_boundaries(str(dup))


# ------------------------------------------------------------------ masking
def cols(out, i=0):
    return [out[f"spliceai_custom_masked_{k}"].iloc[i] for k in ("DS_AG", "DS_AL", "DS_DG", "DS_DL", "MAX")]


def test_loss_on_annotated_site_is_kept_and_off_site_loss_is_zeroed(table):
    # T1 donor 200 and acceptor 300 are real sites; pos 195: DP_DL=5 -> 200 (site), DP_AL=105 -> 300 (site)
    out = run_mask([entry("ENST0001", 195, (0, 0.9, 0, 0.8), (0, 105, 0, 5)),
                    entry("ENST0001", 195, (0, 0.9, 0, 0.8), (0, 107, 0, 7))], table)    # 302 / 202: no site
    assert cols(out, 0) == [0.0, 0.9, 0.0, 0.8, 0.9]
    assert cols(out, 1) == [0.0, 0.0, 0.0, 0.0, 0.0] and out["spliceai_custom_masked_status"].iloc[1] == "masked"


def test_gain_on_annotated_site_is_zeroed_and_cryptic_gain_is_kept(table):
    out = run_mask([entry("ENST0001", 295, (0.7, 0, 0.6, 0), (5, 0, 105, 0)),     # AG at 300 (acceptor), DG at 400 (donor)
                    entry("ENST0001", 295, (0.7, 0, 0.6, 0), (8, 0, 108, 0))], table)   # 303 / 403: cryptic
    assert cols(out, 0) == [0.0, 0.0, 0.0, 0.0, 0.0]
    assert cols(out, 1) == [0.7, 0.0, 0.6, 0.0, 0.7]


def test_acceptor_and_donor_are_not_interchangeable(table):
    # AL landing on the donor 200 and DL landing on the acceptor 300 are not valid losses
    out = run_mask([entry("ENST0001", 195, (0, 0.9, 0, 0.8), (0, 5, 0, 105))], table)
    assert cols(out) == [0.0, 0.0, 0.0, 0.0, 0.0]


def test_tss_and_tes_are_not_splice_sites(table):
    # T1 exon 1 start (100, TSS) and last exon end (600, TES): a loss there is not a splice-site loss
    out = run_mask([entry("ENST0001", 95, (0, 0.9, 0, 0), (0, 5, 0, 0)),
                    entry("ENST0001", 595, (0, 0, 0, 0.9), (0, 0, 0, 5))], table)
    assert cols(out, 0)[1] == 0.0 and cols(out, 1)[3] == 0.0
    assert set(out["spliceai_custom_masked_status"]) == {"masked"}


def test_minus_strand_uses_transcript_order(table):
    # T2 '-': acceptors 1200,1400; donors 1300,1500. AL at 1400, DL at 1300 are sites; AL at 1300 and DL at 1400 are not.
    ok = entry("ENST0002", 1395, (0, 0.8, 0, 0.7), (0, 5, 0, -95))
    swapped = entry("ENST0002", 1395, (0, 0.8, 0, 0.7), (0, -95, 0, 5))
    out = run_mask([ok, swapped], table)
    assert cols(out, 0) == [0.0, 0.8, 0.0, 0.7, 0.8]
    assert cols(out, 1) == [0.0, 0.0, 0.0, 0.0, 0.0]


def test_negative_dp_and_single_exon_transcript(table):
    out = run_mask([entry("ENST0001", 405, (0, 0, 0, 0.9), (0, 0, 0, -5)),         # donor 400 upstream of the variant
                    entry("ENST0003", 2050, (0.4, 0.9, 0.5, 0.8), (3, 3, 3, 3))], table)
    assert cols(out, 0)[3] == 0.9
    assert cols(out, 1) == [0.4, 0.0, 0.5, 0.0, 0.5]      # no junctions: every loss is zeroed, gains stay


def test_contig_prefix_does_not_matter(table):
    out = run_mask([entry("ENST0001", 195, (0, 0, 0, 0.8), (0, 0, 0, 5), chrom="1"),      # table says chr1
                    entry("ENST0001", 195, (0, 0, 0, 0.8), (0, 0, 0, 5), chrom="chr1"),
                    entry("ENST0001", 195, (0, 0, 0, 0.8), (0, 0, 0, 5), chrom="2")], table)
    assert list(out["spliceai_custom_masked_status"]) == ["masked", "masked", "no_transcript_exons"]
    assert cols(out, 0)[3] == cols(out, 1)[3] == 0.8


def test_statuses_keep_zero_distinct_from_missing(table):
    rows = [
        entry("ENST0001", 195, (0, 0, 0, 0.8), (0, 0, 0, 7)),                       # scored, masked to 0.0
        entry("ENST9999", 195, (0, 0, 0, 0.8), (0, 0, 0, 5)),                       # transcript not in the table
        entry("ENST0001", 195, (0, 0, 0, 0.8), (0, 0, 0, 5), chrom="chr2"),         # transcript on another chromosome
        {**entry("ENST0001", 195, (0, 0, 0, 0), (0, 0, 0, 0)), "Feature": None},    # row without transcript
        {**entry("ENST0001", 195, (np.nan,) * 4, (np.nan,) * 4), "spliceai_custom_MAX": np.nan},  # no raw score
        entry("ENST0001.5", 195, (0, 0, 0, 0.8), (0, 0, 0, 5)),                     # versioned Feature
        entry("ENST0001", 195, (0, 0, 0, 0.8), (0, 0, 0, np.nan)),                  # DS without DP: unknown, not zero
    ]
    out = run_mask(rows, table)
    assert list(out["spliceai_custom_masked_status"]) == [
        "masked", "no_transcript_exons", "no_transcript_exons", "no_transcript_exons", "not_covered", "masked", "masked"]
    assert cols(out, 0)[4] == 0.0
    for i in (1, 2, 3, 4):
        assert all(np.isnan(v) for v in cols(out, i))
    assert cols(out, 5)[4] == 0.8
    assert np.isnan(cols(out, 6)[3]) and cols(out, 6)[4] == 0.0 and out["spliceai_custom_masked_DS_DL"].isna().iloc[6]


def test_without_a_table_columns_exist_and_are_not_annotated():
    df = pd.DataFrame([entry("ENST0001", 195, (0, 0, 0, 0.8), (0, 0, 0, 5))])
    out = sp.mask_spliceai_custom(df.copy(), None)
    assert out["spliceai_custom_masked_status"].tolist() == ["not_annotated"]
    assert all(out[c].isna().all() and out[c].dtype == float for c in sp.SPLICEAI_MASKED_COLS)


def test_raw_columns_are_untouched(table):
    rows = [entry("ENST0001", 195, (0.1, 0.2, 0.3, 0.9), (1, 2, 3, 7))]
    before = pd.DataFrame(rows)
    out = run_mask(rows, table)
    pd.testing.assert_frame_equal(out[list(before.columns)], before)


def test_columns_are_float64_and_status_text_for_chunk_concatenation(table):
    out = run_mask([entry("ENST0001", 195, (0, 0, 0, 0.8), (0, 0, 0, 5))], table)
    assert all(out[c].dtype == np.float64 for c in sp.SPLICEAI_MASKED_COLS)
    assert out["spliceai_custom_masked_status"].dtype == object


def test_parse_spliceai_custom_adds_masked_columns_and_keeps_raw(table, tmp_path):
    from modules import gene_identity as gi
    hgnc = tmp_path / "hgnc.tsv"
    hgnc.write_text("hgnc_id\tsymbol\tprev_symbol\talias_symbol\tensembl_gene_id\nHGNC:1\tGENE1\t\t\tENSG0001\n")
    symbol_map = tmp_path / "map.tsv"
    symbol_map.write_text("symbol\tensg\toverlap_bp\trunner_up_ensg\trunner_up_bp\nGENE1\tENSG0001\t1\t\t0\n")
    enst = tmp_path / "enst.tsv"
    enst.write_text("enst\tenst_version\tgene_id\tgene_name\tspip_nm\tspip_symbol\tmatch_type\n")
    identity = gi.GeneIdentity(str(symbol_map), str(hgnc), str(enst))
    df = pd.DataFrame({"Locus": ["chr1:195-A-G"], "SpliceAI": ["G|GENE1|0.00|0.00|0.00|0.80|0|0|0|7"],
                       "Gene": ["ENSG0001"], "SYMBOL": ["GENE1"], "Feature": ["ENST0001"]})
    out = sp.parse_spliceai_custom(df, identity=identity, boundaries=sp.load_splice_boundaries(str(table)))
    assert out["spliceai_custom_MAX"].iloc[0] == pytest.approx(0.8)                  # raw: unchanged
    assert out["spliceai_custom_masked_MAX"].iloc[0] == 0.0                          # DL at 202: not a site
    assert out["spliceai_custom_masked_status"].iloc[0] == "masked"
    assert sp._extract_spliceai_score(out).iloc[0] == pytest.approx(0.8)             # unified score reads the raw column
