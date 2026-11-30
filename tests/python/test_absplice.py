"""annotate_absplice.py lookup, prepare_absplice_scores.py builder, and parse_absplice status (PR-07)."""
import gzip
import os
import sys
import zipfile

import numpy as np
import pandas as pd
import pysam
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
sys.path.insert(0, os.path.join(ROOT, "src/python"))
sys.path.insert(0, os.path.join(ROOT, "src/tools"))
import annotate_absplice as ab  # noqa: E402
import prepare_absplice_scores as prep  # noqa: E402

sys.path.insert(0, os.path.join(ROOT, "src/python/parsing"))
from filter_variants import load_absplice_genes, parse_absplice  # noqa: E402

COLS = [
    "chrom", "pos", "ref", "alt", "gene_id",
    "AbSplice_DNA_Heart_Left_Ventricle", "AbSplice_DNA_max",
]

# Synthetic 1-based GRCh38 rows covering:
# - single-gene SNV in MYBPC3 (chr11:47331717 C>A)
# - real 0.0 LV score with non-zero max in another tissue (chr11:47331720 A>G)
# - multi-gene SNV scored against two overlapping genes (chr2:178527308 C>A)
# - gene in the 19,713 set with NO Heart_Left_Ventricle column (missing LV -> empty string)
CHR11_ROWS = [
    ("chr11", 47331717, "C", "A", "ENSG00000134571", "0.421", "0.421"),
    ("chr11", 47331720, "A", "G", "ENSG00000134571", "0.0", "0.035"),
    ("chr11", 47331750, "G", "T", "ENSG00000285938", "", "0.18"),
]
CHR2_ROWS = [
    ("chr2", 178527308, "C", "A", "ENSG00000155657", "0.25", "0.289"),
    ("chr2", 178527308, "C", "A", "ENSG00000199999", "0.04", "0.11"),
]


def _write_tabix(path, rows):
    plain = str(path)[:-3]
    with open(plain, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    pysam.tabix_compress(plain, str(path), force=True)
    pysam.tabix_index(str(path), seq_col=0, start_col=1, end_col=1, line_skip=1, force=True)


@pytest.fixture
def scores_dir(tmp_path):
    _write_tabix(tmp_path / "chr11.tsv.gz", CHR11_ROWS)
    _write_tabix(tmp_path / "chr2.tsv.gz", CHR2_ROWS)
    genes_path = tmp_path / "covered_genes.tsv"
    genes_path.write_text(
        "gene_id\thas_lv_column\tn_variants\n"
        "ENSG00000134571\t1\t2\n"
        "ENSG00000155657\t1\t1\n"
        "ENSG00000199999\t1\t1\n"
        "ENSG00000285938\t0\t1\n"
    )
    return tmp_path


def test_vcf_lookup_chr_prefix_multigene_indel_absent(tmp_path, scores_dir):
    vcf, out = tmp_path / "in.vcf", tmp_path / "out.vcf"
    header = pysam.VariantHeader()
    for c in ("chr11", "11", "chr2", "chr9"):
        header.add_line(f"##contig=<ID={c},length=250000000>")
    records = [
        ("chr11", 47331717, ("C", "A")),      # exact chr-prefixed SNV
        ("11", 47331717, ("C", "A")),         # unprefixed contig normalizes to chr11
        ("chr11", 47331717, ("C", "T")),      # other ALT at scored position -> absent
        ("chr11", 47331720, ("A", "G")),      # real 0.0 LV score preserved
        ("chr11", 47331750, ("G", "T")),      # gene without LV column -> '.' for LV
        ("chr2", 178527308, ("C", "A")),      # multi-gene SNV -> both ENSG entries preserved
        ("chr11", 47331717, ("CA", "C")),     # indel -> no tag
        ("chr11", 47331717, ("C", "A", "G")), # multiallelic -> no tag
        ("chr9", 1000, ("A", "G")),           # chromosome without file -> no tag
    ]
    with pysam.VariantFile(str(vcf), "w", header=header) as fh:
        for chrom, pos, alleles in records:
            fh.write(fh.new_record(contig=chrom, start=pos - 1, alleles=alleles))

    ab.annotate_absplice_vcf(str(vcf), str(out), str(scores_dir))
    with pysam.VariantFile(str(out)) as fh:
        got = [r.info.get("AbSplice") for r in fh]

    assert got[0] == ("ENSG00000134571|0.421|0.421",)
    assert got[1] == ("ENSG00000134571|0.421|0.421",)
    assert got[2] is None
    assert got[3] == ("ENSG00000134571|0.0|0.035",)
    assert got[4] == ("ENSG00000285938|.|0.18",)
    assert got[5] == ("ENSG00000155657|0.25|0.289", "ENSG00000199999|0.04|0.11")
    assert got[6] is None
    assert got[7] is None
    assert got[8] is None


def test_missing_scores_dir_fails(tmp_path):
    with pytest.raises(FileNotFoundError):
        ab.AbSpliceLookup(str(tmp_path / "does_not_exist"))


def test_parse_absplice_all_states_and_multigene(scores_dir):
    covered = load_absplice_genes(str(scores_dir / "covered_genes.tsv"))
    df = pd.DataFrame([
        # 0: matched SNV in MYBPC3 (versioned Gene stripped to unversioned ENSG)
        {"Locus": "chr11:47331717:C:A", "REF": "C", "ALT": "A", "Gene": "ENSG00000134571.12",
         "AbSplice": "ENSG00000134571|0.421|0.421"},
        # 1: real 0.0 LV score in MYBPC3 -> scored (0.0 is NOT missing)
        {"Locus": "chr11:47331720:A:G", "REF": "A", "ALT": "G", "Gene": "ENSG00000134571",
         "AbSplice": "ENSG00000134571|0.0|0.035"},
        # 2: multi-gene SNV on TTN row (&-joined as vcf_parser_pysam emits) -> picks TTN entry
        {"Locus": "chr2:178527308:C:A", "REF": "C", "ALT": "A", "Gene": "ENSG00000155657",
         "AbSplice": "ENSG00000155657|0.25|0.289&ENSG00000199999|0.04|0.11"},
        # 3: same multi-gene SNV on overlapping gene row (,-joined) -> picks that gene's own entry
        {"Locus": "chr2:178527308:C:A", "REF": "C", "ALT": "A", "Gene": "ENSG00000199999",
         "AbSplice": "ENSG00000155657|0.25|0.289,ENSG00000199999|0.04|0.11"},
        # 4: same SNV on TTN-AS1 row (not in AbSplice entries) -> gene_mismatch, NaN
        {"Locus": "chr2:178527308:C:A", "REF": "C", "ALT": "A", "Gene": "ENSG00000237298",
         "AbSplice": "ENSG00000155657|0.25|0.289&ENSG00000199999|0.04|0.11"},
        # 5: absent SNV in covered gene with LV SpliceMap -> below_cutoff_or_absent, NaN
        {"Locus": "chr11:47331717:C:T", "REF": "C", "ALT": "T", "Gene": "ENSG00000134571",
         "AbSplice": "."},
        # 6: absent SNV in gene outside the 19,713 -> not_covered, NaN
        {"Locus": "chr2:178527309:T:G", "REF": "T", "ALT": "G", "Gene": "ENSG00000237298",
         "AbSplice": np.nan},
        # 7: indel in covered gene -> not_covered, NaN
        {"Locus": "chr11:47331717:CA:C", "REF": "CA", "ALT": "C", "Gene": "ENSG00000134571",
         "AbSplice": "."},
        # 8: covered gene WITHOUT LV SpliceMap column, scored in another tissue -> LV NaN, max kept, not_covered
        {"Locus": "chr11:47331750:G:T", "REF": "G", "ALT": "T", "Gene": "ENSG00000285938",
         "AbSplice": "ENSG00000285938|.|0.18"},
    ])
    res = parse_absplice(df.copy(), covered_genes=covered)

    assert res["AbSplice_status"].tolist() == [
        "scored",
        "scored",
        "scored",
        "scored",
        "gene_mismatch",
        "below_cutoff_or_absent",
        "not_covered",
        "not_covered",
        "not_covered",
    ]
    assert res["AbSplice_LV"].iloc[0] == pytest.approx(0.421)
    assert res["AbSplice_max"].iloc[0] == pytest.approx(0.421)
    assert res["AbSplice_LV"].iloc[1] == 0.0
    assert res["AbSplice_max"].iloc[1] == pytest.approx(0.035)
    assert res["AbSplice_LV"].iloc[2] == pytest.approx(0.25)
    assert res["AbSplice_max"].iloc[2] == pytest.approx(0.289)
    assert res["AbSplice_LV"].iloc[3] == pytest.approx(0.04)
    assert res["AbSplice_max"].iloc[3] == pytest.approx(0.11)
    for idx in (4, 5, 6, 7):
        assert np.isnan(res["AbSplice_LV"].iloc[idx])
        assert np.isnan(res["AbSplice_max"].iloc[idx])
    assert np.isnan(res["AbSplice_LV"].iloc[8])
    assert res["AbSplice_max"].iloc[8] == pytest.approx(0.18)


def test_parse_absplice_skips_without_column():
    res = parse_absplice(pd.DataFrame({"Locus": ["chr1:1:A:G"]}))
    assert list(res.columns) == ["Locus"]


def test_prepare_absplice_scores_from_zip(tmp_path):
    zip_path = tmp_path / "mini.zip"
    with zipfile.ZipFile(zip_path, "w") as zf:
        g1 = (
            "chrom\tpos\tref\talt\tgene_id\tAbSplice_DNA_Heart_Left_Ventricle\tAbSplice_DNA_max\n"
            "chr11\t47331717\tC\tA\tENSG00000134571\t0.421\t0.421\n"
        )
        g2 = (
            "chrom\tpos\tref\talt\tgene_id\tAbSplice_DNA_Testis\tAbSplice_DNA_max\n"
            "chr11\t47331750\tG\tT\tENSG00000285938\t0.18\t0.18\n"
        )
        zf.writestr(
            "AbSplice_DNA_hg38_snvs_high_scores/score_cutoff=0.01/ENSG00000134571.tsv.gz",
            gzip.compress(g1.encode()),
        )
        zf.writestr(
            "AbSplice_DNA_hg38_snvs_high_scores/score_cutoff=0.01/ENSG00000285938.tsv.gz",
            gzip.compress(g2.encode()),
        )

    out_dir = tmp_path / "indexed"
    manifest = prep.build_absplice_index(str(zip_path), str(out_dir), compute_md5=False)
    assert manifest["total_genes"] == 2
    assert manifest["genes_with_lv_column"] == 1
    assert manifest["genes_without_lv_column"] == 1
    assert manifest["total_rows"] == 2

    lookup = ab.AbSpliceLookup(str(out_dir))
    assert lookup.lookup("chr11", 47331717, "C", "A") == [("ENSG00000134571", "0.421", "0.421")]
    assert lookup.lookup("11", 47331750, "G", "T") == [("ENSG00000285938", ".", "0.18")]
    lookup.close()
