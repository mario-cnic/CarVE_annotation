#!/usr/bin/env python3
"""Compare SpliceAI 5k (-d 4999) masking strategies on annotated Module 2 Parquet tables.

Strategies evaluated (all derived post-hoc from mask=0 raw DS_*/DP_*):
  1. raw               : mask=0 (current Module 2 spliceai_custom_MAX)
  2. literal_M1        : exact replica of SpliceAI utils.py:62,186-189 (single nearest
                         dist_exon_bdry from SpliceAI's internal GENCODE v24 grch38.txt)
  3. gencode45_feature : multi-exon GENCODE v45 mask for the row's own transcript (Feature / ENST),
                         strand- and site-type-aware (acceptors vs donors, excluding TSS/TES)
  4. gencode45_gene    : multi-exon GENCODE v45 mask over the union of all annotated splice sites
                         of the row's gene (Gene / ENSG)

Read-only on all input files. Writes a JSON summary to --out-json when given.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

DEFAULT_GRCH38_TXT = "/data_lab_PGP/shared/utils/conda_envs/spliceai_env/lib/python3.10/site-packages/spliceai/annotations/grch38.txt"
DEFAULT_GTF = "/home/mruizp/gencode_build/gencode.v45.annotation.gtf.gz"

NEEDED_COLS = [
    "Locus", "SYMBOL", "Gene", "Feature", "STRAND", "CANONICAL", "MANE_SELECT",
    "Consequence", "intron_offset_signed", "splice_side",
    "spliceai_custom_SYMBOL", "spliceai_custom_match",
    "spliceai_custom_DS_AG", "spliceai_custom_DS_AL",
    "spliceai_custom_DS_DG", "spliceai_custom_DS_DL",
    "spliceai_custom_DP_AG", "spliceai_custom_DP_AL",
    "spliceai_custom_DP_DG", "spliceai_custom_DP_DL",
    "spliceai_custom_MAX",
    "splicevardb_classification", "CLINVAR_SELECTED_CLNSIG",
]


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_spliceai_grch38(path: str) -> dict[str, np.ndarray]:
    """Load SpliceAI's internal grch38.txt: {symbol: sorted 1-based union(exon_starts, exon_ends)}."""
    df = pd.read_csv(path, sep="\t", dtype={"CHROM": object})
    out: dict[str, np.ndarray] = {}
    for name, starts_s, ends_s in zip(df["#NAME"], df["EXON_START"], df["EXON_END"]):
        starts = np.asarray(list(map(int, starts_s.split(",")[:-1])), dtype=np.int64) + 1
        ends = np.asarray(list(map(int, ends_s.split(",")[:-1])), dtype=np.int64)
        out[name] = np.union1d(starts, ends)
    return out


def load_gencode_splice_sites(gtf_path: str) -> tuple[
    dict[str, tuple[frozenset[int], frozenset[int]]],
    dict[str, tuple[frozenset[int], frozenset[int]]],
]:
    """Parse GENCODE GTF (1-based inclusive exons) into acceptor/donor coordinate sets.

    Returns:
      tx_sites  : {ENST_unversioned: (acceptors_set, donors_set)}
      gene_sites: {ENSG_unversioned: (acceptors_set, donors_set)}
    """
    tx_exons: dict[str, list[tuple[int, int]]] = defaultdict(list)
    tx_meta: dict[str, tuple[str, str]] = {}  # enst -> (ensg, strand)

    re_tx = re.compile(r'transcript_id "([^"]+)"')
    re_gene = re.compile(r'gene_id "([^"]+)"')

    opener = gzip.open if gtf_path.endswith(".gz") else open
    with opener(gtf_path, "rt") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            fields = line.split("\t", 8)
            if len(fields) < 9 or fields[2] != "exon":
                continue
            attr = fields[8]
            mt = re_tx.search(attr)
            mg = re_gene.search(attr)
            if not mt or not mg:
                continue
            enst = mt.group(1).partition(".")[0]
            ensg = mg.group(1).partition(".")[0]
            tx_exons[enst].append((int(fields[3]), int(fields[4])))
            if enst not in tx_meta:
                tx_meta[enst] = (ensg, fields[6])

    tx_sites: dict[str, tuple[frozenset[int], frozenset[int]]] = {}
    gene_acc: dict[str, set[int]] = defaultdict(set)
    gene_don: dict[str, set[int]] = defaultdict(set)

    for enst, exons in tx_exons.items():
        ensg, strand = tx_meta[enst]
        if len(exons) < 2:
            tx_sites[enst] = (frozenset(), frozenset())
            continue
        exons.sort()
        if strand == "+":
            # Exon 1..k in genomic order: acceptors = start of exons 2..k; donors = end of exons 1..k-1
            acc = frozenset(s for s, _ in exons[1:])
            don = frozenset(e for _, e in exons[:-1])
        else:
            # '-' strand: transcription high->low; exon 1 is exons[-1], last exon is exons[0].
            # Acceptors = genomic end of exons 0..k-2; donors = genomic start of exons 1..k-1.
            acc = frozenset(e for _, e in exons[:-1])
            don = frozenset(s for s, _ in exons[1:])
        tx_sites[enst] = (acc, don)
        gene_acc[ensg].update(acc)
        gene_don[ensg].update(don)

    gene_sites = {
        ensg: (frozenset(gene_acc[ensg]), frozenset(gene_don[ensg]))
        for ensg in set(gene_acc) | set(gene_don)
    }
    # Ensure single-exon genes still appear in gene_sites as empty sets
    for ensg, _ in tx_meta.values():
        if ensg not in gene_sites:
            gene_sites[ensg] = (frozenset(), frozenset())

    return tx_sites, gene_sites


def parse_pos_from_locus(locus_series: pd.Series) -> np.ndarray:
    """Extract 1-based genomic POS from Locus formatted as 'chr1:12345-A-G' or 'chr1:12345:A:G'."""
    extracted = locus_series.astype(str).str.extract(r"^[^:]+:(\d+)", expand=False)
    return pd.to_numeric(extracted, errors="coerce").to_numpy(dtype=np.float64)


def classify_region(df: pd.DataFrame) -> pd.Series:
    """Coarse genomic region bucket for threshold-shift analysis."""
    cons = df["Consequence"].astype(str)
    off = pd.to_numeric(df["intron_offset_signed"], errors="coerce").abs()
    side = df["splice_side"].astype(str)

    region = np.full(len(df), "other", dtype=object)
    is_intronic = side.isin(["donor", "acceptor"]) & off.notna() & (off > 0)

    # Start with broad buckets, refine to specific ones
    region[cons.str.contains("UTR|utr", regex=True, na=False)] = "UTR"
    region[cons.str.contains("missense|synonymous|stop_|frameshift|inframe_|start_lost|coding_sequence", regex=True, na=False)] = "exonic_coding"
    region[is_intronic & (off > 100)] = "deep_intronic_gt100"
    region[is_intronic & (off > 20) & (off <= 100)] = "proximal_intronic_21_100"
    region[is_intronic & (off >= 3) & (off <= 20)] = "extended_splice_3_20"
    region[cons.str.contains("splice_region_variant", na=False) & ~is_intronic] = "exonic_splice_region"
    region[(is_intronic & (off <= 2)) | cons.str.contains("splice_acceptor_variant|splice_donor_variant", regex=True, na=False)] = "canonical_splice_1_2"
    return pd.Series(region, index=df.index)


def compute_masks(
    df: pd.DataFrame,
    grch38_bdry: dict[str, np.ndarray],
    tx_sites: dict[str, tuple[frozenset[int], frozenset[int]]],
    gene_sites: dict[str, tuple[frozenset[int], frozenset[int]]],
) -> pd.DataFrame:
    """Compute raw, literal_M1, gencode45_feature, and gencode45_gene masked DS and MAX arrays."""
    n = len(df)
    pos_arr = parse_pos_from_locus(df["Locus"])
    ds_ag = pd.to_numeric(df["spliceai_custom_DS_AG"], errors="coerce").to_numpy(dtype=np.float64)
    ds_al = pd.to_numeric(df["spliceai_custom_DS_AL"], errors="coerce").to_numpy(dtype=np.float64)
    ds_dg = pd.to_numeric(df["spliceai_custom_DS_DG"], errors="coerce").to_numpy(dtype=np.float64)
    ds_dl = pd.to_numeric(df["spliceai_custom_DS_DL"], errors="coerce").to_numpy(dtype=np.float64)

    dp_ag = pd.to_numeric(df["spliceai_custom_DP_AG"], errors="coerce").to_numpy(dtype=np.float64)
    dp_al = pd.to_numeric(df["spliceai_custom_DP_AL"], errors="coerce").to_numpy(dtype=np.float64)
    dp_dg = pd.to_numeric(df["spliceai_custom_DP_DG"], errors="coerce").to_numpy(dtype=np.float64)
    dp_dl = pd.to_numeric(df["spliceai_custom_DP_DL"], errors="coerce").to_numpy(dtype=np.float64)

    raw_max = pd.to_numeric(df["spliceai_custom_MAX"], errors="coerce").to_numpy(dtype=np.float64)

    sa_sym = df["spliceai_custom_SYMBOL"].astype(str).tolist()
    feats = df["Feature"].astype(str).str.split(".").str[0].tolist()
    genes = df["Gene"].astype(str).str.split(".").str[0].tolist()

    # Outputs
    lit_max = np.full(n, np.nan, dtype=np.float64)
    lit_al = np.full(n, np.nan, dtype=np.float64)
    lit_dl = np.full(n, np.nan, dtype=np.float64)
    lit_ag = np.full(n, np.nan, dtype=np.float64)
    lit_dg = np.full(n, np.nan, dtype=np.float64)

    feat_max = np.full(n, np.nan, dtype=np.float64)
    feat_al = np.full(n, np.nan, dtype=np.float64)
    feat_dl = np.full(n, np.nan, dtype=np.float64)
    feat_ag = np.full(n, np.nan, dtype=np.float64)
    feat_dg = np.full(n, np.nan, dtype=np.float64)

    gene_max = np.full(n, np.nan, dtype=np.float64)
    gene_al = np.full(n, np.nan, dtype=np.float64)
    gene_dl = np.full(n, np.nan, dtype=np.float64)
    gene_ag = np.full(n, np.nan, dtype=np.float64)
    gene_dg = np.full(n, np.nan, dtype=np.float64)

    # Diagnostic flags
    lit_covered = np.zeros(n, dtype=bool)
    feat_covered = np.zeros(n, dtype=bool)
    gene_covered = np.zeros(n, dtype=bool)
    # Whether AL/DL hits an annotated GENCODE v45 site (gene-level & feature-level)
    al_on_gene_acc = np.zeros(n, dtype=bool)
    dl_on_gene_don = np.zeros(n, dtype=bool)
    al_on_feat_acc = np.zeros(n, dtype=bool)
    dl_on_feat_don = np.zeros(n, dtype=bool)
    ag_on_gene_acc = np.zeros(n, dtype=bool)
    dg_on_gene_don = np.zeros(n, dtype=bool)

    bdry_cache: dict[tuple[str, int], int] = {}

    for i in range(n):
        if np.isnan(raw_max[i]) or np.isnan(pos_arr[i]):
            continue
        pos = int(pos_arr[i])
        ag_v, al_v, dg_v, dl_v = ds_ag[i], ds_al[i], ds_dg[i], ds_dl[i]
        pag, pal, pdg, pdl = dp_ag[i], dp_al[i], dp_dg[i], dp_dl[i]

        # 1. Literal SpliceAI -M 1
        sym = sa_sym[i]
        bdrys = grch38_bdry.get(sym)
        if bdrys is not None and len(bdrys) > 0:
            lit_covered[i] = True
            ck = (sym, pos)
            dist = bdry_cache.get(ck)
            if dist is None:
                # Exact match to utils.py:62: min(np.union1d(...) - pos, key=abs)
                idx = int(np.searchsorted(bdrys, pos))
                if idx == 0:
                    dist = int(bdrys[0]) - pos
                elif idx >= len(bdrys):
                    dist = int(bdrys[-1]) - pos
                else:
                    d_left = int(bdrys[idx - 1]) - pos
                    d_right = int(bdrys[idx]) - pos
                    # Python min(..., key=abs) keeps the first (smaller coordinate) on ties
                    dist = d_left if abs(d_left) <= abs(d_right) else d_right
                bdry_cache[ck] = dist

            l_ag = 0.0 if (not np.isnan(pag) and int(pag) == dist) else ag_v
            l_al = 0.0 if (not np.isnan(pal) and int(pal) != dist) else al_v
            l_dg = 0.0 if (not np.isnan(pdg) and int(pdg) == dist) else dg_v
            l_dl = 0.0 if (not np.isnan(pdl) and int(pdl) != dist) else dl_v
            lit_ag[i], lit_al[i], lit_dg[i], lit_dl[i] = l_ag, l_al, l_dg, l_dl
            lit_max[i] = np.nanmax([l_ag, l_al, l_dg, l_dl])

        # 2. GENCODE v45 Feature (ENST)
        fs = tx_sites.get(feats[i])
        if fs is not None:
            feat_covered[i] = True
            acc, don = fs
            f_ag = 0.0 if (not np.isnan(pag) and (pos + int(pag)) in acc) else ag_v
            hit_al = (not np.isnan(pal)) and ((pos + int(pal)) in acc)
            f_al = al_v if hit_al else 0.0
            f_dg = 0.0 if (not np.isnan(pdg) and (pos + int(pdg)) in don) else dg_v
            hit_dl = (not np.isnan(pdl)) and ((pos + int(pdl)) in don)
            f_dl = dl_v if hit_dl else 0.0
            al_on_feat_acc[i] = hit_al
            dl_on_feat_don[i] = hit_dl
            feat_ag[i], feat_al[i], feat_dg[i], feat_dl[i] = f_ag, f_al, f_dg, f_dl
            feat_max[i] = np.nanmax([f_ag, f_al, f_dg, f_dl])

        # 3. GENCODE v45 Gene (ENSG union)
        gs = gene_sites.get(genes[i])
        if gs is not None:
            gene_covered[i] = True
            acc, don = gs
            hit_ag = (not np.isnan(pag)) and ((pos + int(pag)) in acc)
            hit_al = (not np.isnan(pal)) and ((pos + int(pal)) in acc)
            hit_dg = (not np.isnan(pdg)) and ((pos + int(pdg)) in don)
            hit_dl = (not np.isnan(pdl)) and ((pos + int(pdl)) in don)
            g_ag = 0.0 if hit_ag else ag_v
            g_al = al_v if hit_al else 0.0
            g_dg = 0.0 if hit_dg else dg_v
            g_dl = dl_v if hit_dl else 0.0
            ag_on_gene_acc[i] = hit_ag
            al_on_gene_acc[i] = hit_al
            dg_on_gene_don[i] = hit_dg
            dl_on_gene_don[i] = hit_dl
            gene_ag[i], gene_al[i], gene_dg[i], gene_dl[i] = g_ag, g_al, g_dg, g_dl
            gene_max[i] = np.nanmax([g_ag, g_al, g_dg, g_dl])

    return pd.DataFrame({
        "raw_MAX": raw_max,
        "raw_AG": ds_ag, "raw_AL": ds_al, "raw_DG": ds_dg, "raw_DL": ds_dl,
        "literal_M1_MAX": lit_max,
        "literal_M1_AG": lit_ag, "literal_M1_AL": lit_al, "literal_M1_DG": lit_dg, "literal_M1_DL": lit_dl,
        "gencode45_feature_MAX": feat_max,
        "gencode45_feature_AG": feat_ag, "gencode45_feature_AL": feat_al, "gencode45_feature_DG": feat_dg, "gencode45_feature_DL": feat_dl,
        "gencode45_gene_MAX": gene_max,
        "gencode45_gene_AG": gene_ag, "gencode45_gene_AL": gene_al, "gencode45_gene_DG": gene_dg, "gencode45_gene_DL": gene_dl,
        "lit_covered": lit_covered, "feat_covered": feat_covered, "gene_covered": gene_covered,
        "al_on_gene_acc": al_on_gene_acc, "dl_on_gene_don": dl_on_gene_don,
        "al_on_feat_acc": al_on_feat_acc, "dl_on_feat_don": dl_on_feat_don,
        "ag_on_gene_acc": ag_on_gene_acc, "dg_on_gene_don": dg_on_gene_don,
    }, index=df.index)


def pick_canonical_rows(df: pd.DataFrame) -> pd.Series:
    """Boolean mask picking 1 row per (Locus, Gene): MANE_SELECT > CANONICAL=='YES' > first."""
    has_mane = df["MANE_SELECT"].notna() & ~df["MANE_SELECT"].astype(str).isin(["", ".", "nan", "None"])
    is_canon = df["CANONICAL"].astype(str).eq("YES")
    rank = np.where(has_mane, 0, np.where(is_canon, 1, 2))
    tmp = pd.DataFrame({"Locus": df["Locus"], "Gene": df["Gene"], "rank": rank}, index=df.index)
    chosen_idx = tmp.sort_values("rank", kind="mergesort").drop_duplicates(["Locus", "Gene"]).index
    mask = pd.Series(False, index=df.index)
    mask.loc[chosen_idx] = True
    return mask


def binary_metrics(y_true: np.ndarray, scores: np.ndarray, thresholds=(0.2, 0.5, 0.8)) -> dict:
    valid = ~np.isnan(scores)
    yt = y_true[valid]
    sc = scores[valid]
    pos = int((yt == 1).sum())
    neg = int((yt == 0).sum())
    out = {"n": int(len(yt)), "pos": pos, "neg": neg, "thresholds": {}}
    # AUROC via rank sum (Mann-Whitney U)
    if pos > 0 and neg > 0:
        ranks = pd.Series(sc).rank(method="average").to_numpy()
        u = ranks[yt == 1].sum() - pos * (pos + 1) / 2.0
        out["auroc"] = round(float(u / (pos * neg)), 4)
    for thr in thresholds:
        pred = sc >= thr
        tp = int((pred & (yt == 1)).sum())
        fp = int((pred & (yt == 0)).sum())
        fn = int((~pred & (yt == 1)).sum())
        tn = int((~pred & (yt == 0)).sum())
        sens = tp / (tp + fn) if (tp + fn) else 0.0
        spec = tn / (tn + fp) if (tn + fp) else 0.0
        prec = tp / (tp + fp) if (tp + fp) else 0.0
        f1 = 2 * prec * sens / (prec + sens) if (prec + sens) else 0.0
        out["thresholds"][str(thr)] = {
            "tp": tp, "fp": fp, "fn": fn, "tn": tn,
            "sens": round(sens, 4), "spec": round(spec, 4),
            "prec": round(prec, 4), "f1": round(f1, 4),
        }
    return out


def summarize_table(
    name: str,
    path: str,
    grch38_bdry: dict[str, np.ndarray],
    tx_sites: dict[str, tuple[frozenset[int], frozenset[int]]],
    gene_sites: dict[str, tuple[frozenset[int], frozenset[int]]],
) -> dict:
    pf = pq.ParquetFile(path)
    avail = set(pf.schema_arrow.names)
    cols = [c for c in NEEDED_COLS if c in avail]
    df = pd.read_parquet(path, columns=cols)
    # Keep only rows with a SpliceAI custom score
    scored = df[pd.to_numeric(df["spliceai_custom_MAX"], errors="coerce").notna()].copy()
    res = compute_masks(scored, grch38_bdry, tx_sites, gene_sites)
    scored["region"] = classify_region(scored)
    canon_mask = pick_canonical_rows(scored)

    strategies = ["raw", "literal_M1", "gencode45_feature", "gencode45_gene"]

    # Sanity check: high-confidence losses (>=0.5) hitting annotated GENCODE v45 splice sites by strand
    sanity = {}
    strand_num = pd.to_numeric(scored["STRAND"], errors="coerce")
    strand_str = scored["STRAND"].astype(str)
    for st_label, s_num, s_char in [("plus", 1, "+"), ("minus", -1, "-")]:
        m_st = ((strand_num == s_num) | (strand_str == s_char)) & res["gene_covered"]
        hi_al = m_st & (res["raw_AL"] >= 0.5)
        hi_dl = m_st & (res["raw_DL"] >= 0.5)
        sanity[st_label] = {
            "n_AL_ge_0.5": int(hi_al.sum()),
            "pct_AL_on_gencode45_acc": round(100.0 * float(res.loc[hi_al, "al_on_gene_acc"].mean()), 2) if hi_al.any() else None,
            "n_DL_ge_0.5": int(hi_dl.sum()),
            "pct_DL_on_gencode45_don": round(100.0 * float(res.loc[hi_dl, "dl_on_gene_don"].mean()), 2) if hi_dl.any() else None,
        }

    def threshold_block(mask_sub: pd.Series) -> dict:
        sub = res.loc[mask_sub]
        blk = {"n_rows": int(len(sub)), "coverage": {
            "literal_M1": int(sub["lit_covered"].sum()),
            "gencode45_feature": int(sub["feat_covered"].sum()),
            "gencode45_gene": int(sub["gene_covered"].sum()),
        }, "thresholds": {}}
        for s in strategies:
            v = sub[f"{s}_MAX"]
            blk["thresholds"][s] = {
                "ge_0.2": int((v >= 0.2).sum()),
                "ge_0.5": int((v >= 0.5).sum()),
                "ge_0.8": int((v >= 0.8).sum()),
            }
        # Literal -M 1 failure modes on real GENCODE v45 splice sites (among rows covered by both)
        both_lg = sub["lit_covered"] & sub["gene_covered"]
        sub_b = sub.loc[both_lg]
        fn_loss_02 = (
            ((sub_b["raw_AL"] >= 0.2) & sub_b["al_on_gene_acc"] & (sub_b["literal_M1_AL"] == 0.0)) |
            ((sub_b["raw_DL"] >= 0.2) & sub_b["dl_on_gene_don"] & (sub_b["literal_M1_DL"] == 0.0))
        )
        fn_loss_05 = (
            ((sub_b["raw_AL"] >= 0.5) & sub_b["al_on_gene_acc"] & (sub_b["literal_M1_AL"] == 0.0)) |
            ((sub_b["raw_DL"] >= 0.5) & sub_b["dl_on_gene_don"] & (sub_b["literal_M1_DL"] == 0.0))
        )
        # Subset where literal_M1_MAX itself drops below 0.2 while gencode45_gene_MAX >= 0.2
        fn_max_02 = (sub_b["gencode45_gene_MAX"] >= 0.2) & (sub_b["literal_M1_MAX"] < 0.2)
        fn_max_05 = (sub_b["gencode45_gene_MAX"] >= 0.5) & (sub_b["literal_M1_MAX"] < 0.5)
        # Annotated gains NOT masked by literal_M1
        fp_gain_02 = (
            ((sub_b["raw_AG"] >= 0.2) & sub_b["ag_on_gene_acc"] & (sub_b["literal_M1_AG"] >= 0.2)) |
            ((sub_b["raw_DG"] >= 0.2) & sub_b["dg_on_gene_don"] & (sub_b["literal_M1_DG"] >= 0.2))
        )
        # Feature vs Gene divergence
        both_fg = sub["feat_covered"] & sub["gene_covered"]
        sub_fg = sub.loc[both_fg]
        fg_diff = (sub_fg["gencode45_feature_MAX"] - sub_fg["gencode45_gene_MAX"]).abs()
        fg_cross_02 = (sub_fg["gencode45_feature_MAX"] >= 0.2) != (sub_fg["gencode45_gene_MAX"] >= 0.2)
        fg_feat_hi = (sub_fg["gencode45_feature_MAX"] >= 0.2) & (sub_fg["gencode45_gene_MAX"] < 0.2)
        fg_gene_hi = (sub_fg["gencode45_gene_MAX"] >= 0.2) & (sub_fg["gencode45_feature_MAX"] < 0.2)

        blk["diagnostics"] = {
            "literal_M1_false_neg_loss_component_ge_0.2": int(fn_loss_02.sum()),
            "literal_M1_false_neg_loss_component_ge_0.5": int(fn_loss_05.sum()),
            "literal_M1_drops_MAX_below_0.2_vs_gencode45_gene": int(fn_max_02.sum()),
            "literal_M1_drops_MAX_below_0.5_vs_gencode45_gene": int(fn_max_05.sum()),
            "literal_M1_unmasked_annotated_gain_ge_0.2": int(fp_gain_02.sum()),
            "feature_vs_gene_any_diff_gt_0.001": int((fg_diff > 1e-3).sum()),
            "feature_vs_gene_diff_ge_0.2": int((fg_diff >= 0.2).sum()),
            "feature_vs_gene_cross_0.2": int(fg_cross_02.sum()),
            "feature_ge_0.2_gene_lt_0.2": int(fg_feat_hi.sum()),
            "gene_ge_0.2_feature_lt_0.2": int(fg_gene_hi.sum()),
        }
        return blk

    # Region breakdown on canonical (1 row per Locus x Gene)
    region_breakdown = {}
    for reg, idx in scored.loc[canon_mask].groupby("region").groups.items():
        sub = res.loc[idx]
        region_breakdown[str(reg)] = {
            "n": int(len(sub)),
            **{f"{s}_ge_0.2": int((sub[f"{s}_MAX"] >= 0.2).sum()) for s in strategies},
            **{f"{s}_ge_0.5": int((sub[f"{s}_MAX"] >= 0.5).sum()) for s in strategies},
        }

    # Top genes by raw vs gencode45_gene delta at >=0.2 (canonical rows)
    gene_rows = []
    for sym, idx in scored.loc[canon_mask].groupby("SYMBOL").groups.items():
        sub = res.loc[idx]
        r02 = int((sub["raw_MAX"] >= 0.2).sum())
        l02 = int((sub["literal_M1_MAX"] >= 0.2).sum())
        f02 = int((sub["gencode45_feature_MAX"] >= 0.2).sum())
        g02 = int((sub["gencode45_gene_MAX"] >= 0.2).sum())
        if r02 > 0 or g02 > 0:
            gene_rows.append({
                "SYMBOL": str(sym), "n": int(len(sub)),
                "raw_02": r02, "lit_02": l02, "feat_02": f02, "gene_02": g02,
                "raw_minus_gene": r02 - g02, "gene_minus_lit": g02 - l02, "gene_minus_feat": g02 - f02,
            })
    gene_rows_sorted_raw_delta = sorted(gene_rows, key=lambda x: abs(x["raw_minus_gene"]), reverse=True)[:15]
    gene_rows_sorted_lit_loss = sorted(gene_rows, key=lambda x: x["gene_minus_lit"], reverse=True)[:15]
    gene_rows_sorted_fg_diff = sorted(gene_rows, key=lambda x: abs(x["gene_minus_feat"]), reverse=True)[:15]

    out = {
        "name": name,
        "path": str(path),
        "total_rows": int(len(df)),
        "scored_rows": int(len(scored)),
        "canonical_variant_gene_rows": int(canon_mask.sum()),
        "strand_coordinate_sanity": sanity,
        "all_rows": threshold_block(pd.Series(True, index=scored.index)),
        "canonical_rows": threshold_block(canon_mask),
        "by_region_canonical": region_breakdown,
        "top_genes_raw_vs_gene_02": gene_rows_sorted_raw_delta,
        "top_genes_literal_M1_loss_02": gene_rows_sorted_lit_loss,
        "top_genes_feature_vs_gene_02": gene_rows_sorted_fg_diff,
    }

    # SpliceVarDB ground-truth evaluation if present
    if "splicevardb_classification" in scored.columns:
        sub_c = scored.loc[canon_mask]
        cls = sub_c["splicevardb_classification"].astype(str)
        labeled = cls.isin(["Splice-altering", "Normal"])
        if labeled.sum() >= 50:
            y_true = (cls.loc[labeled] == "Splice-altering").to_numpy(dtype=np.int8)
            sub_res = res.loc[sub_c.index[labeled]]
            out["splicevardb_benchmark_canonical"] = {
                s: binary_metrics(y_true, sub_res[f"{s}_MAX"].to_numpy()) for s in strategies
            }
            # Also restrict to variants where literal_M1 and gencode45_gene disagree
            dis = sub_res["lit_covered"] & sub_res["gene_covered"] & (
                (sub_res["gencode45_gene_MAX"] >= 0.2) != (sub_res["literal_M1_MAX"] >= 0.2)
            )
            if dis.any():
                yt_d = y_true[dis.to_numpy()]
                g_pos = (sub_res.loc[dis, "gencode45_gene_MAX"] >= 0.2).to_numpy()
                l_pos = (sub_res.loc[dis, "literal_M1_MAX"] >= 0.2).to_numpy()
                out["splicevardb_disagreements_gene_vs_literal_02"] = {
                    "n_disagree": int(dis.sum()),
                    "gene_ge_0.2_lit_lt_0.2": {
                        "total": int((g_pos & ~l_pos).sum()),
                        "true_splice_altering": int((g_pos & ~l_pos & (yt_d == 1)).sum()),
                        "true_normal": int((g_pos & ~l_pos & (yt_d == 0)).sum()),
                    },
                    "lit_ge_0.2_gene_lt_0.2": {
                        "total": int((~g_pos & l_pos).sum()),
                        "true_splice_altering": int((~g_pos & l_pos & (yt_d == 1)).sum()),
                        "true_normal": int((~g_pos & l_pos & (yt_d == 0)).sum()),
                    },
                }
            # Also Feature vs Gene disagreements on SpliceVarDB
            dis_fg = sub_res["feat_covered"] & sub_res["gene_covered"] & (
                (sub_res["gencode45_gene_MAX"] >= 0.2) != (sub_res["gencode45_feature_MAX"] >= 0.2)
            )
            if dis_fg.any():
                yt_fg = y_true[dis_fg.to_numpy()]
                g_pos = (sub_res.loc[dis_fg, "gencode45_gene_MAX"] >= 0.2).to_numpy()
                f_pos = (sub_res.loc[dis_fg, "gencode45_feature_MAX"] >= 0.2).to_numpy()
                out["splicevardb_disagreements_gene_vs_feature_02"] = {
                    "n_disagree": int(dis_fg.sum()),
                    "gene_ge_0.2_feat_lt_0.2": {
                        "total": int((g_pos & ~f_pos).sum()),
                        "true_splice_altering": int((g_pos & ~f_pos & (yt_fg == 1)).sum()),
                        "true_normal": int((g_pos & ~f_pos & (yt_fg == 0)).sum()),
                    },
                    "feat_ge_0.2_gene_lt_0.2": {
                        "total": int((~g_pos & f_pos).sum()),
                        "true_splice_altering": int((~g_pos & f_pos & (yt_fg == 1)).sum()),
                        "true_normal": int((~g_pos & f_pos & (yt_fg == 0)).sum()),
                    },
                }

    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--table", action="append", required=True, help="name=path.pq (repeatable)")
    ap.add_argument("--grch38-txt", default=DEFAULT_GRCH38_TXT)
    ap.add_argument("--gtf", default=DEFAULT_GTF)
    ap.add_argument("--out-json", default=None)
    args = ap.parse_args(argv)

    print(f"Loading SpliceAI grch38.txt: {args.grch38_txt}", file=sys.stderr)
    grch38_bdry = load_spliceai_grch38(args.grch38_txt)
    print(f"  loaded {len(grch38_bdry):,} genes", file=sys.stderr)

    print(f"Loading GENCODE v45 GTF: {args.gtf}", file=sys.stderr)
    tx_sites, gene_sites = load_gencode_splice_sites(args.gtf)
    print(f"  loaded {len(tx_sites):,} transcripts, {len(gene_sites):,} genes", file=sys.stderr)

    report = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "inputs": {
            "grch38_txt": args.grch38_txt,
            "grch38_txt_sha256": sha256_file(args.grch38_txt),
            "gtf": args.gtf,
            "gtf_sha256": sha256_file(args.gtf),
        },
        "datasets": {},
    }

    for spec in args.table:
        name, _, path = spec.partition("=")
        if not path:
            path = name
            name = Path(path).stem
        print(f"Evaluating {name}: {path}", file=sys.stderr)
        report["datasets"][name] = summarize_table(name, path, grch38_bdry, tx_sites, gene_sites)

    text = json.dumps(report, indent=2)
    if args.out_json:
        Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out_json).write_text(text + "\n")
        print(f"Wrote {args.out_json}", file=sys.stderr)
    else:
        print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
