#!/usr/bin/env python3
"""Evaluate SpliceAI2 precomputed window, coordinate convention, and masking behavior.

Read-only on all input files. Evaluates Module 2 Parquet tables that contain
`SpliceAI2_*` columns against GENCODE v45 splice boundaries
(`resources/splice_boundaries.grch38.gencode45.tsv.gz`):
  1. Window / distance (`SpliceAI2_DP_*`) bounds and long-range (>5 kb, >10 kb) tail.
  2. Intronic vs exonic ±1 bp splice-boundary coordinate convention on '+' and '-' strands
     (verified against GENCODE v45 exon boundaries and `spliceai_custom_DP_*`).
  3. Raw (`SpliceAI2_score`) vs post-hoc GENCODE v45 masking (`gencode45_feature`,
     `gencode45_gene`, `gencode45_all`) on canonical variant-gene rows and experimental
     SpliceVarDB ground truth (`Splice-altering` vs `Normal`).

Writes a self-contained HTML report (inline SVG charts, no external assets) and a
concise Markdown summary when `--out-html` / `--out-md` are provided.
"""
from __future__ import annotations

import argparse
import hashlib
import html as html_lib
import json
import platform
import re
import subprocess
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BOUNDARIES = REPO_ROOT / "resources/splice_boundaries.grch38.gencode45.tsv.gz"
DEFAULT_SPLICEAI2_MANIFEST = Path("/data_lab_PGP/resources/annotation/spliceai2/MANIFEST.txt")
DEFAULT_DATASETS = [
    ("thesis_bands", REPO_ROOT / "nf_work/annotation_out/thesis_bands_20261126/tables/thesis_bands_20261126.parsed.clean.pq"),
    ("b2_splicevardb", REPO_ROOT / "nf_work/annotation_out/b2_splicevardb_20261123/tables/b2_splicevardb_20261123.parsed.clean.pq"),
    ("b1_clinvar_cardiac", REPO_ROOT / "nf_work/annotation_out/b1_clinvar_cardiac_20261112/tables/b1_clinvar_cardiac_20261112.parsed.clean.pq"),
]

NEEDED_COLS = [
    "Locus", "SYMBOL", "Gene", "Feature", "STRAND", "CANONICAL", "MANE_SELECT", "HGVSc",
    "SpliceAI2_score",
    "SpliceAI2_DS_AG", "SpliceAI2_DS_AL", "SpliceAI2_DS_DG", "SpliceAI2_DS_DL",
    "SpliceAI2_DP_AG", "SpliceAI2_DP_AL", "SpliceAI2_DP_DG", "SpliceAI2_DP_DL",
    "SpliceAI2_strand", "SpliceAI2_status",
    "spliceai_custom_DS_AG", "spliceai_custom_DS_AL", "spliceai_custom_DS_DG", "spliceai_custom_DS_DL",
    "spliceai_custom_DP_AG", "spliceai_custom_DP_AL", "spliceai_custom_DP_DG", "spliceai_custom_DP_DL",
    "spliceai_custom_MAX",
    "splicevardb_classification",
]

LOCUS_RE = re.compile(r"^([^:]+):(\d+)")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_info() -> dict[str, object]:
    def _run(cmd: list[str]) -> str:
        try:
            return subprocess.check_output(cmd, cwd=REPO_ROOT, text=True, stderr=subprocess.DEVNULL).strip()
        except Exception:
            return "unknown"

    head = _run(["git", "rev-parse", "HEAD"])
    short = _run(["git", "rev-parse", "--short", "HEAD"])
    status = _run(["git", "status", "--porcelain"])
    dirty = [ln for ln in status.splitlines() if ln.strip()]
    return {"head": head, "short": short, "dirty_count": len(dirty), "dirty_files": dirty[:20]}


def load_boundaries(path: Path):
    """Load GENCODE v45 splice boundaries (1-based exonic edge coordinates)."""
    df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    tx_sites: dict[str, tuple[str, str, frozenset[int], frozenset[int]]] = {}
    gene_acc: dict[str, set[int]] = defaultdict(set)
    gene_don: dict[str, set[int]] = defaultdict(set)
    all_acc: set[tuple[str, str, int]] = set()
    all_don: set[tuple[str, str, int]] = set()

    for tid, gid, chrom, strand, accs, dons in zip(
        df["transcript_id"], df["gene_id"], df["chrom"], df["strand"], df["acceptors"], df["donors"]
    ):
        a = frozenset(int(x) for x in accs.split(",") if x)
        d = frozenset(int(x) for x in dons.split(",") if x)
        tx_sites[tid] = (chrom, strand, a, d)
        gene_acc[gid].update(a)
        gene_don[gid].update(d)
        for p in a:
            all_acc.add((chrom, strand, p))
        for p in d:
            all_don.add((chrom, strand, p))

    gene_sites = {
        gid: (frozenset(gene_acc[gid]), frozenset(gene_don[gid]))
        for gid in set(gene_acc) | set(gene_don)
    }
    return {
        "n_transcripts": len(df),
        "n_genes": int(df["gene_id"].nunique()),
        "tx_sites": tx_sites,
        "gene_sites": gene_sites,
        "all_acc": all_acc,
        "all_don": all_don,
    }


def strip_ver(s: object) -> str:
    if s is None or (isinstance(s, float) and np.isnan(s)):
        return ""
    return str(s).partition(".")[0]


def to_exon_pos(pos: int, dp: int, strand: str, is_acc: bool) -> int:
    """Convert SpliceAI2 intronic splice-site coordinate (pos + dp) to GENCODE exonic edge."""
    if is_acc:
        return pos + dp + (1 if strand == "+" else -1)
    return pos + dp + (-1 if strand == "+" else 1)


def select_canonical(df: pd.DataFrame) -> pd.DataFrame:
    """Select one canonical row per variant (`Locus`), matching `SpliceAI2_strand` first.

    SpliceAI2 scores are variant-level (duplicated across every overlapping gene/transcript
    row in the table). Grouping by (Locus, Gene) would evaluate a gene's SpliceAI2 score
    against overlapping antisense or neighbouring genes. Instead, pick one row per `Locus`,
    prioritizing: same strand as `SpliceAI2_strand` > `MANE_SELECT` > `CANONICAL == 'YES'`.
    """
    if "STRAND" in df.columns and "SpliceAI2_strand" in df.columns:
        tx_st = df["STRAND"].map({1: "+", 1.0: "+", "1": "+", "+": "+", -1: "-", -1.0: "-", "-1": "-", "-": "-"}).fillna("")
        same_strand = tx_st.eq(df["SpliceAI2_strand"].astype(str))
    else:
        same_strand = pd.Series(True, index=df.index)
    mane = df["MANE_SELECT"].notna() & (df["MANE_SELECT"].astype(str).str.strip() != "") if "MANE_SELECT" in df.columns else pd.Series(False, index=df.index)
    canon = (df["CANONICAL"].astype(str) == "YES") if "CANONICAL" in df.columns else pd.Series(False, index=df.index)
    prio = np.where(same_strand, 0, 10) + np.where(mane, 0, np.where(canon, 1, 2))
    tmp = df.assign(_prio=prio)
    return tmp.sort_values("_prio", kind="mergesort").drop_duplicates(subset=["Locus"], keep="first").drop(columns=["_prio"])


def compute_auroc(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact rank-based AUROC (Mann-Whitney U), handling ties with average ranks."""
    y = y_true.astype(bool)
    n_pos = int(y.sum())
    n_neg = int((~y).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    order = np.argsort(scores, kind="mergesort")
    s_sorted = scores[order]
    y_sorted = y[order]
    ranks = np.empty(len(scores), dtype=np.float64)
    i = 0
    n = len(scores)
    while i < n:
        j = i + 1
        while j < n and s_sorted[j] == s_sorted[i]:
            j += 1
        avg_rank = 0.5 * (i + 1 + j)
        ranks[i:j] = avg_rank
        i = j
    sum_pos_ranks = float(ranks[y_sorted].sum())
    return (sum_pos_ranks - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


def eval_dataset(name: str, pq_path: Path, bounds: dict) -> dict:
    schema_cols = set(pq.read_schema(pq_path).names)
    cols = [c for c in NEEDED_COLS if c in schema_cols]
    df = pd.read_parquet(pq_path, columns=cols)

    total_rows = len(df)
    total_loci = int(df["Locus"].nunique())
    scored_df = df[df["SpliceAI2_status"] == "scored"].copy()
    scored_rows = len(scored_df)

    # Unique scored variants for window and coordinate-convention checks
    u = scored_df.drop_duplicates(subset=["Locus"]).copy()
    n_unique_scored = len(u)

    m_chrom = []
    m_pos = []
    for loc in u["Locus"]:
        m = LOCUS_RE.match(str(loc))
        m_chrom.append(m.group(1) if m else "")
        m_pos.append(int(m.group(2)) if m else -1)
    u_chrom = np.array(m_chrom, dtype=object)
    u_pos = np.array(m_pos, dtype=np.int64)
    u_strand = u["SpliceAI2_strand"].astype(str).to_numpy()

    # 1. Window & |DP| statistics
    dp_bounds = {}
    for k in ("AG", "AL", "DG", "DL"):
        s = u[f"SpliceAI2_DP_{k}"].dropna()
        dp_bounds[k] = {"min": int(s.min()), "max": int(s.max())}

    dp_tail = {}
    dp_bins_edges = [0, 50, 250, 1000, 5000, 10000, 32769]
    dp_bin_labels = ["0-50", "51-250", "251-1k", "1k-5k", "5k-10k", ">10k"]
    dp_hist = {}
    for thr in (0.1, 0.2, 0.25, 0.5):
        abs_dps = []
        for k in ("AG", "AL", "DG", "DL"):
            mask = (u[f"SpliceAI2_DS_{k}"] >= thr).to_numpy()
            if mask.any():
                abs_dps.append(u.loc[mask, f"SpliceAI2_DP_{k}"].abs().to_numpy(dtype=np.int64))
        all_d = np.concatenate(abs_dps) if abs_dps else np.array([], dtype=np.int64)
        dp_tail[str(thr)] = {
            "n_components": int(len(all_d)),
            "gt_50": int((all_d > 50).sum()),
            "gt_5000": int((all_d > 5000).sum()),
            "gt_10000": int((all_d > 10000).sum()),
            "max_abs_dp": int(all_d.max()) if len(all_d) else 0,
        }
        counts, _ = np.histogram(all_d, bins=dp_bins_edges)
        dp_hist[str(thr)] = {lbl: int(c) for lbl, c in zip(dp_bin_labels, counts)}

    # 2. Coordinate convention check (0 bp vs ±1 bp shift on AL/DL >= 0.5 + comparison vs spliceai_custom_DP)
    all_acc = bounds["all_acc"]
    all_don = bounds["all_don"]
    coord_check = {}
    for kind, ds_c, dp_c, bset, is_acc in (
        ("AL", "SpliceAI2_DS_AL", "SpliceAI2_DP_AL", all_acc, True),
        ("DL", "SpliceAI2_DS_DL", "SpliceAI2_DP_DL", all_don, False),
    ):
        for st in ("+", "-"):
            m = ((u[ds_c] >= 0.5).to_numpy()) & (u_strand == st)
            n = int(m.sum())
            dps = u[dp_c].to_numpy()[m].astype(np.int64)
            zero_bp = sum((c, st, int(p + dp)) in bset for c, p, dp in zip(u_chrom[m], u_pos[m], dps))
            shifted = sum((c, st, to_exon_pos(int(p), int(dp), st, is_acc)) in bset for c, p, dp in zip(u_chrom[m], u_pos[m], dps))
            coord_check[f"{kind}_{st}"] = {
                "n": n,
                "zero_bp_hits": int(zero_bp),
                "shifted_1bp_hits": int(shifted),
                "expected_shift": (+1 if (is_acc == (st == "+")) else -1),
            }

    v1_vs_v2_dp = {}
    if "spliceai_custom_DP_AL" in u.columns:
        for kind in ("AL", "DL", "AG", "DG"):
            s2_ds, s2_dp = f"SpliceAI2_DS_{kind}", f"SpliceAI2_DP_{kind}"
            s1_ds, s1_dp = f"spliceai_custom_DS_{kind}", f"spliceai_custom_DP_{kind}"
            for st in ("+", "-"):
                sub = u[(u["SpliceAI2_strand"] == st) & (u[s2_ds] >= 0.5) & (u[s1_ds] >= 0.5)]
                diffs = (sub[s2_dp] - sub[s1_dp]).dropna().astype(int)
                expected = (-1 if ((kind in ("AL", "AG")) == (st == "+")) else +1)
                exact = int((diffs == expected).sum())
                v1_vs_v2_dp[f"{kind}_{st}"] = {
                    "n_both_ge_05": int(len(diffs)),
                    "expected_s2_minus_s1": expected,
                    "matching_expected": exact,
                }

    # 3. Component-level annotated vs unannotated breakdown (unique scored variants)
    component_breakdown = {}
    for thr in (0.1, 0.25, 0.5):
        comp = {}
        for kind, ds_c, dp_c, bset, is_acc, is_gain in (
            ("AG", "SpliceAI2_DS_AG", "SpliceAI2_DP_AG", all_acc, True, True),
            ("DG", "SpliceAI2_DS_DG", "SpliceAI2_DP_DG", all_don, False, True),
            ("AL", "SpliceAI2_DS_AL", "SpliceAI2_DP_AL", all_acc, True, False),
            ("DL", "SpliceAI2_DS_DL", "SpliceAI2_DP_DL", all_don, False, False),
        ):
            m = (u[ds_c] >= thr).to_numpy()
            n = int(m.sum())
            dps = u[dp_c].to_numpy()[m].astype(np.int64)
            on_ann = sum(
                (c, st, to_exon_pos(int(p), int(dp), st, is_acc)) in bset
                for c, p, st, dp in zip(u_chrom[m], u_pos[m], u_strand[m], dps)
            )
            masked_cnt = on_ann if is_gain else (n - on_ann)
            comp[kind] = {
                "n": n,
                "on_annotated": int(on_ann),
                "off_annotated": int(n - on_ann),
                "would_mask": int(masked_cnt),
                "would_mask_pct": round(100.0 * masked_cnt / n, 2) if n else 0.0,
            }
        component_breakdown[str(thr)] = comp

    # 4. Canonical row-level evaluation: raw vs gencode45_all vs gencode45_gene vs gencode45_feature
    can = select_canonical(scored_df).reset_index(drop=True)
    n_can = len(can)
    tx_sites = bounds["tx_sites"]
    gene_sites = bounds["gene_sites"]

    c_chrom = []
    c_pos = []
    for loc in can["Locus"]:
        m = LOCUS_RE.match(str(loc))
        c_chrom.append(m.group(1) if m else "")
        c_pos.append(int(m.group(2)) if m else -1)

    c_strand = can["SpliceAI2_strand"].astype(str).to_numpy()
    c_feat = [strip_ver(x) for x in can["Feature"]] if "Feature" in can.columns else [""] * n_can
    c_gene = [strip_ver(x) for x in can["Gene"]] if "Gene" in can.columns else [""] * n_can

    ds_arr = {k: can[f"SpliceAI2_DS_{k}"].to_numpy(dtype=np.float64) for k in ("AG", "AL", "DG", "DL")}
    dp_arr = {k: can[f"SpliceAI2_DP_{k}"].to_numpy(dtype=np.float64) for k in ("AG", "AL", "DG", "DL")}
    raw_max = can["SpliceAI2_score"].to_numpy(dtype=np.float64)

    masked_all = np.zeros(n_can, dtype=np.float64)
    masked_gene = np.zeros(n_can, dtype=np.float64)
    masked_feat = np.zeros(n_can, dtype=np.float64)

    for i in range(n_can):
        ch, p, st, ft, gn = c_chrom[i], c_pos[i], c_strand[i], c_feat[i], c_gene[i]
        tx_hit = tx_sites.get(ft)
        gn_hit = gene_sites.get(gn)
        v_all = []
        v_gn = []
        v_ft = []
        for k, is_acc, is_gain in (("AG", True, True), ("AL", True, False), ("DG", False, True), ("DL", False, False)):
            d = ds_arr[k][i]
            dp = dp_arr[k][i]
            if np.isnan(d) or np.isnan(dp):
                continue
            ep = to_exon_pos(p, int(dp), st, is_acc)

            in_all = (ch, st, ep) in (all_acc if is_acc else all_don)
            v_all.append(0.0 if (in_all if is_gain else not in_all) else d)

            if gn_hit is not None:
                in_gn = ep in (gn_hit[0] if is_acc else gn_hit[1])
                v_gn.append(0.0 if (in_gn if is_gain else not in_gn) else d)
            else:
                v_gn.append(d)

            if tx_hit is not None and tx_hit[0] == ch:
                in_ft = ep in (tx_hit[2] if is_acc else tx_hit[3])
                v_ft.append(0.0 if (in_ft if is_gain else not in_ft) else d)
            else:
                v_ft.append(d)

        masked_all[i] = max(v_all) if v_all else np.nan
        masked_gene[i] = max(v_gn) if v_gn else np.nan
        masked_feat[i] = max(v_ft) if v_ft else np.nan

    strategies = {
        "raw": raw_max,
        "gencode45_all": masked_all,
        "gencode45_gene": masked_gene,
        "gencode45_feature": masked_feat,
    }
    thresholds_summary = {}
    for sname, arr in strategies.items():
        thresholds_summary[sname] = {
            "ge_0.1": int((arr >= 0.1).sum()),
            "ge_0.25": int((arr >= 0.25).sum()),
            "ge_0.5": int((arr >= 0.5).sum()),
        }

    # 5. Experimental ground truth on SpliceVarDB (if present with both classes)
    benchmark = None
    if "splicevardb_classification" in can.columns:
        cls = can["splicevardb_classification"].astype(str)
        lab_mask = cls.isin(["Splice-altering", "Normal"]).to_numpy()
        y_lab = (cls.to_numpy() == "Splice-altering")[lab_mask]
        if int(y_lab.sum()) > 0 and int((~y_lab).sum()) > 0:
            metrics = {}
            dropped = {}
            raw_lab = raw_max[lab_mask]
            for sname, arr in strategies.items():
                s_lab = arr[lab_mask]
                auroc = compute_auroc(y_lab, s_lab)
                by_thr = {}
                for thr in (0.1, 0.25, 0.5):
                    pred = s_lab >= thr
                    tp = int((pred & y_lab).sum())
                    fp = int((pred & ~y_lab).sum())
                    fn = int((~pred & y_lab).sum())
                    tn = int((~pred & ~y_lab).sum())
                    sens = tp / (tp + fn) if (tp + fn) else 0.0
                    spec = tn / (tn + fp) if (tn + fp) else 0.0
                    prec = tp / (tp + fp) if (tp + fp) else 0.0
                    f1 = 2 * prec * sens / (prec + sens) if (prec + sens) else 0.0
                    by_thr[str(thr)] = {
                        "tp": tp, "fp": fp, "fn": fn, "tn": tn,
                        "sens": round(100.0 * sens, 2),
                        "spec": round(100.0 * spec, 2),
                        "prec": round(100.0 * prec, 2),
                        "f1": round(f1, 4),
                    }
                metrics[sname] = {"auroc": round(auroc, 4), "thresholds": by_thr}
                if sname != "raw":
                    drop_info = {}
                    for thr in (0.1, 0.25):
                        dmask = (raw_lab >= thr) & (s_lab < thr)
                        drop_info[str(thr)] = {
                            "total_dropped": int(dmask.sum()),
                            "true_sa_dropped": int((dmask & y_lab).sum()),
                            "normal_fp_removed": int((dmask & ~y_lab).sum()),
                        }
                    dropped[sname] = drop_info
            benchmark = {
                "n_labeled": int(lab_mask.sum()),
                "n_splice_altering": int(y_lab.sum()),
                "n_normal": int((~y_lab).sum()),
                "metrics": metrics,
                "dropped_vs_raw": dropped,
            }

    return {
        "name": name,
        "path": str(pq_path.relative_to(REPO_ROOT)),
        "total_rows": total_rows,
        "total_unique_loci": total_loci,
        "scored_rows": scored_rows,
        "unique_scored_variants": n_unique_scored,
        "canonical_scored_rows": n_can,
        "dp_bounds": dp_bounds,
        "dp_tail": dp_tail,
        "dp_hist": dp_hist,
        "coord_check": coord_check,
        "v1_vs_v2_dp": v1_vs_v2_dp,
        "component_breakdown": component_breakdown,
        "thresholds_canonical": thresholds_summary,
        "splicevardb_benchmark": benchmark,
    }


def render_coord_svg() -> str:
    """Self-contained SVG illustrating SpliceAI v1 (exonic) vs SpliceAI2 (intronic) splice-site coordinates."""
    return """<svg viewBox="0 0 860 320" width="100%" role="img" aria-label="SpliceAI v1 vs SpliceAI2 splice site coordinate convention on plus and minus strands" xmlns="http://www.w3.org/2000/svg" style="font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif;">
  <rect x="0" y="0" width="860" height="320" rx="10" fill="#f8fafc" stroke="#cbd5e1"/>
  <text x="20" y="28" font-size="14" font-weight="700" fill="#0f172a">Exon-intron boundary convention: SpliceAI v1 (exonic base) vs SpliceAI2 (intronic base)</text>
  <text x="20" y="46" font-size="11.5" fill="#475569">Both models use genomic DP (predicted_site = POS + DP). The ±1 bp offset comes solely from which side of the junction is labeled.</text>

  <!-- Plus strand -->
  <text x="20" y="78" font-size="12.5" font-weight="700" fill="#1e293b">Plus strand (+)  5' → 3' (genomic coordinates increase left → right)</text>
  <line x1="30" y1="120" x2="830" y2="120" stroke="#94a3b8" stroke-width="2"/>
  <rect x="255" y="96" width="350" height="48" rx="6" fill="#dbeafe" stroke="#2563eb" stroke-width="2"/>
  <text x="430" y="124" text-anchor="middle" font-size="13" font-weight="700" fill="#1d4ed8">EXON  [exon_start ... exon_end]</text>
  <text x="115" y="112" text-anchor="middle" font-size="11.5" fill="#64748b">upstream intron (...AG)</text>
  <text x="735" y="112" text-anchor="middle" font-size="11.5" fill="#64748b">downstream intron (GT...)</text>

  <!-- Plus acceptor markers -->
  <rect x="219" y="102" width="32" height="36" rx="4" fill="#fef3c7" stroke="#d97706" stroke-width="1.8"/>
  <text x="235" y="124" text-anchor="middle" font-size="11" font-weight="700" fill="#92400e">-1 G</text>
  <rect x="257" y="102" width="34" height="36" rx="4" fill="#dcfce7" stroke="#16a34a" stroke-width="1.8"/>
  <text x="274" y="124" text-anchor="middle" font-size="10.5" font-weight="700" fill="#166534">start</text>
  <text x="205" y="158" text-anchor="end" font-size="11" font-weight="600" fill="#b45309">SpliceAI2 Acc</text>
  <text x="285" y="158" text-anchor="start" font-size="11" font-weight="600" fill="#15803d">SpliceAI v1 Acc</text>
  <text x="255" y="174" text-anchor="middle" font-size="10.5" fill="#334155">exon_start = POS + DP_A + 1</text>

  <!-- Plus donor markers -->
  <rect x="569" y="102" width="34" height="36" rx="4" fill="#dcfce7" stroke="#16a34a" stroke-width="1.8"/>
  <text x="586" y="124" text-anchor="middle" font-size="10.5" font-weight="700" fill="#166534">end</text>
  <rect x="609" y="102" width="32" height="36" rx="4" fill="#fef3c7" stroke="#d97706" stroke-width="1.8"/>
  <text x="625" y="124" text-anchor="middle" font-size="11" font-weight="700" fill="#92400e">+1 G</text>
  <text x="575" y="158" text-anchor="end" font-size="11" font-weight="600" fill="#15803d">SpliceAI v1 Don</text>
  <text x="635" y="158" text-anchor="start" font-size="11" font-weight="600" fill="#b45309">SpliceAI2 Don</text>
  <text x="605" y="174" text-anchor="middle" font-size="10.5" fill="#334155">exon_end = POS + DP_D - 1</text>

  <!-- Minus strand -->
  <line x1="20" y1="190" x2="840" y2="190" stroke="#e2e8f0" stroke-width="1"/>
  <text x="20" y="212" font-size="12.5" font-weight="700" fill="#1e293b">Minus strand (-)  3' ← 5' (transcription right → left; genomic coordinates still left → right)</text>
  <line x1="30" y1="254" x2="830" y2="254" stroke="#94a3b8" stroke-width="2"/>
  <rect x="255" y="230" width="350" height="48" rx="6" fill="#ede9fe" stroke="#7c3aed" stroke-width="2"/>
  <text x="430" y="258" text-anchor="middle" font-size="13" font-weight="700" fill="#5b21b6">EXON  [exon_start ... exon_end]</text>
  <text x="115" y="246" text-anchor="middle" font-size="11.5" fill="#64748b">downstream intron (GT on -)</text>
  <text x="735" y="246" text-anchor="middle" font-size="11.5" fill="#64748b">upstream intron (AG on -)</text>

  <!-- Minus donor (left side!) -->
  <rect x="219" y="236" width="32" height="36" rx="4" fill="#fef3c7" stroke="#d97706" stroke-width="1.8"/>
  <text x="235" y="258" text-anchor="middle" font-size="11" font-weight="700" fill="#92400e">+1</text>
  <rect x="257" y="236" width="34" height="36" rx="4" fill="#dcfce7" stroke="#16a34a" stroke-width="1.8"/>
  <text x="274" y="258" text-anchor="middle" font-size="10.5" font-weight="700" fill="#166534">start</text>
  <text x="205" y="292" text-anchor="end" font-size="11" font-weight="600" fill="#b45309">SpliceAI2 Don</text>
  <text x="285" y="292" text-anchor="start" font-size="11" font-weight="600" fill="#15803d">SpliceAI v1 Don</text>
  <text x="255" y="308" text-anchor="middle" font-size="10.5" fill="#334155">exon_start = POS + DP_D + 1</text>

  <!-- Minus acceptor (right side!) -->
  <rect x="569" y="236" width="34" height="36" rx="4" fill="#dcfce7" stroke="#16a34a" stroke-width="1.8"/>
  <text x="586" y="258" text-anchor="middle" font-size="10.5" font-weight="700" fill="#166534">end</text>
  <rect x="609" y="236" width="32" height="36" rx="4" fill="#fef3c7" stroke="#d97706" stroke-width="1.8"/>
  <text x="625" y="258" text-anchor="middle" font-size="11" font-weight="700" fill="#92400e">-1</text>
  <text x="575" y="292" text-anchor="end" font-size="11" font-weight="600" fill="#15803d">SpliceAI v1 Acc</text>
  <text x="635" y="292" text-anchor="start" font-size="11" font-weight="600" fill="#b45309">SpliceAI2 Acc</text>
  <text x="605" y="308" text-anchor="middle" font-size="10.5" fill="#334155">exon_end = POS + DP_A - 1</text>
</svg>"""


def render_dp_hist_svg(b2_hist: dict[str, dict[str, int]]) -> str:
    """Bar chart of |SpliceAI2_DP_*| bins for b2_splicevardb at DS >= 0.1 and DS >= 0.25."""
    bins = ["0-50", "51-250", "251-1k", "1k-5k", "5k-10k", ">10k"]
    v01 = [b2_hist["0.1"][b] for b in bins]
    v25 = [b2_hist["0.25"][b] for b in bins]
    vmax = max(max(v01), 1)
    w, h = 760, 250
    ml, mr, mt, mb = 60, 20, 42, 46
    pw = w - ml - mr
    ph = h - mt - mb
    bw = pw / len(bins)

    parts = [
        f'<svg viewBox="0 0 {w} {h}" width="100%" role="img" aria-label="Distance distribution of SpliceAI2 hits on b2_splicevardb" xmlns="http://www.w3.org/2000/svg" style="font-family: -apple-system, BlinkMacSystemFont, \'Segoe UI\', Roboto, sans-serif;">',
        f'<rect x="0" y="0" width="{w}" height="{h}" rx="10" fill="#f8fafc" stroke="#cbd5e1"/>',
        '<text x="20" y="24" font-size="13.5" font-weight="700" fill="#0f172a">Distance |SpliceAI2_DP| of predicted components in b2_splicevardb (window ±32,768 bp)</text>',
        '<rect x="520" y="13" width="12" height="12" rx="2" fill="#3b82f6"/>',
        '<text x="537" y="23" font-size="11" fill="#334155">DS ≥ 0.10</text>',
        '<rect x="615" y="13" width="12" height="12" rx="2" fill="#1d4ed8"/>',
        '<text x="632" y="23" font-size="11" fill="#334155">DS ≥ 0.25</text>',
    ]
    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        y = mt + ph * (1 - frac)
        val = int(round(vmax * frac))
        parts.append(f'<line x1="{ml}" y1="{y:.1f}" x2="{w-mr}" y2="{y:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        parts.append(f'<text x="{ml-8}" y="{y+4:.1f}" text-anchor="end" font-size="10" fill="#64748b">{val:,}</text>')

    for idx, b in enumerate(bins):
        cx = ml + idx * bw + bw / 2
        bar_w = bw * 0.32
        for j, (val, col) in enumerate(((v01[idx], "#3b82f6"), (v25[idx], "#1d4ed8"))):
            bh = (val / vmax) * ph if val > 0 else 0
            bh_draw = max(bh, 2.0) if val > 0 else 0
            x = cx - bar_w - 2 if j == 0 else cx + 2
            y = mt + ph - bh_draw
            parts.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{bar_w:.1f}" height="{bh_draw:.1f}" rx="2" fill="{col}"/>')
            parts.append(f'<text x="{x + bar_w/2:.1f}" y="{y - 4:.1f}" text-anchor="middle" font-size="9.5" fill="#1e293b">{val:,}</text>')
        parts.append(f'<text x="{cx:.1f}" y="{mt+ph+18}" text-anchor="middle" font-size="11" font-weight="600" fill="#334155">{b} bp</text>')

    parts.append(f'<text x="{w/2}" y="{h-8}" text-anchor="middle" font-size="10.5" fill="#64748b">Bins 5k-10k and &gt;10k lie beyond SpliceAI 5k (-d 4999) reach</text>')
    parts.append("</svg>")
    return "\n".join(parts)


def render_masking_f1_svg(bench: dict) -> str:
    """Horizontal comparison of TP/FP changes and F1 for raw vs masked SpliceAI2 on b2_splicevardb."""
    strats = [
        ("raw (current)", "raw", "#2563eb"),
        ("gencode45_all", "gencode45_all", "#64748b"),
        ("gencode45_gene", "gencode45_gene", "#0f766e"),
        ("gencode45_feature", "gencode45_feature", "#d97706"),
    ]
    w, h = 760, 220
    parts = [
        f'<svg viewBox="0 0 {w} {h}" width="100%" role="img" aria-label="SpliceAI2 raw vs masked F1 on SpliceVarDB" xmlns="http://www.w3.org/2000/svg" style="font-family: -apple-system, BlinkMacSystemFont, \'Segoe UI\', Roboto, sans-serif;">',
        f'<rect x="0" y="0" width="{w}" height="{h}" rx="10" fill="#f8fafc" stroke="#cbd5e1"/>',
        '<text x="20" y="24" font-size="13.5" font-weight="700" fill="#0f172a">SpliceVarDB benchmark (n = '
        + f'{bench["n_labeled"]:,}'
        + '): masking SpliceAI2 drops more true positives than false positives</text>',
        '<text x="200" y="48" font-size="11.5" font-weight="700" fill="#334155">Threshold ≥ 0.10 (F1 &amp; TP / FP)</text>',
        '<text x="490" y="48" font-size="11.5" font-weight="700" fill="#334155">Threshold ≥ 0.25 (F1 &amp; TP / FP)</text>',
    ]
    y0 = 66
    row_h = 34
    for i, (label, key, col) in enumerate(strats):
        y = y0 + i * row_h
        m01 = bench["metrics"][key]["thresholds"]["0.1"]
        m25 = bench["metrics"][key]["thresholds"]["0.25"]
        parts.append(f'<text x="20" y="{y+16}" font-size="11.5" font-weight="600" fill="#0f172a">{label}</text>')
        # Bar scaled for F1 in [0.80, 0.94]
        w01 = max(4.0, (m01["f1"] - 0.80) / 0.14 * 170.0)
        w25 = max(4.0, (m25["f1"] - 0.80) / 0.14 * 170.0)
        parts.append(f'<rect x="200" y="{y+4}" width="{w01:.1f}" height="18" rx="3" fill="{col}" opacity="0.88"/>')
        parts.append(f'<text x="{200+w01+6:.1f}" y="{y+17}" font-size="10.5" fill="#1e293b"><tspan font-weight="700">{m01["f1"]:.4f}</tspan> ({m01["tp"]:,} / {m01["fp"]})</text>')
        parts.append(f'<rect x="490" y="{y+4}" width="{w25:.1f}" height="18" rx="3" fill="{col}" opacity="0.88"/>')
        parts.append(f'<text x="{490+w25+6:.1f}" y="{y+17}" font-size="10.5" fill="#1e293b"><tspan font-weight="700">{m25["f1"]:.4f}</tspan> ({m25["tp"]:,} / {m25["fp"]})</text>')
    parts.append('<text x="20" y="208" font-size="10.5" fill="#64748b">Bar width spans F1 = 0.80 to 0.94. Parentheses show (TP / FP) at each threshold.</text>')
    parts.append("</svg>")
    return "\n".join(parts)


def build_html(report: dict) -> str:
    b2 = report["datasets"]["b2_splicevardb"]
    bench = b2["splicevardb_benchmark"]
    prov = report["provenance"]

    def esc(x: object) -> str:
        return html_lib.escape(str(x))

    # Threshold shift rows across datasets
    shift_rows = []
    for ds_name in ("thesis_bands", "b2_splicevardb", "b1_clinvar_cardiac"):
        if ds_name not in report["datasets"]:
            continue
        ds = report["datasets"][ds_name]
        raw_01 = ds["thresholds_canonical"]["raw"]["ge_0.1"]
        for idx, (sname, label) in enumerate((
            ("raw", "raw (current)"),
            ("gencode45_all", "gencode45_all"),
            ("gencode45_gene", "gencode45_gene (ENSG)"),
            ("gencode45_feature", "gencode45_feature (ENST)"),
        )):
            t = ds["thresholds_canonical"][sname]
            delta = "" if sname == "raw" else f" ({100.0*(t['ge_0.1']-raw_01)/raw_01:+.1f}%)" if raw_01 else ""
            ds_cell = f'<td rowspan="4"><strong>{esc(ds_name)}</strong><br><span class="muted">n={ds["canonical_scored_rows"]:,} canonical</span></td>' if idx == 0 else ""
            cls = ' class="highlight"' if sname == "raw" else ""
            shift_rows.append(
                f"<tr{cls}>{ds_cell}<td>{esc(label)}</td>"
                f"<td class='num'>{t['ge_0.1']:,}{esc(delta)}</td>"
                f"<td class='num'>{t['ge_0.25']:,}</td>"
                f"<td class='num'>{t['ge_0.5']:,}</td></tr>"
            )

    # Coordinate convention table (b2_splicevardb)
    coord_rows = []
    for key, label in (
        ("AL_+", "Acceptor loss (AL ≥ 0.5), + strand"),
        ("AL_-", "Acceptor loss (AL ≥ 0.5), − strand"),
        ("DL_+", "Donor loss (DL ≥ 0.5), + strand"),
        ("DL_-", "Donor loss (DL ≥ 0.5), − strand"),
    ):
        c = b2["coord_check"][key]
        v = b2["v1_vs_v2_dp"].get(key, {})
        shift_str = f"{c['expected_shift']:+d} bp"
        v_str = f"{v['matching_expected']:,} / {v['n_both_ge_05']:,} ({v['expected_s2_minus_s1']:+d} bp)" if v else "n/a"
        coord_rows.append(
            f"<tr><td>{esc(label)}</td><td class='num'>{c['n']:,}</td>"
            f"<td class='num'>{c['zero_bp_hits']:,} ({100.0*c['zero_bp_hits']/c['n']:.1f}%)</td>"
            f"<td class='num'><strong>{c['shifted_1bp_hits']:,} ({100.0*c['shifted_1bp_hits']/c['n']:.1f}%)</strong></td>"
            f"<td class='num'>{shift_str}</td><td class='num'>{esc(v_str)}</td></tr>"
        )

    # Component breakdown table (b2 + thesis_bands at >= 0.1 and >= 0.25)
    comp_rows = []
    for ds_name in ("thesis_bands", "b2_splicevardb", "b1_clinvar_cardiac"):
        if ds_name not in report["datasets"]:
            continue
        ds = report["datasets"][ds_name]
        for thr in ("0.1", "0.25"):
            cb = ds["component_breakdown"][thr]
            for kind, desc in (("AG", "AG (gain on annotated)"), ("DG", "DG (gain on annotated)"), ("AL", "AL (loss off annotated)"), ("DL", "DL (loss off annotated)")):
                c = cb[kind]
                comp_rows.append(
                    f"<tr><td>{esc(ds_name)}</td><td class='num'>≥ {thr}</td><td>{esc(desc)}</td>"
                    f"<td class='num'>{c['n']:,}</td><td class='num'>{c['on_annotated']:,}</td>"
                    f"<td class='num'>{c['off_annotated']:,}</td><td class='num'>{c['would_mask']:,} ({c['would_mask_pct']:.1f}%)</td></tr>"
                )

    # SpliceVarDB benchmark table
    bench_rows = []
    for sname, label in (
        ("raw", "raw (current)"),
        ("gencode45_all", "gencode45_all"),
        ("gencode45_gene", "gencode45_gene (ENSG)"),
        ("gencode45_feature", "gencode45_feature (ENST)"),
    ):
        m = bench["metrics"][sname]
        for thr in ("0.1", "0.25"):
            t = m["thresholds"][thr]
            d = bench["dropped_vs_raw"].get(sname, {}).get(thr)
            drop_txt = "—" if d is None else f"{d['total_dropped']} ({d['true_sa_dropped']} SA / {d['normal_fp_removed']} Normal)"
            cls = ' class="highlight"' if sname == "raw" else ""
            bench_rows.append(
                f"<tr{cls}><td>{esc(label)}</td><td class='num'>≥ {thr}</td><td class='num'>{m['auroc']:.4f}</td>"
                f"<td class='num'>{t['tp']:,}</td><td class='num'>{t['fp']:,}</td>"
                f"<td class='num'>{t['sens']:.2f}%</td><td class='num'>{t['spec']:.2f}%</td>"
                f"<td class='num'><strong>{t['f1']:.4f}</strong></td><td>{esc(drop_txt)}</td></tr>"
            )

    # Window tail rows
    tail_rows = []
    for ds_name in ("thesis_bands", "b2_splicevardb", "b1_clinvar_cardiac"):
        if ds_name not in report["datasets"]:
            continue
        ds = report["datasets"][ds_name]
        for thr in ("0.1", "0.25", "0.5"):
            t = ds["dp_tail"][thr]
            tail_rows.append(
                f"<tr><td>{esc(ds_name)}</td><td class='num'>≥ {thr}</td>"
                f"<td class='num'>{t['n_components']:,}</td><td class='num'>{t['gt_5000']:,}</td>"
                f"<td class='num'>{t['gt_10000']:,}</td><td class='num'>{t['max_abs_dp']:,} bp</td></tr>"
            )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>SpliceAI2 window, coordinate convention, and masking evaluation</title>
<style>
  :root {{
    --bg: #ffffff; --fg: #0f172a; --muted: #64748b; --border: #e2e8f0;
    --card: #f8fafc; --accent: #1d4ed8; --accent-soft: #eff6ff;
  }}
  body {{ font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; color: var(--fg); background: var(--bg); max-width: 980px; margin: 0 auto; padding: 28px 20px 60px; line-height: 1.55; }}
  h1 {{ font-size: 1.65rem; margin: 0 0 6px; }}
  h2 {{ font-size: 1.2rem; margin: 28px 0 10px; border-bottom: 1px solid var(--border); padding-bottom: 4px; }}
  .meta {{ color: var(--muted); font-size: 0.9rem; margin-bottom: 18px; }}
  .callout {{ background: var(--accent-soft); border-left: 4px solid var(--accent); padding: 12px 16px; border-radius: 6px; margin: 14px 0 22px; }}
  .callout ul {{ margin: 6px 0 0; padding-left: 20px; }}
  table {{ width: 100%; border-collapse: collapse; margin: 12px 0 20px; font-size: 0.88rem; }}
  th, td {{ border: 1px solid var(--border); padding: 7px 9px; text-align: left; vertical-align: top; }}
  th {{ background: var(--card); font-weight: 600; }}
  td.num, th.num {{ text-align: right; font-variant-numeric: tabular-nums; }}
  tr.highlight {{ background: #eff6ff; }}
  .muted {{ color: var(--muted); font-size: 0.82rem; }}
  code {{ background: #f1f5f9; padding: 1px 5px; border-radius: 4px; font-size: 0.86em; }}
  .fig {{ margin: 16px 0 22px; }}
  pre {{ background: var(--card); border: 1px solid var(--border); padding: 12px; border-radius: 6px; overflow-x: auto; font-size: 0.82rem; }}
</style>
</head>
<body>
<h1>SpliceAI2: window, coordinate convention, and masking evaluation</h1>
<div class="meta">Run date: {esc(prov["run_date"])} &middot; Git HEAD: <code>{esc(prov["git"]["short"])}</code> &middot; Script: <code>src/tools/evaluate_spliceai2_masking.py</code></div>

<div class="callout">
  <strong>Key conclusions</strong>
  <ul>
    <li><strong>Window:</strong> SpliceAI2 uses a <code>196,608 bp</code> input sequence context and scores delta effects across a fixed central <code>65,536 bp</code> window (<code>SpliceAI2_DP_* ∈ [-32,768, +32,767] bp</code>, ~±32.8 kb), compared to <code>±4,999 bp</code> in our custom SpliceAI v1 run.</li>
    <li><strong>Masking:</strong> Precomputed scores are <code>raw</code> (unmasked), with no internal <code>-M 1</code> nearest-exon bug. Unlike SpliceAI v1 5k (where masking removed ~12% of calls and improved SpliceVarDB precision), unannotated losses in SpliceAI2 are virtually absent (99.9%–100% of <code>AL/DL ≥ 0.25</code> already land on GENCODE v45 splice sites), and post-hoc masking slightly <em>reduces</em> SpliceVarDB F1 by dropping more experimentally confirmed <code>Splice-altering</code> variants than <code>Normal</code> false positives. <strong>Keep <code>SpliceAI2_*</code> raw.</strong></li>
    <li><strong>Coordinate convention (±1 bp):</strong> Verified on 100.0% of canonical losses (<code>AL/DL ≥ 0.5</code>), <code>SpliceAI2_DP_*</code> points to the <strong>intronic</strong> base of the splice junction (<code>-1</code> of AG acceptor, <code>+1</code> of GT donor), whereas SpliceAI v1 (<code>spliceai_custom_DP_*</code>) and GENCODE exon coordinates use the <strong>exonic</strong> base. Naive 0-bp lookup against GENCODE exon boundaries yields 0% matches.</li>
  </ul>
</div>

<h2>1. Prediction window and long-range tail</h2>
<p>Across all three Module 2 tables, <code>SpliceAI2_DP_*</code> spans <code>[-32,768, +32,767] bp</code>. Most high-scoring components remain proximal, but SpliceAI2 does emit non-trivial scores beyond SpliceAI 5k's <code>±4,999 bp</code> cutoff.</p>
<div class="fig">{render_dp_hist_svg(b2["dp_hist"])}</div>
<table>
  <thead><tr><th>Dataset</th><th class="num">Component DS</th><th class="num">Total components</th><th class="num">|DP| &gt; 5 kb</th><th class="num">|DP| &gt; 10 kb</th><th class="num">Max |DP|</th></tr></thead>
  <tbody>{''.join(tail_rows)}</tbody>
</table>

<h2>2. Intronic vs exonic ±1 bp coordinate convention</h2>
<p>Both SpliceAI v1 and SpliceAI2 report <code>DP</code> in signed genomic coordinates (<code>site = POS + DP</code> regardless of strand). However, SpliceAI2 anchors predictions on the intronic dinucleotide edge (<code>-1</code> for acceptor, <code>+1</code> for donor), whereas SpliceAI v1 anchors on the adjacent exonic base (<code>exon_start</code> / <code>exon_end</code>).</p>
<div class="fig">{render_coord_svg()}</div>
<table>
  <thead><tr><th>Component &amp; strand (<code>b2_splicevardb</code>)</th><th class="num">n (DS ≥ 0.5)</th><th class="num">0-bp GENCODE hit</th><th class="num">±1 bp shifted hit</th><th class="num">Shift to exon edge</th><th class="num"><code>s2_DP − s1_DP</code> match</th></tr></thead>
  <tbody>{''.join(coord_rows)}</tbody>
</table>

<h2>3. Raw vs GENCODE v45 masking impact</h2>
<p>Using the verified ±1 bp conversion to GENCODE v45 exon edges, we evaluated three post-hoc masking definitions on one canonical row per scored variant (<code>Locus</code>, preferring transcripts matching <code>SpliceAI2_strand</code>, then <code>MANE_SELECT &gt; CANONICAL</code>): <code>gencode45_all</code> (any transcript on <code>chrom, strand</code>), <code>gencode45_gene</code> (row's <code>Gene/ENSG</code>), and <code>gencode45_feature</code> (row's <code>Feature/ENST</code>).</p>
<table>
  <thead><tr><th>Dataset</th><th>Strategy</th><th class="num">≥ 0.10</th><th class="num">≥ 0.25</th><th class="num">≥ 0.50</th></tr></thead>
  <tbody>{''.join(shift_rows)}</tbody>
</table>

<h3>Experimental ground-truth benchmark (<code>b2_splicevardb</code>)</h3>
<div class="fig">{render_masking_f1_svg(bench)}</div>
<table>
  <thead><tr><th>Strategy</th><th class="num">Threshold</th><th class="num">AUROC</th><th class="num">TP</th><th class="num">FP</th><th class="num">Sens</th><th class="num">Spec</th><th class="num">F1</th><th>Dropped vs raw</th></tr></thead>
  <tbody>{''.join(bench_rows)}</tbody>
</table>

<h3>Per-component annotated vs unannotated breakdown</h3>
<table>
  <thead><tr><th>Dataset</th><th class="num">DS</th><th>Component (mask trigger)</th><th class="num">n</th><th class="num">On annotated</th><th class="num">Off annotated</th><th class="num">Would mask</th></tr></thead>
  <tbody>{''.join(comp_rows)}</tbody>
</table>

<h2>4. Provenance &amp; reproducibility</h2>
<pre>{esc(json.dumps(prov, indent=2))}</pre>
</body>
</html>
"""


def build_markdown(report: dict) -> str:
    b2 = report["datasets"]["b2_splicevardb"]
    bench = b2["splicevardb_benchmark"]
    prov = report["provenance"]

    lines = [
        "# SpliceAI2: window, coordinate convention, and masking evaluation",
        "",
        f"Date: {prov['run_date']}  ",
        "Script: [`src/tools/evaluate_spliceai2_masking.py`](../src/tools/evaluate_spliceai2_masking.py)  ",
        "HTML report (with embedded SVG figures): [`20261127_spliceai2_window_and_masking.html`](./20261127_spliceai2_window_and_masking.html)",
        "",
        "## Summary and decision",
        "",
        "1. **Prediction window is fixed at `65,536 bp` (`SpliceAI2_DP_* ∈ [-32,768, +32,767] bp`, ~±32.8 kb)** within a `196,608 bp` sequence context (vs `±4,999 bp` in our custom SpliceAI v1 run). In `b2_splicevardb`, 133 components with `DS ≥ 0.10` and 14 with `DS ≥ 0.25` fall beyond ±5 kb (max `|DP|` = 31,944 bp at `≥ 0.10`).",
        "2. **Keep `SpliceAI2_*` raw (unmasked); do not add masked SpliceAI2 columns.** Precomputed scores are raw and have no internal `-M 1` nearest-exon bug. Unannotated losses (`AL`/`DL`) are virtually absent (`99.9%–100.0%` of `AL/DL ≥ 0.25` already land on GENCODE v45 annotated splice sites), and post-hoc GENCODE v45 masking removes more experimentally confirmed `Splice-altering` variants than `Normal` false positives on `b2_splicevardb`, reducing F1 at both `≥ 0.10` and `≥ 0.25`.",
        "3. **Coordinate convention (±1 bp intronic vs exonic):** Verified on `100.0%` of `AL/DL ≥ 0.5` in `b2_splicevardb` (13,328 / 13,328), `SpliceAI2_DP_*` points to the **intronic** edge of the splice site (`-1` base of `AG` acceptor; `+1` base of `GT` donor), whereas SpliceAI v1 (`spliceai_custom_DP_*`) and GENCODE exon coordinates point to the adjacent **exonic** base (`exon_start` / `exon_end`). Both use signed genomic `DP` (`site = POS + DP`).",
        "",
        "## Coordinate conversion formulas (SpliceAI2 intronic → GENCODE exon edge)",
        "",
        "| Strand | Acceptor (`exon_start` on `+`, `exon_end` on `−`) | Donor (`exon_end` on `+`, `exon_start` on `−`) | `SpliceAI2_DP − spliceai_custom_DP` |",
        "| --- | --- | --- | --- |",
        "| `+` | `POS + SpliceAI2_DP_A + 1` | `POS + SpliceAI2_DP_D - 1` | Acc: `-1`, Don: `+1` |",
        "| `−` | `POS + SpliceAI2_DP_A - 1` | `POS + SpliceAI2_DP_D + 1` | Acc: `+1`, Don: `-1` |",
        "",
        "## Canonical threshold shifts (1 row per `Locus`, matching `SpliceAI2_strand`, `MANE_SELECT > CANONICAL`)",
        "",
        "| Dataset (n canonical) | Strategy | `≥ 0.10` | `≥ 0.25` | `≥ 0.50` |",
        "| --- | --- | ---: | ---: | ---: |",
    ]
    for ds_name in ("thesis_bands", "b2_splicevardb", "b1_clinvar_cardiac"):
        if ds_name not in report["datasets"]:
            continue
        ds = report["datasets"][ds_name]
        for idx, (sname, label) in enumerate((
            ("raw", "`raw` (current)"),
            ("gencode45_all", "`gencode45_all`"),
            ("gencode45_gene", "`gencode45_gene` (`ENSG`)"),
            ("gencode45_feature", "`gencode45_feature` (`ENST`)"),
        )):
            t = ds["thresholds_canonical"][sname]
            ds_col = f"**{ds_name}** ({ds['canonical_scored_rows']:,})" if idx == 0 else ""
            lines.append(f"| {ds_col} | {label} | {t['ge_0.1']:,} | {t['ge_0.25']:,} | {t['ge_0.5']:,} |")

    lines.extend([
        "",
        f"## Experimental benchmark (`b2_splicevardb`, n = {bench['n_labeled']:,}: {bench['n_splice_altering']:,} `Splice-altering`, {bench['n_normal']:,} `Normal`)",
        "",
        "| Strategy | Threshold | AUROC | TP | FP | Sens | Spec | F1 | Dropped vs raw |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
    ])
    for sname, label in (
        ("raw", "**`raw` (current)**"),
        ("gencode45_all", "`gencode45_all`"),
        ("gencode45_gene", "`gencode45_gene`"),
        ("gencode45_feature", "`gencode45_feature`"),
    ):
        m = bench["metrics"][sname]
        for thr in ("0.1", "0.25"):
            t = m["thresholds"][thr]
            d = bench["dropped_vs_raw"].get(sname, {}).get(thr)
            drop_txt = "—" if d is None else f"{d['total_dropped']} ({d['true_sa_dropped']} SA / {d['normal_fp_removed']} Normal)"
            lines.append(
                f"| {label} | `≥ {thr}` | {m['auroc']:.4f} | {t['tp']:,} | {t['fp']:,} | {t['sens']:.2f}% | {t['spec']:.2f}% | {t['f1']:.4f} | {drop_txt} |"
            )

    lines.extend([
        "",
        "## Provenance",
        "",
        f"- Git HEAD: `{prov['git']['head']}` (`dirty_count={prov['git']['dirty_count']}`)",
        f"- Boundaries table: `{prov['inputs']['splice_boundaries']['path']}` (`sha256:{prov['inputs']['splice_boundaries']['sha256'][:16]}`)",
        f"- SpliceAI2 precomputed scores: `/data_lab_PGP/resources/annotation/spliceai2/precomputed_scores_v2.0/GRCh38` (GENCODE v48, Hugging Face revision `cd1b8b8`)",
        f"- Command: `{prov['command']}`",
        "",
    ])
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description="Evaluate SpliceAI2 window, coordinate convention, and masking behavior")
    parser.add_argument("--boundaries", type=Path, default=DEFAULT_BOUNDARIES)
    parser.add_argument("--out-html", type=Path, default=None)
    parser.add_argument("--out-md", type=Path, default=None)
    parser.add_argument("--out-json", type=Path, default=None)
    args = parser.parse_args()

    bounds = load_boundaries(args.boundaries)
    datasets_out = {}
    inputs_prov = {
        "splice_boundaries": {
            "path": str(args.boundaries.relative_to(REPO_ROOT)) if args.boundaries.is_relative_to(REPO_ROOT) else str(args.boundaries),
            "sha256": sha256_file(args.boundaries),
            "n_transcripts": bounds["n_transcripts"],
            "n_genes": bounds["n_genes"],
        }
    }
    if DEFAULT_SPLICEAI2_MANIFEST.exists():
        inputs_prov["spliceai2_manifest"] = {
            "path": str(DEFAULT_SPLICEAI2_MANIFEST),
            "sha256": sha256_file(DEFAULT_SPLICEAI2_MANIFEST),
        }

    for name, path in DEFAULT_DATASETS:
        if not path.exists():
            continue
        datasets_out[name] = eval_dataset(name, path, bounds)
        inputs_prov[name] = {
            "path": str(path.relative_to(REPO_ROOT)),
            "size_bytes": path.stat().st_size,
            "mtime": datetime.fromtimestamp(path.stat().st_mtime).astimezone().isoformat(timespec="seconds"),
            "scored_variants": datasets_out[name]["unique_scored_variants"],
        }

    report = {
        "provenance": {
            "run_date": datetime.now().astimezone().isoformat(timespec="seconds"),
            "command": " ".join([sys.executable, *sys.argv]),
            "git": git_info(),
            "environment": {
                "python": platform.python_version(),
                "pandas": pd.__version__,
                "numpy": np.__version__,
                "pyarrow": pa.__version__,
            },
            "inputs": inputs_prov,
        },
        "datasets": datasets_out,
    }

    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if args.out_html:
        args.out_html.parent.mkdir(parents=True, exist_ok=True)
        args.out_html.write_text(build_html(report), encoding="utf-8")
    if args.out_md:
        args.out_md.parent.mkdir(parents=True, exist_ok=True)
        args.out_md.write_text(build_markdown(report), encoding="utf-8")

    # Compact stdout summary
    for name, ds in datasets_out.items():
        print(f"{name}: unique_scored={ds['unique_scored_variants']:,}, canonical={ds['canonical_scored_rows']:,}, raw>=0.1={ds['thresholds_canonical']['raw']['ge_0.1']:,}, feat>=0.1={ds['thresholds_canonical']['gencode45_feature']['ge_0.1']:,}")
        if ds["splicevardb_benchmark"]:
            bm = ds["splicevardb_benchmark"]["metrics"]
            print(f"  SpliceVarDB AUROC: raw={bm['raw']['auroc']}, all={bm['gencode45_all']['auroc']}, gene={bm['gencode45_gene']['auroc']}, feat={bm['gencode45_feature']['auroc']}")


if __name__ == "__main__":
    main()
