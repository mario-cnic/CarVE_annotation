# SpliceAI2: window, coordinate convention, and masking evaluation

Date: 2026-11-27T22:42:24+01:00  
Script: [`src/tools/evaluate_spliceai2_masking.py`](../src/tools/evaluate_spliceai2_masking.py)  
HTML report (with embedded SVG figures): [`20261127_spliceai2_window_and_masking.html`](./20261127_spliceai2_window_and_masking.html)

## Summary and decision

1. **Prediction window is fixed at `65,536 bp` (`SpliceAI2_DP_* ∈ [-32,768, +32,767] bp`, ~±32.8 kb)** within a `196,608 bp` sequence context (vs `±4,999 bp` in our custom SpliceAI v1 run). In `b2_splicevardb`, 133 components with `DS ≥ 0.10` and 14 with `DS ≥ 0.25` fall beyond ±5 kb (max `|DP|` = 31,944 bp at `≥ 0.10`).
2. **Keep `SpliceAI2_*` raw (unmasked); do not add masked SpliceAI2 columns.** Precomputed scores are raw and have no internal `-M 1` nearest-exon bug. Unannotated losses (`AL`/`DL`) are virtually absent (`99.9%–100.0%` of `AL/DL ≥ 0.25` already land on GENCODE v45 annotated splice sites), and post-hoc GENCODE v45 masking removes more experimentally confirmed `Splice-altering` variants than `Normal` false positives on `b2_splicevardb`, reducing F1 at both `≥ 0.10` and `≥ 0.25`.
3. **Coordinate convention (±1 bp intronic vs exonic):** Verified on `100.0%` of `AL/DL ≥ 0.5` in `b2_splicevardb` (13,328 / 13,328), `SpliceAI2_DP_*` points to the **intronic** edge of the splice site (`-1` base of `AG` acceptor; `+1` base of `GT` donor), whereas SpliceAI v1 (`spliceai_custom_DP_*`) and GENCODE exon coordinates point to the adjacent **exonic** base (`exon_start` / `exon_end`). Both use signed genomic `DP` (`site = POS + DP`).

## Coordinate conversion formulas (SpliceAI2 intronic → GENCODE exon edge)

| Strand | Acceptor (`exon_start` on `+`, `exon_end` on `−`) | Donor (`exon_end` on `+`, `exon_start` on `−`) | `SpliceAI2_DP − spliceai_custom_DP` |
| --- | --- | --- | --- |
| `+` | `POS + SpliceAI2_DP_A + 1` | `POS + SpliceAI2_DP_D - 1` | Acc: `-1`, Don: `+1` |
| `−` | `POS + SpliceAI2_DP_A - 1` | `POS + SpliceAI2_DP_D + 1` | Acc: `+1`, Don: `-1` |

## Canonical threshold shifts (1 row per `Locus`, matching `SpliceAI2_strand`, `MANE_SELECT > CANONICAL`)

| Dataset (n canonical) | Strategy | `≥ 0.10` | `≥ 0.25` | `≥ 0.50` |
| --- | --- | ---: | ---: | ---: |
| **thesis_bands** (30,547) | `raw` (current) | 694 | 439 | 216 |
|  | `gencode45_all` | 678 | 435 | 215 |
|  | `gencode45_gene` (`ENSG`) | 677 | 434 | 211 |
|  | `gencode45_feature` (`ENST`) | 675 | 434 | 211 |
| **b2_splicevardb** (49,380) | `raw` (current) | 14,900 | 12,900 | 11,073 |
|  | `gencode45_all` | 14,704 | 12,853 | 11,059 |
|  | `gencode45_gene` (`ENSG`) | 14,657 | 12,778 | 10,955 |
|  | `gencode45_feature` (`ENST`) | 14,662 | 12,783 | 10,962 |
| **b1_clinvar_cardiac** (31,247) | `raw` (current) | 1,224 | 835 | 685 |
|  | `gencode45_all` | 1,136 | 832 | 685 |
|  | `gencode45_gene` (`ENSG`) | 1,131 | 825 | 674 |
|  | `gencode45_feature` (`ENST`) | 1,126 | 821 | 674 |

## Experimental benchmark (`b2_splicevardb`, n = 24,055: 12,748 `Splice-altering`, 11,307 `Normal`)

| Strategy | Threshold | AUROC | TP | FP | Sens | Spec | F1 | Dropped vs raw |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| **`raw` (current)** | `≥ 0.1` | 0.9669 | 10,996 | 253 | 86.26% | 97.76% | 0.9164 | — |
| **`raw` (current)** | `≥ 0.25` | 0.9669 | 9,992 | 84 | 78.38% | 99.26% | 0.8756 | — |
| `gencode45_all` | `≥ 0.1` | 0.9677 | 10,948 | 225 | 85.88% | 98.01% | 0.9153 | 76 (48 SA / 28 Normal) |
| `gencode45_all` | `≥ 0.25` | 0.9677 | 9,965 | 83 | 78.17% | 99.27% | 0.8743 | 28 (27 SA / 1 Normal) |
| `gencode45_gene` | `≥ 0.1` | 0.9673 | 10,910 | 225 | 85.58% | 98.01% | 0.9136 | 114 (86 SA / 28 Normal) |
| `gencode45_gene` | `≥ 0.25` | 0.9673 | 9,905 | 83 | 77.70% | 99.27% | 0.8713 | 88 (87 SA / 1 Normal) |
| `gencode45_feature` | `≥ 0.1` | 0.9678 | 10,930 | 220 | 85.74% | 98.05% | 0.9147 | 99 (66 SA / 33 Normal) |
| `gencode45_feature` | `≥ 0.25` | 0.9678 | 9,916 | 80 | 77.78% | 99.29% | 0.8720 | 80 (76 SA / 4 Normal) |

## Provenance

- Git HEAD: `aae87e4ccb607734be2418ff72db3a00a37f0da1` (`dirty_count=7`)
- Boundaries table: `resources/splice_boundaries.grch38.gencode45.tsv.gz` (`sha256:d9c56c5a16c482dc`)
- SpliceAI2 precomputed scores: `/data_lab_PGP/resources/annotation/spliceai2/precomputed_scores_v2.0/GRCh38` (GENCODE v48, Hugging Face revision `cd1b8b8`)
- Command: `/home/mruizp/apps/miniforge3/bin/python3 src/tools/evaluate_spliceai2_masking.py --out-html walkthrough/20261127_spliceai2_window_and_masking.html --out-md walkthrough/20261127_spliceai2_window_and_masking.md`
