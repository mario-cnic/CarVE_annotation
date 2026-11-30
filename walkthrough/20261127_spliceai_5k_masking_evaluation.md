# SpliceAI 5k (`-d 4999`) masking evaluation: raw vs literal `-M 1` vs GENCODE v45 multi-exon (`PR-05`)

Date: 2026-11-27  
Script: [`src/tools/evaluate_spliceai_masking.py`](../src/tools/evaluate_spliceai_masking.py)  
HTML report (with embedded figures): [`20261127_spliceai_5k_masking_evaluation.html`](./20261127_spliceai_5k_masking_evaluation.html)

## Summary and decision

1. **Keep inference and the score cache permanently at `mask=0` (`raw`).** In SpliceAI (`spliceai/utils.py:159-201`), `mask=1` is an exact deterministic post-hoc function of `(POS, SYMBOL, DS_*, DP_*)` (including indels); it does not affect model inference, `argmax`, or `DP_*`. Keeping `SPLICEAI_ANNOTATE` and `annotation_cache` at `mask=0` preserves full information and avoids cache invalidation or cluster recomputation.
2. **Use GENCODE v45 multi-exon masking at the row's own transcript (`Feature` / `ENST`) level** for the new `spliceai_custom_masked_*` columns in `PR-06`, while keeping `spliceai_custom_*` raw columns and `SPLICE_MAX_UNIFIED` intact.
3. **Do not adopt literal SpliceAI `-M 1` (`grch38.txt`) for `-d 4999` production tables.** At ±5 kb, comparing against a single nearest exon boundary (`dist_exon_bdry`) drops genuine multi-exon splice losses (51 true `Splice-altering` variants lost at `>= 0.2` on SpliceVarDB vs `gencode45_feature`) and leaves annotated-site gains on neighbouring exons unmasked.
4. **`Feature` (`ENST`) beats `Gene` (`ENSG` union) on SpliceVarDB in both directions:** on the 46 canonical disagreements at `>= 0.2`, `Feature` catches 21/24 (87.5%) true `Splice-altering` variants that `Gene` falsely masked (because a minor GENCODE isoform happened to have an exon boundary at a cryptic site), whereas `Gene`-only positives were 13/22 (59.1%) `Normal` (losses of minor-isoform-only exon boundaries).

---

## Provenance and coordinate verification

| Input | Path | SHA-256 (first 16) |
| --- | --- | --- |
| SpliceAI internal annotation | `/data_lab_PGP/shared/utils/conda_envs/spliceai_env/lib/python3.10/site-packages/spliceai/annotations/grch38.txt` | `565c0ea83f66b221` (19,305 genes, GENCODE v24) |
| GENCODE v45 GTF | `/home/mruizp/gencode_build/gencode.v45.annotation.gtf.gz` | `56a166e4a43c934a` (252,930 transcripts, 63,187 genes) |
| Thesis bands table | `nf_work/annotation_out/thesis_bands_20261126/tables/thesis_bands_20261126.parsed.clean.pq` | 736,419 rows (183,940 scored; 31,572 canonical variant-gene rows) |
| SpliceVarDB benchmark | `nf_work/annotation_out/b2_splicevardb_20261123/tables/b2_splicevardb_20261123.parsed.clean.pq` | 587,427 rows (331,831 scored; 27,919 canonical; 13,373 `Splice-altering`/`Normal`) |
| ClinVar cardiac benchmark | `nf_work/annotation_out/b1_clinvar_cardiac_20261112/tables/b1_clinvar_cardiac_20261112.parsed.clean.pq` | 482,264 rows (278,536 scored; 32,555 canonical) |

**0-bp coordinate and strand sanity check (`b2_splicevardb`, all scored rows with `DS >= 0.5`):**
- `+` strand: `AL >= 0.5` lands at exact 0-bp offset on a GENCODE v45 acceptor in **25,396 / 25,605 (99.18%)**; `DL >= 0.5` on a donor in **24,122 / 24,179 (99.76%)**.
- `-` strand: `AL >= 0.5` lands on an acceptor in **24,086 / 24,311 (99.07%)**; `DL >= 0.5` on a donor in **23,086 / 23,185 (99.57%)**.

---

## 1. Threshold shifts across datasets (canonical 1 row per `Locus x Gene`, MANE Select > Canonical)

| Dataset (n canonical) | Strategy | `>= 0.2` | `>= 0.5` | `>= 0.8` | Coverage |
| --- | --- | ---: | ---: | ---: | ---: |
| **thesis_bands** (31,572; `TTN`, `MYBPC3`, `FLNC`) | `raw` (`mask=0`) | 1,247 | 589 | 382 | 31,572 |
| | `literal_M1` (`grch38.txt`) | 1,079 | 566 | 376 | 31,572 |
| | `gencode45_feature` (`ENST`) | **1,099** | **571** | **378** | 31,572 |
| | `gencode45_gene` (`ENSG` union) | 1,100 | 571 | 378 | 31,572 |
| **b2_splicevardb** (27,919) | `raw` (`mask=0`) | 8,784 | 7,140 | 5,477 | 27,919 |
| | `literal_M1` (`grch38.txt`) | 8,526 | 7,056 | 5,431 | 27,919 |
| | `gencode45_feature` (`ENST`) | **8,610** | **7,111** | **5,460** | 27,919 |
| | `gencode45_gene` (`ENSG` union) | 8,604 | 7,098 | 5,463 | 27,919 |
| **b1_clinvar_cardiac** (32,555) | `raw` (`mask=0`) | 1,428 | 871 | 727 | 32,555 |
| | `literal_M1` (`grch38.txt`) | 1,240 | 846 | 723 | 32,555 |
| | `gencode45_feature` (`ENST`) | **1,249** | **849** | **724** | 32,555 |
| | `gencode45_gene` (`ENSG` union) | 1,260 | 855 | 724 | 32,555 |

Masking removes ~12% of `>= 0.2` calls in `thesis_bands` (1,247 -> 1,099) and `b1_clinvar_cardiac` (1,428 -> 1,249), mostly in exonic coding and intronic regions where raw `DS_AL`/`DS_DL` reflected noise at non-annotated sites or `DS_AG`/`DS_DG` strengthened an existing annotated splice site.

### Region breakdown on `thesis_bands` (canonical, `>= 0.2` / `>= 0.5`)

| Region | n | `raw` | `literal_M1` | `gencode45_feature` | `gencode45_gene` |
| --- | ---: | ---: | ---: | ---: | ---: |
| `canonical_splice_1_2` | 247 | 241 / 236 | 241 / 236 | 241 / 236 | 241 / 236 |
| `exonic_splice_region` | 409 | 129 / 74 | 126 / 71 | 127 / 74 | 127 / 74 |
| `extended_splice_3_20` | 2,122 | 258 / 124 | 231 / 118 | 233 / 120 | 232 / 120 |
| `exonic_coding` | 17,010 | 447 / 113 | 342 / 103 | 359 / 103 | 361 / 103 |
| `proximal_intronic_21_100` | 6,206 | 125 / 35 | 110 / 33 | 110 / 33 | 110 / 33 |
| `deep_intronic_gt100` | 5,319 | 47 / 7 | 29 / 5 | 29 / 5 | 29 / 5 |

---

## 2. Experimental ground-truth benchmark (`b2_splicevardb`, n = 13,373: 7,548 `Splice-altering`, 5,825 `Normal`)

| Strategy | AUROC | `>= 0.2` TP | `>= 0.2` FP | `>= 0.2` Sens | `>= 0.2` Spec | `>= 0.2` Prec | `>= 0.2` F1 | `>= 0.5` F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `raw` (`mask=0`) | 0.9589 | 6,430 | 186 | 85.19% | 96.81% | 97.19% | 0.9079 | 0.8482 |
| `literal_M1` (`grch38.txt`) | 0.9561 | 6,346 | 150 | 84.08% | 97.42% | 97.69% | 0.9037 | 0.8450 |
| **`gencode45_feature` (`ENST`)** | **0.9591** | **6,397** | **151** | **84.75%** | **97.41%** | **97.69%** | **0.9076** | **0.8480** |
| `gencode45_gene` (`ENSG` union) | 0.9570 | 6,385 | 161 | 84.59% | 97.24% | 97.54% | 0.9061 | 0.8464 |

### Why literal `-M 1` loses sensitivity at `-d 4999`
- Across canonical rows, `literal_M1` zeroes out **230** (`thesis_bands`), **3,420** (`b2_splicevardb`), and **333** (`b1_clinvar_cardiac`) loss components (`DS_AL`/`DS_DL >= 0.2`) that land on a genuine annotated GENCODE v45 splice site (and **68 / 1,725 / 129** at `>= 0.5`).
- This drops `MAX` below `0.2` for **25 / 145 / 40** canonical variants respectively (e.g., 17 in `TTN` in `thesis_bands`; 6 in `BRCA1`, 4 in `MLH1`, 3 in `BRCA2`/`PALB2` in `b2_splicevardb`; `LMNA`, `FBN1`, `RAF1`, `KCNQ1` in `b1_clinvar_cardiac`).
- On `b2_splicevardb` labeled disagreements where `gencode45_gene >= 0.2` and `literal_M1 < 0.2`, **61 / 80 (76.3%)** are experimentally confirmed `Splice-altering`.

### Why `Feature` (`ENST`) beats `Gene` (`ENSG` union)
- On `b2_splicevardb` canonical rows, `gencode45_feature` and `gencode45_gene` disagree at `>= 0.2` on **46** labeled variants:
  - `Feature >= 0.2` & `Gene < 0.2`: **21 / 24 (87.5%) are `Splice-altering`** (only 3 `Normal`). Taking the union of all GENCODE transcripts lets minor/rare/NMD isoforms mask genuine cryptic gains in the canonical transcript.
  - `Gene >= 0.2` & `Feature < 0.2`: **13 / 22 (59.1%) are `Normal`** (only 9 `Splice-altering`). Keeping losses on minor-isoform-only exons inflates false positives.
- On `all_rows` (where every row is a `(variant, transcript)` pair), `Feature` also keeps the masked score transcript-specific — e.g. in `KRAS` (`b1_clinvar_cardiac`), each row (`KRAS4A` vs `KRAS4B`) is masked against its own exon structure rather than pooling exons from other isoforms.

---

## Column contract proposal for `PR-06`

- Keep existing raw columns (`spliceai_custom_DS_*`, `spliceai_custom_DP_*`, `spliceai_custom_MAX`, `SPLICE_MAX_UNIFIED`) unchanged.
- Add transcript-level GENCODE v45 multi-exon masked columns:
  - `spliceai_custom_masked_DS_AG`, `spliceai_custom_masked_DS_AL`, `spliceai_custom_masked_DS_DG`, `spliceai_custom_masked_DS_DL`
  - `spliceai_custom_masked_MAX`
  - `spliceai_custom_masked_status` (`masked` when `Feature` is in the GENCODE v45 exon-boundary table and `spliceai_custom_MAX` is scored; `no_transcript_exons` if scored but `Feature` is absent; `not_covered` when `spliceai_custom_MAX` is missing — preserving masked `0.0` vs missing `NaN`).
- Note: if a downstream consumer (such as Mario's thesis) also needs gene-union masking, `evaluate_spliceai_masking.py` can compute it on demand from the raw `DS_*/DP_*` columns without duplicating 5 more columns in production tables.
