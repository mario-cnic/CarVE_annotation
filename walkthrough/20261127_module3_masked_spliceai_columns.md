# Module 3 handoff: masked SpliceAI 5k columns (PR-06)

Written 2026-11-27 in `annotation_pipeline_new` (Module 2). Module 3 (`clinical_variant_prioritization`, HEAD `2ec8635`) was only grepped read-only, nothing there was edited, so nothing below is checked against Module 3's behaviour. Labels: FACT (code, table or run read now), INFERENCE, PROPOSAL.

Applies to tables parsed with `--splice-boundary-table` (the pipeline passes it by default, `nextflow.config` `splice_boundary_table`). Older tables lack the columns.

## New columns (all per row = variant x transcript)

| Column | Type | Meaning |
| --- | --- | --- |
| `spliceai_custom_masked_DS_AG`, `_DS_AL`, `_DS_DG`, `_DS_DL` | float 0-1 | the raw custom delta score after SpliceAI's `-M 1` mask |
| `spliceai_custom_masked_MAX` | float 0-1 | maximum of the four masked scores |
| `spliceai_custom_masked_status` | string | `masked` / `not_covered` / `no_transcript_exons` / `not_annotated` |

- FACT: the mask is SpliceAI's own rule (`spliceai/utils.py`, `mask=1`), applied at parse time against the row transcript's GENCODE 45 splice sites (acceptors of exons 2..n, donors of exons 1..n-1, strand-aware, TSS/TES excluded; a site is `POS + DP`). A gain on an annotated acceptor/donor becomes 0.0; a loss that does not land on an annotated site becomes 0.0.
- FACT: `0.0` is a score (masked or genuinely zero). Null means no score. `no_transcript_exons`: the row's `Feature` is missing from the GENCODE 45 table or on another chromosome; scores are null. `not_covered`: the row has no raw `spliceai_custom_*` score. `not_annotated`: table parsed without the splice-site table.
- FACT: unchanged: `spliceai_custom_DS_*`, `_DP_*`, `spliceai_custom_MAX`, `spliceai_custom_match`, `SPLICE_MAX_UNIFIED`, `SPLICEAI_*`. Module 2 still uses the raw maximum for the unified score; thresholds and any switch to the masked score are Module 3's decision.
- FACT: the SpliceAI run and its score cache stay at `mask=0`. No cache version change and no recomputation was needed.

## Why transcript level, and what the evaluation found (PR-05)

Full evidence in [20261127_spliceai_5k_masking_evaluation.md](./20261127_spliceai_5k_masking_evaluation.md) (script `src/tools/evaluate_spliceai_masking.py`).

- FACT (SpliceVarDB, 13,373 labelled canonical rows): masking at the row transcript has the best AUROC of the four variants tried (0.9591; raw 0.9589; gene-union 0.9570; literal `-M 1` 0.9561) and removes 35 false positives at >= 0.2 against raw (186 -> 151).
- FACT: literal `-M 1` with SpliceAI's bundled GENCODE v24 `grch38.txt` zeroes genuine multi-exon losses at `-d 4999` (it compares to one nearest boundary), which is why it was not adopted.
- FACT: counts at >= 0.2 drop by about 12% on the thesis-band and ClinVar-cardiac tables (1,247 -> 1,099; 1,428 -> 1,249 canonical rows).

## Caveats for using the columns

- FACT: the mask is applied after SpliceAI chose the strongest site of each type. A masked `0.0` means the strongest change of that type was a gain at an annotated site or a loss at an unannotated one. It does not prove the absence of a weaker cryptic site that the argmax hid. INFERENCE: this is the limit a pre-argmax mask (PR-04) would remove.
- FACT: values differ between the transcript rows of one variant and gene, because each row is masked against its own transcript. Raw values are the same across those rows. Do not collapse rows to one value without choosing the transcript (MANE Select > canonical was used in the evaluation).
- FACT: a single-exon transcript (10% of GENCODE 45 transcripts) has no splice sites, so every loss is zeroed and gains stay; a transcript missing from GENCODE 45 gets `no_transcript_exons` instead.
- PROPOSAL: do not swap the masked score in for the raw one without re-checking the thresholds you use on the benchmark tables; the per-threshold shifts are tabulated in the evaluation note above (about 12% fewer rows at >= 0.2 on two of the three tables).
- Module 3 column reads: FACT, a read-only grep of `src/`, `scripts/` and `tests/` found only explicit names (`spliceai_custom_MAX`, `spliceai_custom_match`) and no prefix or `like=` selector, so the new columns are not picked up by accident. `SELECT *` paths in `src/engine/duckdb_manager.py` will carry them as extra columns.

## Checks

- FACT (local, 2026-11-27): the production function reproduces the PR-05 `gencode45_feature` definition exactly: 0 mismatches in `DS_AG/AL/DG/DL` and `MAX` on all scored rows of `b2_splicevardb_20261123` (331,831), `thesis_bands_20261126` (183,940) and `b1_clinvar_cardiac_20261112` (278,536); every row came out `masked` (no `no_transcript_exons`). No table had DS present with DP missing.
- FACT (local): `an_spliceai2_fixture` (9 synthetic variants, 174 rows; annotated VCF from the 2026-11-23 cluster run) re-parsed into a scratch directory: raw `spliceai_custom_*` and `SPLICE_MAX_UNIFIED` equal the cluster table; chunked (`--chunk-rows 20`) equals whole; 14 rows `masked`, 160 `not_covered`; without the table every row is `not_annotated` and all other columns are identical.
- PENDING: cluster run of the pipeline with the new parameter (the resource, the `vcf_to_table.nf` argument and the md5 line in `annotate_vcf.nf` are not exercised by a local parse).

## Resource

`resources/splice_boundaries.grch38.gencode45.tsv.gz` (+ `.manifest.json`): 252,930 transcripts (26,115 single-exon) from `gencode.v45.annotation.gtf.gz`, the same GTF as `transcript_exons.grch38.gencode45.tsv` (GTF sha256 `56a166e4...`). Built by `src/python/build_splice_boundary_table.py`; all transcripts, not only coding ones, because VEP rows include lncRNA and NMD transcripts.

## Open question for the human

PROPOSAL: a decision record in `carve-platform` is needed only if Module 3 starts to read the masked columns. Not written here.
