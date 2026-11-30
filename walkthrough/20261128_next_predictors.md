# Next predictors for Module 2: choice and order (PR-01)

Date: 2026-11-28 (Madrid). Source: the thesis inventory `Mario_thesis/docs/MODELS.md` (Kanvas `F1-01`), which holds the evidence tag of every cell ([L] local file, [P] PubMed record, [W] web summary to confirm, [U] unverified). Only what matters for this decision is repeated here.

## Choice

**AbSplice, with heart left ventricle (LV) as the primary tissue.** Implementation is a separate task (`PR-07`); the other candidates follow in the order below. The order is an INFERENCE from the inventory, not a measurement.

| # | Candidate | Task | Why this place |
|---|---|---|---|
| 1 | AbSplice (GTEx tissue-specific aberrant splicing, DNA-based) | PR-07 | Adds tissue specificity that SpliceAI, Pangolin, SPiP, LaBranchoR and AVI lack. Not ClinVar-trained (RNA-seq outliers) [W]. Precomputed hg38 SNV scores for 49 tissues on Zenodo (v4, 2024-03; about 24 GB) [W]. Code MIT; models and scores CC BY-NC 4.0 [W], which fits an academic thesis. |
| 2 | NCBoost (v2 to verify) | PR-08 | Only candidate for the UTR / deep-intron gap: no UTR-trained predictor is verified in the island or Module 2. Training set is 737 curated pathogenic non-coding variants [P]; ClinVar overlap not checked. |
| 3 | popEVE | PR-09 | Newest missense model (Nat Genet 2025) [P]. Needs a licence and precomputed-score check first. Population frequency enters the model, so it needs thought before it is compared with label-free models. |
| 4 | SQUIRLS | PR-10 | Useful as a deliberately ClinVar-trained contrast model (ClinVar 2019-11-11 release for positives and negatives) [W]; weak on SPiP's own benchmark (AUC 0.766) [P]. |
| 5 | PrimateAI-3D | PR-11 | Blocked by a signed Illumina academic agreement and no redistribution [W]; dbNSFP already carries the older PrimateAI. Do not label that column as PrimateAI-3D. |
| 6 | MMSplice | PR-12 | AbSplice builds on MMSplice features, so the gain over AbSplice is probably small [U]. Lowest priority. |

Not assessed: SAI-10k-calc (named in the PR-01 description) is not in the thesis inventory and is not verified here; no task was created for it. Decide whether it is worth a look once PR-05/PR-06 results are read, since Module 2 already runs SpliceAI at a 4,999 bp window.

## AbSplice tissue

Recommendation: **Heart - Left Ventricle** as the single primary tissue. Rationale (INFERENCE): the thesis diseases are hypertrophic and dilated cardiomyopathy, whose disease tissue is ventricular myocardium; the atrial appendage is atrial. Mario agreed on 2026-11-28 ("supongo que el vent izq"). Rules to freeze in the analysis plan (TH-013) before any run:

- Tissue-specific LV score is the primary arm. The Zenodo record recommends the maximum across tissues when a single score is needed [W]; use it only as a sensitivity arm, not as the primary, because it mixes in tissues unrelated to the disease.
- Heart atrial appendage: sensitivity only, if at all.
- Check, on the file, that the LV column exists and has non-missing values for MYBPC3, TTN and FLNC; the search result did not list the 49 tissue names [W], so LV inclusion is not confirmed yet.

## Known limits

- Precomputed AbSplice-DNA covers SNVs only [W]. Indels need the model to be run (inference cost to estimate), or they stay unscored and must be reported as `not_covered`, never as 0.
- The precomputed bundle contains SpliceAI scores whose terms are academic / not-for-profit only [W]. Thesis outputs hold aggregates per band, so this does not block use; redistribution of per-variant scores would.
- All licence statements marked [W] come from search summaries. Read the repository `LICENSE` files before the implementation task.
