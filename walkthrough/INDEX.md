# Walkthrough index

One line per walkthrough, newest first (date = date in the file name). Add a line here when a walkthrough is created. Titles are copied from each file's first heading.

| Date | File | Title |
| --- | --- | --- |
| 2026-11-30 | [20261130_locked_annotation_envs.md](./20261130_locked_annotation_envs.md) | Rebuildable environments for SpliceAI, Pangolin and VCF tools (RP-01) |
| 2026-11-29 | [20261129_absplice_pr07.md](./20261129_absplice_pr07.md) | AbSplice (heart left ventricle) in Module 2 (PR-07) |
| 2026-11-28 | [20261128_next_predictors.md](./20261128_next_predictors.md) | Next predictors for Module 2: choice and order (PR-01) |
| 2026-11-27 | [20261127_spliceai2_window_and_masking.html](./20261127_spliceai2_window_and_masking.html) ([md](./20261127_spliceai2_window_and_masking.md)) | SpliceAI2: window, coordinate convention, and masking evaluation |
| 2026-11-27 | [20261127_module3_masked_spliceai_columns.md](./20261127_module3_masked_spliceai_columns.md) | Module 3 handoff: masked SpliceAI 5k columns `spliceai_custom_masked_*` (PR-06) |
| 2026-11-27 | [20261127_spliceai_5k_masking_evaluation.html](./20261127_spliceai_5k_masking_evaluation.html) ([md](./20261127_spliceai_5k_masking_evaluation.md)) | SpliceAI 5k (`-d 4999`) masking evaluation: raw vs literal `-M 1` vs GENCODE v45 multi-exon (`PR-05`) |
| 2026-11-24 | [20261124_legacy_scoring_columns_removed.md](./20261124_legacy_scoring_columns_removed.md) | Module 2 no longer writes variant scores, tiers, ACMG tags or the Pangolin heart columns (SF-06, SF-07) |
| 2026-11-24 | [20261124_nmd_at_premature_stop.md](./20261124_nmd_at_premature_stop.md) | NMD judged at the premature stop codon (SF-01) |
| 2026-11-23 | [20261123_module3_site_an_and_spliceai2.md](./20261123_module3_site_an_and_spliceai2.md) | Module 3 handoff: gnomAD site AN for PM2 (SF-02) and SpliceAI2 columns (PR-03) |
| 2026-11-10 | [20261110_utrannotator_deterministic_fork.md](./20261110_utrannotator_deterministic_fork.md) | UTRAnnotator: deterministic copy reporting every uORF class (PRED-15) |
| 2026-11-06 | [20261106_spliceai2_inclusion.md](./20261106_spliceai2_inclusion.md) | SpliceAI2: inclusion study for Module 2 |
| 2026-11-05 | [20261105_review_session_fixes.md](./20261105_review_session_fixes.md) | Review session 2026-11-04/05: what was fixed, how it was checked, what is left |
| 2026-11-05 | [20261105_module3_table_contract_changes.md](./20261105_module3_table_contract_changes.md) | Module 3 handoff: table contract changes of the 2026-11-04/05 review |
| 2026-11-04 | [20261104_gene_constraint_gnomad_v412.md](./20261104_gene_constraint_gnomad_v412.md) | Gene constraint from gnomAD v4.1.2 (pLI, LOEUF, missense Z) |
| 2026-11-04 | [20261104_utrannotator_high_impact_grading.md](./20261104_utrannotator_high_impact_grading.md) | UTRAnnotator: high-impact grading of 5'UTR uORF changes (PRED-13) |
| 2026-10-22 | [20261022_predictor_score_cache.md](./20261022_predictor_score_cache.md) | Predictor score cache for SpliceAI and Pangolin |
| 2026-10-19 | [20261019_alphagenome_inclusion_study.md](./20261019_alphagenome_inclusion_study.md) | AlphaGenome / AlphaGenome Atlas: inclusion study for Module 2 |
| 2026-10-19 | [20261019_F1830_run_timing.md](./20261019_F1830_run_timing.md) | F1830_union vs F2005_union: run time and failures |
| 2026-10-15 | [20261015_code_bloat_cleanup.md](./20261015_code_bloat_cleanup.md) | Dead code and comment cleanup |
| 2026-10-14 | [20261014_performance_review.md](./20261014_performance_review.md) | Performance review of `annotate_vcf.nf`: where the wall-clock goes |
| 2026-10-08 | [20261008_nmd_plugin.md](./20261008_nmd_plugin.md) | NMD escape annotation (VEP NMD plugin) |
| 2026-10-08 | [20261008_nextflow_scratch_workdir.md](./20261008_nextflow_scratch_workdir.md) | Nextflow scratch work directory |
| 2026-10-08 | [20261008_legacy_pipeline_cleanup.md](./20261008_legacy_pipeline_cleanup.md) | Legacy pipeline cleanup |
| 2026-10-08 | [20261008_spliceai_missingness.md](./20261008_spliceai_missingness.md) | SpliceAI two-source missingness |
| 2026-10-08 | [20261008_clinvar_source_priority.md](./20261008_clinvar_source_priority.md) | ClinVar source priority |
| 2026-10-07 | [20261007_population_frequency_missingness.md](./20261007_population_frequency_missingness.md) | Population AF: preserve unknown, custom v4 resolution, no unsupported rarity evidence |
| 2026-10-07 | [20261007_vep_field_usage_audit.md](./20261007_vep_field_usage_audit.md) | VEP field usage audit: redundant population annotations and oversized CSQ |
| 2026-10-06 | [20261006_table_row_order.md](./20261006_table_row_order.md) | Table row order: coordinate order instead of the legacy impact sort |
| 2026-10-05 | [20261005_family_table_candidate_funnel.md](./20261005_family_table_candidate_funnel.md) | Working with the 6 GB family table (2 WES + 1 WGS): measured funnel and plan |
| 2026-10-05 | [20261005_manifest_databases_and_table_provenance.md](./20261005_manifest_databases_and_table_provenance.md) | Manifest: database releases, tool versions, and a provenance file next to each table |
| 2026-10-05 | [20261005_clinvar_custom_annotation.md](./20261005_clinvar_custom_annotation.md) | ClinVar custom annotation (`ClinVarVCF*`) |
| 2026-10-05 | [20261005_module3_handoff_filtering_and_ingest.md](./20261005_module3_handoff_filtering_and_ingest.md) | Module 3 handoff: filtering strategy and ingest of WGS-size tables |
| 2026-10-05 | [20261005_run_output_layout_and_qc_report.md](./20261005_run_output_layout_and_qc_report.md) | Run output sub-folders and run QC report |
| 2026-10-02 | [20261002_genotype_tracking.md](./20261002_genotype_tracking.md) | Genotype tracking in the Nextflow output |
| 2026-10-02 | [20261002_nextflow_slow_and_hung_tasks_s223_panel7.md](./20261002_nextflow_slow_and_hung_tasks_s223_panel7.md) | Slow and hung Nextflow tasks: S223 (2026-09-25..29) and `panel7_v45_retest2` (2026-10-01) |
| 2026-10-01 | [20261001_predictor_gene_transcript_attribution_audit.md](./20261001_predictor_gene_transcript_attribution_audit.md) | Predictor score attribution: wrong-gene / wrong-transcript scores on overlapping loci |
| 2026-09-30 | [20260930_pangolin_db_gencode_v45_rebuild.md](./20260930_pangolin_db_gencode_v45_rebuild.md) | Pangolin annotation db rebuilt from GENCODE 45 (MISC-12 / PLT-139) |
| 2026-09-25 | [20260925_wallclock_kill_and_chunk_sizing.md](./20260925_wallclock_kill_and_chunk_sizing.md) | Wall-clock kill on real WGS run + gene-restricted-tier chunk sizing (S223, MISC-11) |
| 2026-09-25 | [20260925_resume_cache_invalidation_and_fix.md](./20260925_resume_cache_invalidation_and_fix.md) | `-resume` cache invalidation cascade on S223's relaunch, and the fix (`CHUNK_VCF_RESTRICTED`) |
| 2026-09-25 | [20260925_pangolin_tissue_of_origin.md](./20260925_pangolin_tissue_of_origin.md) | Pangolin tissue-of-origin patch (real WGS run, S223, in progress) |
| 2026-09-24 | [20260924_nextflow_migration_item11_parity_verdict.md](./20260924_nextflow_migration_item11_parity_verdict.md) | Nextflow migration — item 11 parity verdict (first real cluster run of `panel7_test.vcf.gz`) |
| 2026-09-22 | [20260922_nextflow_migration_whole_vcf_redesign.md](./20260922_nextflow_migration_whole_vcf_redesign.md) | Nextflow migration — whole-VCF redesign (course correction) |
| 2026-09-22 | [20260922_nextflow_migration_whole_vcf_pipeline.md](./20260922_nextflow_migration_whole_vcf_pipeline.md) | Nextflow migration — whole-VCF pipeline (items 7-10) |
| 2026-09-22 | [20260922_nextflow_migration_provenance_manifest.md](./20260922_nextflow_migration_provenance_manifest.md) | Nextflow migration — run-id fix + provenance manifest (item 12) |
| 2026-09-22 | [20260922_nextflow_migration_multi_gene_test_data.md](./20260922_nextflow_migration_multi_gene_test_data.md) | Nextflow migration — multi-gene test data + chunk-reassembly-order bug (item 11 prep) |
| 2026-09-22 | [20260922_nextflow_migration_first_cluster_run.md](./20260922_nextflow_migration_first_cluster_run.md) | Nextflow migration — first real cluster run (item 11) |
| 2026-09-21 | [20260921_nextflow_migration_phase1_spliceai_spike.md](./20260921_nextflow_migration_phase1_spliceai_spike.md) | Nextflow migration — Phase 1 (SpliceAI spike) + Phase 2 (Pangolin, SPiP) |
| 2026-09-18 | [20260918_dmd_vep_oom_incident_and_resource_provenance_handoff.md](./20260918_dmd_vep_oom_incident_and_resource_provenance_handoff.md) | Walkthrough — DMD VEP OOM Incident, Run-Provenance Gap, and Resource-Sizing Handoff |
| 2026-09-10 | [20260910_predictor_inventory_and_audit.md](./20260910_predictor_inventory_and_audit.md) | Predictor & Annotation Inventory + Audit |
| 2026-09-10 | [20260910_full_technical_methodological_audit.md](./20260910_full_technical_methodological_audit.md) | Full Technical & Methodological Audit — Universal Variant Annotation Pipeline |
| 2026-09-10 | [20260910_acmg_tiering_deprioritization_note.md](./20260910_acmg_tiering_deprioritization_note.md) | ACMG Criteria & Priority Tier — Deprioritization Note |
| 2026-09-04 | [20260904_pipeline_analysis_and_improvements.md](./20260904_pipeline_analysis_and_improvements.md) | Universal Variant Annotation Pipeline: Analysis & Improvement Roadmap |
| 2026-08-31 | [20260831_standalone_web_app.md](./20260831_standalone_web_app.md) | Standalone Clinical Reporting Web Application Walkthrough & Handover |
| 2026-08-31 | [20260831_standalone_repo_migration.md](./20260831_standalone_repo_migration.md) | Standalone Web App Repository Migration & Fix Walkthrough |
| 2026-08-31 | [20260831_pedigree_inheritance_engine.md](./20260831_pedigree_inheritance_engine.md) | Pedigree & Multi-Sample Inheritance Analysis Engine Walkthrough |
| 2026-08-31 | [20260831_multigene_wes_wgs_visualization.md](./20260831_multigene_wes_wgs_visualization.md) | Multi-Gene / WES / WGS Genomic Visualization Walkthrough |
| 2026-08-31 | [20260831_help_methodology_tab.md](./20260831_help_methodology_tab.md) | Pipeline Help & Algorithm Methodology Tab Walkthrough |
| 2026-08-31 | [20260831_compound_het_refactoring.md](./20260831_compound_het_refactoring.md) | Compound Heterozygosis Scientific Review & Refactoring Walkthrough |
| 2026-08-31 | [20260831_compound_het_pairing_visualization.md](./20260831_compound_het_pairing_visualization.md) | Compound Heterozygous Variant Pairing & Visualization Walkthrough |
| 2026-08-31 | [20260831_code_deprecation_review.md](./20260831_code_deprecation_review.md) | Codebase Deprecation Audit & Modernization Walkthrough |
| 2026-08-31 | [20260831_af_scoring_latex_fix.md](./20260831_af_scoring_latex_fix.md) | Population Allele Frequency Scale & Help Tab LaTeX Formatting Walkthrough |
| 2026-08-20 | [20260820_transcript_visualization_implementation.md](./20260820_transcript_visualization_implementation.md) | Interactive Multi-Track Transcript & Exon Lollipop Visualization Implementation |
| 2026-08-20 | [20260820_gnomadv4_fix_and_cohort_reprocessing.md](./20260820_gnomadv4_fix_and_cohort_reprocessing.md) | Walkthrough: gnomAD v4.1 Root Cause Resolution & 7-Gene Cohort Reprocessing |
| 2026-08-19 | [20260819_src_directory_reorganization_and_cleanup.md](./20260819_src_directory_reorganization_and_cleanup.md) | Source Directory Reorganization & Obsolete Script Archival |
| 2026-08-19 | [20260819_pipeline_session_summary.md](./20260819_pipeline_session_summary.md) | Annotation Pipeline Comprehensive Context & Handover Summary |
| 2026-08-19 | [20260819_dual_pipeline_execution_progress_audit.md](./20260819_dual_pipeline_execution_progress_audit.md) | Comprehensive Multi-Pipeline Progress & Execution Audit |
| 2026-08-18 | [20260818_variant_prioritization_and_tiering_guide.md](./20260818_variant_prioritization_and_tiering_guide.md) | Multi-Evidence Variant Prioritization & Tiering Guide |
| 2026-08-18 | [20260818_utr_annotator_integration_and_dashboard_fix.md](./20260818_utr_annotator_integration_and_dashboard_fix.md) | 5' UTR Annotator Resolution & Clinical Dashboard Enhancements |
| 2026-08-18 | [20260818_spliceai_parallel_vcf_chunking.md](./20260818_spliceai_parallel_vcf_chunking.md) | Parallel SpliceAI VCF Chunking & High-Throughput Inference |
| 2026-08-18 | [20260818_gnomadv4_chromosome_mapping_and_pipeline_fix.md](./20260818_gnomadv4_chromosome_mapping_and_pipeline_fix.md) | Pipeline Diagnostic & Fix: gnomAD v4 Chromosome Alias Resolution & Clinical Report Integration |
| 2026-08-17 | [20260817_pipeline_run_progress_audit.md](./20260817_pipeline_run_progress_audit.md) | HPC Cluster Execution & Diagnostic Audit: `run_20260813_1028` |
| 2026-08-17 | [20260817_master_audit_run_20260813_1028.md](./20260817_master_audit_run_20260813_1028.md) | Master Pipeline Execution & Quality Audit: `run_20260813_1028` |
| 2026-08-13 | [20260813_streamlined_direct_vcf_to_parquet.md](./20260813_streamlined_direct_vcf_to_parquet.md) | Direct VCF-to-Parquet Streamlining & Intermediate TSV Elimination |
| 2026-08-13 | [20260813_last_pipeline_execution_audit.md](./20260813_last_pipeline_execution_audit.md) | Pipeline Run Execution Audit: `run_20260812_1750` |
| 2026-08-12 | [20260812_pipeline_pre_run_readiness_audit.md](./20260812_pipeline_pre_run_readiness_audit.md) | Pipeline Pre-Run Readiness & Verification Audit Report |
| 2026-08-12 | [20260812_objective6_branchpoint_predictors.md](./20260812_objective6_branchpoint_predictors.md) | Walkthrough - Objective 6: Branch Point Predictor Pair (Branchpointer + LaBranchoR) |
| 2026-08-12 | [20260812_objective5_spliceai_d10000.md](./20260812_objective5_spliceai_d10000.md) | Walkthrough - Objective 5: Local SpliceAI at `-D 10000` Integration |
| 2026-08-12 | [20260812_apptainer_container_architecture_guide.md](./20260812_apptainer_container_architecture_guide.md) | Apptainer / Singularity Container Architecture Guide |
| 2026-08-07 | [20260807_unit_testing_suite.md](./20260807_unit_testing_suite.md) | Pipeline Unit Testing Suite Implementation & Execution Walkthrough |
| 2026-08-07 | [20260807_splicing_tools_implementation_guide.md](./20260807_splicing_tools_implementation_guide.md) | Step-by-Step Implementation Guide for Splicing Predictors & Regulatory Annotation Tools |
| 2026-08-07 | [20260807_run_audit_predictors_050826.md](./20260807_run_audit_predictors_050826.md) | Pipeline Run Audit & Verification Walkthrough: `predictors_050826` |
| 2026-08-07 | [20260807_objective4_pangolin_integration.md](./20260807_objective4_pangolin_integration.md) | Objective 4 Completion Walkthrough: Pangolin Splicing Predictor Integration |
| 2026-08-07 | [20260807_objective3_signed_intron_offset.md](./20260807_objective3_signed_intron_offset.md) | Objective 3 Completion Walkthrough: Signed `intron_offset` & Splice Side Refactor |
| 2026-08-07 | [20260807_objective2_splicevault_integration.md](./20260807_objective2_splicevault_integration.md) | Objective 2 Completion Walkthrough: SpliceVault Empirical RNA Integration |
| 2026-08-07 | [20260807_objective1_spip_enhancements.md](./20260807_objective1_spip_enhancements.md) | Objective 1 Completion Walkthrough: SPiP v2.1 Enhancements |
| 2026-08-06 | [2026-08-06_sge_varconv_freeze_fix.md](./2026-08-06_sge_varconv_freeze_fix.md) | Walkthrough Log: SGE Variant Converter Freeze Investigation & Fix |
| 2026-08-05 | [2026-08-05_pipeline_initialization.md](./2026-08-05_pipeline_initialization.md) | Pipeline Setup & Initial Documentation Log |
