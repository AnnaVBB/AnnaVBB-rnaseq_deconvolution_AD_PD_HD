# Primeiro bloco de automacao incremental da Fase 02.
# NAO reexecuta MuSiC2, 06c-06g, nem substitui qualquer matriz.
# Rodar a partir da raiz do repositorio.

# Mandatory figure pairs are explicit DAG products. Optional historical plots
# remain in their render manifests and are checked by their validators.
BISQUE_REQUIRED_FIGURES = expand(
    'results/phase02/BisqueRNA/figures' + "/{stem}.{ext}",
    stem=[
        '07_ROSMAP_boxplots',
        '07_ROSMAP_mean_composition',
        '07_ROSMAP_sd_by_celltype',
        '07_ROSMAP_zero_fraction',
        '07_GSE125583_boxplots',
        '07_GSE125583_mean_composition',
        '07_GSE125583_sd_by_celltype',
        '07_GSE125583_zero_fraction',
        '07_GSE64810_boxplots',
        '07_GSE64810_mean_composition',
        '07_GSE64810_sd_by_celltype',
        '07_GSE64810_zero_fraction',
        '07_GSE68719_boxplots',
        '07_GSE68719_mean_composition',
        '07_GSE68719_sd_by_celltype',
        '07_GSE68719_zero_fraction',
        '07_all_zero_fraction',
        '07_all_variability',
    ], ext=["png", "pdf"])

DTANGLE_REQUIRED_FIGURES = expand(
    'results/phase02/dtangle/figures' + "/{stem}.{ext}",
    stem=[
        '08e_ROSMAP_boxplots',
        '08e_ROSMAP_mean_composition',
        '08e_ROSMAP_variability',
        '08e_ROSMAP_zero_fraction',
        '08e_GSE125583_boxplots',
        '08e_GSE125583_mean_composition',
        '08e_GSE125583_variability',
        '08e_GSE125583_zero_fraction',
        '08e_GSE64810_boxplots',
        '08e_GSE64810_mean_composition',
        '08e_GSE64810_variability',
        '08e_GSE64810_zero_fraction',
        '08e_GSE68719_boxplots',
        '08e_GSE68719_mean_composition',
        '08e_GSE68719_variability',
        '08e_GSE68719_zero_fraction',
        '08g_vs_08e_mean_difference',
        '08g_vs_08e_spearman',
        '08g_vs_08e_absolute_difference',
    ], ext=["png", "pdf"])

METHOD_REQUIRED_FIGURES = expand(
    'results/phase02/method_comparison/figures' + "/{stem}.{ext}",
    stem=[
        '09_01_spearman_concordance',
        '09_02_between_method_mae',
        '09_03_zero_fraction',
        '09_04_unadjusted_case_control',
        '09_05_dtangle_08g_minus_08e',
        '09_06_direction_agreement',
        '09_07_heatmap_sd',
    ], ext=["png", "pdf"])

ADJUSTED_REQUIRED_FIGURES = expand(
    'results/phase02/adjusted_models/figures' + "/{stem}.{ext}",
    stem=[
        '10_01_adjusted_sample_sizes',
        '11_01_dtangle_primary',
        '11_02_dtangle_ad_validation',
        '11_03_all_methods_adjusted',
        '11_04_dtangle_clr_sensitivity',
        '11b_01_grouped_dtangle_primary',
        '11b_02_grouped_ad_validation',
        '11b_03_grouped_all_methods',
        '11b_04_grouped_clr_sensitivity',
    ], ext=["png", "pdf"])

INFERENCE_REQUIRED_FIGURES = expand(
    'results/phase02/transdiagnostic_inference/figures' + "/{stem}.{ext}",
    stem=[
        '14_01_primary_dtangle_cell_GLS',
        '14_02_primary_dtangle_group_GLS',
        '14_03_ROSMAP_dtangle_cell_GLS',
        '14_04_ROSMAP_dtangle_group_GLS',
        '14_05_primary_all_methods_GLS',
        '14_06_directional_conjunction_BH_BY',
        '14_07_shared_control_correlation',
        '14_08_ad_scenario_shift',
        '13b_01_adjusted_cohorts_cells',
        '13b_02_adjusted_cohorts_groups',
    ], ext=["png", "pdf"])

PD_FILES = [
    'bulk_counts_reference_intersection.rds',
    'bulk_counts_top100.rds', 'bulk_counts_top300.rds', 'bulk_counts_top500.rds',
    'bulk_cpm_reference_intersection.rds',
    'bulk_cpm_top100.rds', 'bulk_cpm_top300.rds', 'bulk_cpm_top500.rds',
    'bulk_log2cpm_reference_intersection.rds',
    'bulk_log2cpm_top100.rds', 'bulk_log2cpm_top300.rds', 'bulk_log2cpm_top500.rds',
]

PD_LEGACY = ['data/processed/deconvolution/GSE68719/' + p for p in PD_FILES]
PD_REVIEW = ['data/processed/deconvolution_phase02_review/GSE68719/' + p for p in PD_FILES]
META = [
    'data/processed/' + root + '/' + ds + '/metadata_deconvolution.tsv'
    for root in ('deconvolution', 'deconvolution_phase02_review')
    for ds in ('GSE64810', 'GSE68719')
]


BULK_DATASETS = ['GSE125583', 'ROSMAP', 'GSE64810', 'GSE68719']
BULK_REVIEW_ROOT = 'data/processed/deconvolution_phase02_id_review'
BULK_REVIEW_FILES = expand(BULK_REVIEW_ROOT + '/{ds}/{fn}', ds=BULK_DATASETS,
    fn=PD_FILES + ['metadata_deconvolution.tsv', 'library_sizes.tsv', 'reference_intersection_geneids.tsv'] +
    ['reference_signature_' + panel + '_matched.tsv' for panel in ('top100','top300','top500')] +
    ['missing_markers_' + panel + '.tsv' for panel in ('top100','top300','top500')])
BULK_LEGACY_MATRICES = expand('data/processed/deconvolution/{ds}/{fn}', ds=BULK_DATASETS, fn=PD_FILES)
BULK_REVIEW_MATRICES = expand(BULK_REVIEW_ROOT + '/{ds}/{fn}', ds=BULK_DATASETS, fn=PD_FILES)

rule phase02_music:
    input:
        'results/phase02/input_comparison/06_pd_matrix_diagnosis.tsv',
        'results/phase02/input_comparison/06_hd_pd_metadata_diagnosis.tsv',
        'results/phase02/input_comparison/06_hd_pd_id_differences.tsv',
        'results/phase02/input_comparison/06_shared_control_overlap.tsv',
        'results/phase02/MuSiC/figures/06_figure_audit.tsv'

rule diagnose_hd_pd:
    input:
        script='scripts/maintenance/06_diagnose_hd_pd_ids.R',
        legacy=PD_LEGACY,
        review=PD_REVIEW,
        metadata=META
    output:
        matrices='results/phase02/input_comparison/06_pd_matrix_diagnosis.tsv',
        metadata='results/phase02/input_comparison/06_hd_pd_metadata_diagnosis.tsv',
        ids='results/phase02/input_comparison/06_hd_pd_id_differences.tsv',
        shared='results/phase02/input_comparison/06_shared_control_overlap.tsv'
    log:
        'logs/phase02/06_hd_pd_diagnostics.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.script} > {log} 2>&1'

rule generate_music_06b_figures:
    input:
        'scripts/phase02_deconvolution/06b_visualizations_MuSiC2.R',
        'scripts/visualization/00_plot_style.R',
        'results/deconvolution/MuSiC2/06_proportions_long_all.tsv',
        'results/deconvolution/MuSiC2/06_run_summary.tsv'
    output:
        'results/phase02/MuSiC/figures/06b/06b_01_nao_convergencia.pdf',
        'results/phase02/MuSiC/figures/06b/06b_02_mapa_zeros.pdf',
        'results/phase02/MuSiC/figures/06b/06b_03_composicao_media.pdf',
        'results/phase02/MuSiC/figures/06b/06b_convergence_summary.tsv'
    log:
        'logs/phase02/06b_visualizations.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input[0]} > {log} 2>&1'

rule regenerate_music_audit_figures:
    input:
        'scripts/visualization/06_regenerate_MuSiC_figures.R',
        'scripts/visualization/00_plot_style.R'
    output:
        'results/phase02/MuSiC/figures/06_visual_manifest.tsv'
    log:
        'logs/phase02/06_audit_visualizations.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input[0]} > {log} 2>&1'

rule validate_music_figures:
    input:
        'scripts/maintenance/06_validate_music_figures.py',
        'results/phase02/MuSiC/figures/06b/06b_01_nao_convergencia.pdf',
        'results/phase02/MuSiC/figures/06b/06b_02_mapa_zeros.pdf',
        'results/phase02/MuSiC/figures/06b/06b_03_composicao_media.pdf',
        'results/phase02/MuSiC/figures/06_visual_manifest.tsv'
    output:
        'results/phase02/MuSiC/figures/06_figure_audit.tsv'
    log:
        'logs/phase02/06_figure_audit.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input[0]} > {log} 2>&1'


# BisqueRNA block: preserve the historic numeric estimates. Figure rendering
# uses saved TSVs, not ReferenceBasedDecomposition().
rule phase02_bisque:
    input:
        'results/phase02/BisqueRNA/figures/07_figure_audit.tsv'

rule render_bisque_figures:
    input:
        renderer='scripts/visualization/07_regenerate_bisque_figures.R',
        theme='scripts/visualization/00_plot_style.R',
        proportions='results/deconvolution/BisqueRNA/07_proportions_long_all.tsv',
        variability='results/deconvolution/BisqueRNA/07_celltype_variability_all.tsv'
    output:
        manifest='results/phase02/BisqueRNA/figures/07_figure_manifest.tsv',
        pairs=BISQUE_REQUIRED_FIGURES
    log:
        'logs/phase02/07_bisque_visualizations.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.renderer} > {log} 2>&1'

rule validate_bisque_figures:
    input:
        manifest='results/phase02/BisqueRNA/figures/07_figure_manifest.tsv',
        checker='scripts/maintenance/07_validate_bisque_figures.py',
        pairs=BISQUE_REQUIRED_FIGURES
    output:
        'results/phase02/BisqueRNA/figures/07_figure_audit.tsv'
    log:
        'logs/phase02/07_bisque_audit.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.checker} > {log} 2>&1'

# The next target runs the corrected script 05 in NEW STAGING directories.
# It does not overwrite the historical data/processed/deconvolution/ matrices.
rule phase02_bulk_identity:
    input:
        'results/phase02/bulk_preparation_id_review/05_status.tsv',
        'results/phase02/bulk_preparation_id_review/05_sample_identity_map.tsv',
        'results/phase02/bulk_preparation_id_review/05_shared_HD_PD_controls.tsv',
        'results/phase02/bulk_preparation_id_review/05_identity_verification.txt',
        'results/phase02/bulk_preparation_id_review/05_matrix_parity.tsv'

rule prepare_bulk_identity_review:
    input:
        script='scripts/phase02_deconvolution/05_prepare_bulk_deconvolution.R',
        ref='data/reference/mathys2019/phase02_prepared/reference/mathys2019_pathology_free_geneid_counts_sparse.rds',
        markers=expand('data/reference/mathys2019/phase02_prepared/markers/mathys2019_{panel}_markers.tsv', panel=['top100','top300','top500']),
        signatures=expand('data/reference/mathys2019/phase02_prepared/markers/mathys2019_signature_{panel}_mean_cpm.tsv', panel=['top100','top300','top500']),
        wrapper='scripts/maintenance/05_safe_bulk_review.py',
        marker_status='results/phase02/mathys2019/marker_derivation/04_marker_derivation_status.tsv',
        ad_metadata='results/phase01/GSE125583/metadata/metadata_GSE125583.tsv',
        ad_counts='data/raw/GSE125583/GSE125583_raw_counts_GRCh38.p13_NCBI.tsv.gz',
        rosmap_metadata='results/phase01/ROSMAP/metadata/metadata_ROSMAP.tsv',
        rosmap_counts='results/phase01/ROSMAP/harmonization/counts_ROSMAP_GeneID_main.tsv.gz',
        hd_metadata='results/phase01/core/metadata/metadata_HD.tsv',
        hd_counts='data/raw/GSE64810/GSE64810_raw_counts_GRCh38.p13_NCBI.tsv.gz',
        pd_metadata='results/phase01/core/metadata/metadata_PD.tsv',
        pd_counts='data/raw/GSE68719/GSE68719_raw_counts_GRCh38.p13_NCBI.tsv.gz'
    output:
        'results/phase02/bulk_preparation_id_review/05_status.tsv',
        'results/phase02/bulk_preparation_id_review/05_sample_identity_map.tsv',
        'results/phase02/bulk_preparation_id_review/05_shared_HD_PD_controls.tsv',
        BULK_REVIEW_FILES
    log:
        'logs/phase02/05_bulk_identity_review.log'
    shell:
        'mkdir -p logs/phase02 && '
        'python3 {input.wrapper:q} > {log:q} 2>&1'

rule validate_bulk_identity_review:
    input:
        status='results/phase02/bulk_preparation_id_review/05_status.tsv',
        ids='results/phase02/bulk_preparation_id_review/05_sample_identity_map.tsv',
        shared='results/phase02/bulk_preparation_id_review/05_shared_HD_PD_controls.tsv',
        checker='scripts/maintenance/07_validate_bulk_identity.py'
    output:
        'results/phase02/bulk_preparation_id_review/05_identity_verification.txt'
    shell:
        'python3 {input.checker} > {output}'


# Numerical audit: all 48 matrices, using explicit file dependencies.
rule verify_bulk_canonical_parity:
    input:
        scripts='scripts/maintenance/05_verify_canonical_matrix_parity.R',
        ids='results/phase02/bulk_preparation_id_review/05_sample_identity_map.tsv',
        legacy=BULK_LEGACY_MATRICES,
        review=BULK_REVIEW_MATRICES
    output:
        'results/phase02/bulk_preparation_id_review/05_matrix_parity.tsv'
    log:
        'logs/phase02/05_matrix_parity.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.scripts} > {log} 2>&1'


# -----------------------------------------------------------------------------
# DTANGLE / BLOCO 08: visualizacoes a partir das ESTIMATIVAS HISTORICAS.
# Metodo principal: 08e pooled_counts (100 marcadores automaticos).
# Sensibilidade: 08g donor_pseudobulk_mean_cpm.
# Este alvo NAO executa novamente o dtangle nem promove objetos de staging.
# -----------------------------------------------------------------------------
rule phase02_dtangle:
    input:
        'results/phase02/dtangle/figures/08_figure_audit.tsv'

rule render_dtangle_figures:
    input:
        renderer='scripts/visualization/08_regenerate_dtangle_figures.R',
        style='scripts/visualization/00_plot_style.R',
        primary='results/deconvolution/dtangle/08e_replicacao_orientador/08e_proportions_long_all.tsv',
        sensitivity='results/deconvolution/dtangle/08g_media_por_doador/08g_proportions_long_all.tsv'
    output:
        manifest='results/phase02/dtangle/figures/08_figure_manifest.tsv',
        pairs=DTANGLE_REQUIRED_FIGURES
    log:
        'logs/phase02/08_dtangle_figures.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.renderer} > {log} 2>&1'

rule validate_dtangle_figures:
    input:
        manifest='results/phase02/dtangle/figures/08_figure_manifest.tsv',
        checker='scripts/maintenance/08_validate_dtangle_figures.py',
        pairs=DTANGLE_REQUIRED_FIGURES
    output:
        'results/phase02/dtangle/figures/08_figure_audit.tsv'
    log:
        'logs/phase02/08_dtangle_audit.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.checker} > {log} 2>&1'

rule phase02_reviewed_figures:
    input:
        'results/phase02/MuSiC/figures/06_figure_audit.tsv',
        'results/phase02/BisqueRNA/figures/07_figure_audit.tsv',
        'results/phase02/dtangle/figures/08_figure_audit.tsv'

# BEGIN PHASE02 METHOD COMPARISON 09 - APPEND ONLY ONCE
# Numeric results from 09 are HISTORICAL inputs; this block does not recompute
# the method comparison or modify proportions used by 11-14.
rule phase02_method_comparison:
    input:
        'results/phase02/method_comparison/figures/09_figure_audit.tsv'

rule render_phase02_method_comparison:
    input:
        script='scripts/visualization/09_regenerate_method_comparison_figures.R',
        style='scripts/visualization/00_plot_style.R',
        proportions='results/deconvolution/Integrated_Comparison/09/09_proportions_long_harmonized.tsv',
        concordance='results/deconvolution/Integrated_Comparison/09/09_concordancia_metodos.tsv',
        quality='results/deconvolution/Integrated_Comparison/09/09_celltype_variability_quality.tsv',
        exploratory='results/deconvolution/Integrated_Comparison/09/09_case_control_exploratory.tsv',
        directional='results/deconvolution/Integrated_Comparison/09/09_directional_robustness_descriptive.tsv',
        dtangle_main='results/deconvolution/dtangle/08e_replicacao_orientador/08e_proportions_long_all.tsv',
        dtangle_sensitivity='results/deconvolution/dtangle/08g_media_por_doador/08g_proportions_long_all.tsv'
    output:
        manifest='results/phase02/method_comparison/figures/09_figure_manifest.tsv',
        provenance='results/phase02/method_comparison/09_dtangle_primary_provenance.tsv',
        sensitivity='results/phase02/method_comparison/09_dtangle_08e_vs_08g_summary.tsv',
        pairs=METHOD_REQUIRED_FIGURES
    log:
        'logs/phase02/09_method_comparison_figures.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.script} > {log} 2>&1'

rule validate_phase02_method_comparison:
    input:
        manifest='results/phase02/method_comparison/figures/09_figure_manifest.tsv',
        checker='scripts/maintenance/09_validate_method_comparison_figures.py',
        pairs=METHOD_REQUIRED_FIGURES
    output:
        'results/phase02/method_comparison/figures/09_figure_audit.tsv'
    log:
        'logs/phase02/09_method_comparison_audit.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.checker} > {log} 2>&1'
# END PHASE02 METHOD COMPARISON 09

# BEGIN PHASE02 ADJUSTED MODELS 10_11 - APPEND ONCE
# Do not refit historical 11/11b models. Audit frozen numeric TSVs and rerender.
rule phase02_adjusted_models:
    input:
        'results/phase02/adjusted_models/figures/10_11_figure_audit.tsv'

rule audit_phase02_adjusted_inputs:
    input:
        script='scripts/maintenance/10_11_preflight_adjusted.py',
        adjusted='results/deconvolution/Integrated_Comparison/11_adjusted/11_adjusted_pp_HC3.tsv',
        clr='results/deconvolution/Integrated_Comparison/11_adjusted/11_clr_sensitivity.tsv',
        grouped='results/deconvolution/Integrated_Comparison/11b_grouped/11b_grouped_adjusted_pp_HC3.tsv',
        grouped_clr='results/deconvolution/Integrated_Comparison/11b_grouped/11b_grouped_clr_sensitivity.tsv',
        plan='data/processed/deconvolution/10_approved_model_plan.tsv',
        meta=expand('results/deconvolution/Integrated_Comparison/10_metadata/10_metadata_{ds}_audited.tsv',ds=['GSE125583','ROSMAP','GSE64810','GSE68719']),
        provenance='results/phase02/method_comparison/09_dtangle_primary_provenance.tsv'
    output:
        'results/phase02/adjusted_models/10_11_preflight.tsv'
    log:
        'logs/phase02/10_11_preflight.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.script} > {log} 2>&1'

rule render_phase02_adjusted_figures:
    input:
        script='scripts/visualization/10_11_regenerate_adjusted_figures.R',
        style='scripts/visualization/00_plot_style.R',
        audit='results/phase02/adjusted_models/10_11_preflight.tsv'
    output:
        manifest='results/phase02/adjusted_models/figures/10_11_figure_manifest.tsv',
        pairs=ADJUSTED_REQUIRED_FIGURES
    log:
        'logs/phase02/10_11_figures.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.script} > {log} 2>&1'

rule validate_phase02_adjusted_figures:
    input:
        script='scripts/maintenance/10_11_validate_adjusted_figures.py',
        manifest='results/phase02/adjusted_models/figures/10_11_figure_manifest.tsv',
        pairs=ADJUSTED_REQUIRED_FIGURES
    output:
        'results/phase02/adjusted_models/figures/10_11_figure_audit.tsv'
    log:
        'logs/phase02/10_11_figure_audit.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.script} > {log} 2>&1'
# END PHASE02 ADJUSTED MODELS 10_11

# BEGIN PHASE02 INFERENCE 13_14 - APPEND ONCE
# Read-only revalidation of the frozen 14 results, no re-fitting.
rule phase02_transdiagnostic_inference:
    input:
        'results/phase02/transdiagnostic_inference/figures/13_14_figure_audit.tsv'

rule audit_phase02_inference:
    input:
        script='scripts/maintenance/13_14_preflight_inference.py',
        joint='results/deconvolution/Integrated_Comparison/14_joint/14_joint_inference_with_classification.tsv',
        dtangle='results/deconvolution/Integrated_Comparison/14_joint/14_dtangle_primary_and_ROSMAP.tsv',
        cov='results/deconvolution/Integrated_Comparison/14_joint/14_HD_PD_shared_control_covariance.tsv',
        checks='results/deconvolution/Integrated_Comparison/14_joint/14_model_reproduction_checks.tsv',
        adjusted='results/deconvolution/Integrated_Comparison/11_adjusted/11_adjusted_pp_HC3.tsv',
        grouped='results/deconvolution/Integrated_Comparison/11b_grouped/11b_grouped_adjusted_pp_HC3.tsv'
    output:
        'results/phase02/transdiagnostic_inference/13_14_preflight.tsv'
    log:
        'logs/phase02/13_14_preflight.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.script} > {log} 2>&1'

rule render_phase02_inference_figures:
    input:
        script='scripts/visualization/13_14_regenerate_inference_figures.R',
        style='scripts/visualization/00_plot_style.R',
        preflight='results/phase02/transdiagnostic_inference/13_14_preflight.tsv'
    output:
        manifest='results/phase02/transdiagnostic_inference/figures/13_14_figure_manifest.tsv',
        pairs=INFERENCE_REQUIRED_FIGURES
    log:
        'logs/phase02/13_14_figures.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.script} > {log} 2>&1'

rule validate_phase02_inference_figures:
    input:
        script='scripts/maintenance/13_14_validate_figures.py',
        manifest='results/phase02/transdiagnostic_inference/figures/13_14_figure_manifest.tsv',
        pairs=INFERENCE_REQUIRED_FIGURES
    output:
        'results/phase02/transdiagnostic_inference/figures/13_14_figure_audit.tsv'
    log:
        'logs/phase02/13_14_figure_audit.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.script} > {log} 2>&1'
# END PHASE02 INFERENCE 13_14

# BEGIN PHASE02 BMIND EXPLORATORY 12 - APPEND ONCE
# This target NEVER starts a bMIND/MCMC model. Read-only historical figures.
rule phase02_bmind_exploratory:
    input:
        'results/phase02/bMIND_pilot/figures/12_figure_audit.tsv'

rule inventory_bmind_historical:
    input:
        script='scripts/maintenance/12_bmind_preflight.py'
    output:
        'results/phase02/bMIND_pilot/12_historical_inventory.tsv'
    log:
        'logs/phase02/12_bmind_inventory.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.script} > {log} 2>&1'

rule render_bmind_exploratory_figures:
    input:
        script='scripts/visualization/12_regenerate_bmind_pilot_figures.R',
        inventory='results/phase02/bMIND_pilot/12_historical_inventory.tsv'
    output:
        'results/phase02/bMIND_pilot/figures/12_figure_manifest.tsv'
    log:
        'logs/phase02/12_bmind_figures.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.script} > {log} 2>&1'

rule validate_bmind_exploratory_figures:
    input:
        script='scripts/maintenance/12_validate_bmind_figures.py',
        manifest='results/phase02/bMIND_pilot/figures/12_figure_manifest.tsv'
    output:
        'results/phase02/bMIND_pilot/figures/12_figure_audit.tsv'
    log:
        'logs/phase02/12_bmind_figure_audit.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.script} > {log} 2>&1'
# END PHASE02 BMIND EXPLORATORY 12

# BEGIN PHASE02 BMIND DIAGNOSTICS REVIEW V2 - APPEND ONCE
# Optional; read-only audit + refreshed figures; NO MCMC.
rule phase02_bmind_review:
    input:
        'results/phase02/bMIND_pilot/diagnostics/12_mcmc_by_stage_component.tsv',
        'results/phase02/bMIND_pilot/figures/12_figure_audit.tsv'

rule audit_bmind_historical_diagnostics:
    input:
        script='scripts/maintenance/12_audit_bmind_diagnostics.R',
        inventory='results/phase02/bMIND_pilot/12_historical_inventory.tsv'
    output:
        'results/phase02/bMIND_pilot/diagnostics/12_mcmc_by_stage_component.tsv'
    log:
        'logs/phase02/12_bmind_diagnostics_audit.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.script} > {log} 2>&1'
# END PHASE02 BMIND DIAGNOSTICS REVIEW V2

