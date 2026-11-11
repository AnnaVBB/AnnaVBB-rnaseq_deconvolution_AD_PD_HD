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
        sensitivity='results/phase02/method_comparison/09_dtangle_08e_vs_08g_summary.tsv'
    log:
        'logs/phase02/09_method_comparison_figures.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.script} > {log} 2>&1'

rule validate_phase02_method_comparison:
    input:
        manifest='results/phase02/method_comparison/figures/09_figure_manifest.tsv',
        checker='scripts/maintenance/09_validate_method_comparison_figures.py'
    output:
        'results/phase02/method_comparison/figures/09_figure_audit.tsv'
    log:
        'logs/phase02/09_method_comparison_audit.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.checker} > {log} 2>&1'
# END PHASE02 METHOD COMPARISON 09
