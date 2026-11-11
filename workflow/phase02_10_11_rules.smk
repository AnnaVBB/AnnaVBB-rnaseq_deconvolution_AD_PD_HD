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
        'results/phase02/adjusted_models/figures/10_11_figure_manifest.tsv'
    log:
        'logs/phase02/10_11_figures.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.script} > {log} 2>&1'

rule validate_phase02_adjusted_figures:
    input:
        script='scripts/maintenance/10_11_validate_adjusted_figures.py',
        manifest='results/phase02/adjusted_models/figures/10_11_figure_manifest.tsv'
    output:
        'results/phase02/adjusted_models/figures/10_11_figure_audit.tsv'
    log:
        'logs/phase02/10_11_figure_audit.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.script} > {log} 2>&1'
# END PHASE02 ADJUSTED MODELS 10_11
