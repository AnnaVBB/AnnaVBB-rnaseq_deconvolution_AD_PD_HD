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
        'results/phase02/transdiagnostic_inference/figures/13_14_figure_manifest.tsv'
    log:
        'logs/phase02/13_14_figures.log'
    shell:
        'mkdir -p logs/phase02 && Rscript {input.script} > {log} 2>&1'

rule validate_phase02_inference_figures:
    input:
        script='scripts/maintenance/13_14_validate_figures.py',
        manifest='results/phase02/transdiagnostic_inference/figures/13_14_figure_manifest.tsv'
    output:
        'results/phase02/transdiagnostic_inference/figures/13_14_figure_audit.tsv'
    log:
        'logs/phase02/13_14_figure_audit.log'
    shell:
        'mkdir -p logs/phase02 && python3 {input.script} > {log} 2>&1'
# END PHASE02 INFERENCE 13_14
