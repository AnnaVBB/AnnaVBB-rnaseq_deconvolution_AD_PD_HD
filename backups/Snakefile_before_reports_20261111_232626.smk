# Unified workflow for the TCC (2026-11). Run from the repository root.
# This replaces the OBSOLETE root workflow/Snakefile; all original stage files
# remain available and runnable individually.
#
# Main analysis: phases 01, 01b, 01c + Mathys preparation + frozen-result audits.
# Not full-from-FASTQ: all methods/adjusted-model historical TSVs are inputs.
# Optional: phase02_bmind (read-only, never MCMC).
#
# The independent modules isolate Python globals such as BASE, SC and STYLE.
# This avoids accidental shared-namespace corruption via include:.

from snakemake.utils import min_version
min_version('6.0')

# Main target must be first, before imported rule definitions.
rule all:
    input:
        'results/workflow/final_pipeline_audit.tsv',
        'results/workflow/final_pipeline_summary.md'

# Each module keeps its original output paths. No output prefix is applied:
# file-level dependencies connect stages by their existing artifacts.
module phase01_mod:
    snakefile: 'Snakefile_phase01.smk'
use rule * from phase01_mod as p01_*

module phase01b_mod:
    snakefile: 'Snakefile_phase01b.smk'
use rule * from phase01b_mod as p01b_*

module phase01c_mod:
    snakefile: 'Snakefile_phase01c.smk'
use rule * from phase01c_mod as p01c_*

module phase02_reference_mod:
    snakefile: 'Snakefile_phase02_reference.smk'
use rule * from phase02_reference_mod as p02ref_*

module phase02_mod:
    snakefile: 'Snakefile_phase02.smk'
use rule * from phase02_mod as p02_*

# -----------------------------------------------------------------------------
# Stable user targets (use these names, rather than names imported as pXX_*).
# -----------------------------------------------------------------------------
rule phase01:
    input:
        'results/phase01/core/visualization/phase01_png_audit.tsv',
        'results/phase01/core/integration/gene_integration.tsv'

rule phase01b:
    input:
        'results/phase01/GSE125583/visualization/phase01b_figures_audit.tsv',
        'results/phase01/GSE125583/deseq2/GSE125583_deseq2_adjusted_results.tsv'

rule phase01c:
    input:
        'results/phase01/ROSMAP/visualization/phase01c_figures_audit.tsv'

rule phase02_reference:
    input:
        'results/phase02/mathys2019/marker_derivation/04_marker_derivation_status.tsv',
        'data/reference/mathys2019/phase02_prepared/markers/mathys2019_top300_markers.tsv'

rule phase02_main:
    input:
        'results/phase02/bulk_preparation_id_review/05_matrix_parity.tsv',
        'results/phase02/bulk_preparation_id_review/05_identity_verification.txt',
        'results/phase02/MuSiC/figures/06_figure_audit.tsv',
        'results/phase02/BisqueRNA/figures/07_figure_audit.tsv',
        'results/phase02/dtangle/figures/08_figure_audit.tsv',
        'results/phase02/method_comparison/figures/09_figure_audit.tsv',
        'results/phase02/adjusted_models/figures/10_11_figure_audit.tsv',
        'results/phase02/transdiagnostic_inference/figures/13_14_figure_audit.tsv'

# Exploratory bMIND is not a dependency of `all` and never runs MCMC.
rule phase02_bmind:
    input:
        'results/phase02/bMIND_pilot/diagnostics/12_mcmc_by_stage_component.tsv',
        'results/phase02/bMIND_pilot/figures/12_figure_audit.tsv'

rule audit_global_pipeline:
    input:
        p01='results/phase01/core/visualization/phase01_png_audit.tsv',
        p01b='results/phase01/GSE125583/visualization/phase01b_figures_audit.tsv',
        p01c='results/phase01/ROSMAP/visualization/phase01c_figures_audit.tsv',
        mathys='results/phase02/mathys2019/marker_derivation/04_marker_derivation_status.tsv',
        identity='results/phase02/bulk_preparation_id_review/05_identity_verification.txt',
        parity='results/phase02/bulk_preparation_id_review/05_matrix_parity.tsv',
        music='results/phase02/MuSiC/figures/06_figure_audit.tsv',
        bisque='results/phase02/BisqueRNA/figures/07_figure_audit.tsv',
        dtangle='results/phase02/dtangle/figures/08_figure_audit.tsv',
        methods='results/phase02/method_comparison/figures/09_figure_audit.tsv',
        provenance='results/phase02/method_comparison/09_dtangle_primary_provenance.tsv',
        models='results/phase02/adjusted_models/figures/10_11_figure_audit.tsv',
        inference='results/phase02/transdiagnostic_inference/figures/13_14_figure_audit.tsv',
        verify='scripts/maintenance/20_audit_global_workflow.py'
    output:
        audit='results/workflow/final_pipeline_audit.tsv',
        summary='results/workflow/final_pipeline_summary.md'
    log:
        'logs/workflow/final_pipeline_audit.log'
    shell:
        'mkdir -p logs/workflow && '
        'python3 {input.verify:q} --output-audit {output.audit:q} '
        '--output-summary {output.summary:q} > {log:q} 2>&1'
