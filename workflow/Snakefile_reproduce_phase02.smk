# Isolated numerical reproduction; required by the central scientific audit.
# Run from repository root; never promote candidate output automatically.
from pathlib import Path
import shutil

REPRO = 'results/reproduction_phase02'
REPRO_DATA = REPRO + '/data/processed/deconvolution'
REPRO_RESULTS = REPRO + '/results/deconvolution'
REPRO_IC = REPRO_RESULTS + '/Integrated_Comparison'
REPRO_SC = 'scripts/phase02_deconvolution/'
REPRO_WRAPPER = 'scripts/maintenance/23_reproduce_stage.py'
REPRO_DS = ['GSE125583','ROSMAP','GSE64810','GSE68719']
REPRO_REVIEW = 'data/processed/deconvolution_phase02_id_review'
REPRO_LEGACY = 'data/processed/deconvolution'
REPRO_REF = 'data/reference/mathys2019/phase02_prepared'
REPRO_REF_INPUTS = [REPRO_REF + '/reference/mathys2019_pathology_free_geneid_counts_sparse.rds',
                    REPRO_REF + '/reference/mathys2019_pathology_free_cell_metadata_aligned.tsv']
REPRO_MARKERS = expand(REPRO_REF + '/markers/mathys2019_{panel}_markers.tsv',panel=['top100','top300','top500'])
REPRO_BULK_FILES = expand(REPRO_REVIEW + '/{ds}/{fn}',ds=REPRO_DS,
    fn=['metadata_deconvolution.tsv','library_sizes.tsv','bulk_counts_reference_intersection.rds','bulk_counts_top300.rds'])
REPRO_EXT = [REPRO_LEGACY + '/metadata_extension/' + ds + '_covariates.tsv' for ds in REPRO_DS
             if Path(REPRO_LEGACY + '/metadata_extension/' + ds + '_covariates.tsv').is_file()]
REPRO_MUSIC = REPRO_RESULTS + '/MuSiC2'
REPRO_BISQUE = REPRO_RESULTS + '/BisqueRNA'
REPRO_DT_E = REPRO_RESULTS + '/dtangle/08e_replicacao_orientador'
REPRO_DT_G = REPRO_RESULTS + '/dtangle/08g_media_por_doador'
REPRO_09 = REPRO_IC + '/09'
REPRO_10 = REPRO_IC + '/10_metadata'
REPRO_11 = REPRO_IC + '/11_adjusted'
REPRO_11B = REPRO_IC + '/11b_grouped'
REPRO_13 = REPRO_IC + '/13_transdiagnostico_descritivo'
REPRO_13B = REPRO_IC + '/13b_integracao_AD_main_ROSMAP_validacao'
REPRO_14 = REPRO_IC + '/14_joint'

rule reproduce_science:
    input:
        REPRO_MUSIC,
        REPRO_BISQUE, REPRO_DT_E, REPRO_DT_G, REPRO_09, REPRO_10,
        REPRO_11, REPRO_11B, REPRO_13, REPRO_13B, REPRO_14,
        REPRO + "/transcriptomic_integration", REPRO + "/comparison_with_historical.tsv"

rule reproduce_inputs:
    input:
        bulk=REPRO_BULK_FILES,
        plan=REPRO_LEGACY + '/10_approved_model_plan.tsv',
        extensions=REPRO_EXT,
        identity='results/phase02/bulk_preparation_id_review/05_identity_verification.txt',
        parity='results/phase02/bulk_preparation_id_review/05_matrix_parity.tsv',
        status='results/phase02/bulk_preparation_id_review/05_status.tsv',
        style='scripts/visualization/00_plot_style.R'
    output:
        bulk=directory(REPRO_DATA),
        status=REPRO + '/05_status.tsv',
        style=REPRO + '/scripts/visualization/00_plot_style.R'
    run:
        for f in list(input.bulk) + list(input.extensions) + [input.plan]:
            src=Path(f)
            base=Path(REPRO_REVIEW) if str(src).startswith(REPRO_REVIEW + '/') else Path(REPRO_LEGACY)
            dst=Path(output.bulk)/src.relative_to(base)
            dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src,dst)
        for src,dst in [(input.status,output.status),(input.style,output.style)]:
            Path(dst).parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src,dst)

# Public GEO order + audited identity map -> local, ignored manifest.
# No reference to frozen MuSiC2 estimates or historical RDS is needed here.
rule prepare_music2_sample_order:
    input:
        script='scripts/maintenance/25_rebuild_music2_pd_order.py',
        public='workflow/manifests/music2_GSE68719_GEO_sample_order.tsv',
        identity='results/phase02/bulk_preparation_id_review/05_sample_identity_map.tsv',
        metadata=REPRO_REVIEW + '/GSE68719/metadata_deconvolution.tsv',
        verified='results/phase02/bulk_preparation_id_review/05_identity_verification.txt'
    output:
        'workflow/manifests/music2_GSE68719_sample_order.tsv'
    log:
        'logs/reproduction_phase02/25_music2_sample_order.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input.script:q} '
        '--public {input.public:q} --identity {input.identity:q} '
        '--metadata {input.metadata:q} --output {output:q} > {log:q} 2>&1'

rule reproduce_06:
    input:
        REPRO_WRAPPER, REPRO_SC + '06_run_MuSiC2.R', REPRO_DATA, REPRO + '/05_status.tsv', REPRO_REF_INPUTS, REPRO_MARKERS,
        'workflow/manifests/music2_GSE68719_sample_order.tsv'
    output:
        directory(REPRO_MUSIC)
    threads: 4
    log:
        'logs/reproduction_phase02/06.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input[0]:q} 06 > {log:q} 2>&1'

rule reproduce_07:
    input:
        REPRO_WRAPPER, REPRO_SC + '07_run_BisqueRNA.R', REPRO_DATA, REPRO + '/05_status.tsv', REPRO_REF_INPUTS, REPRO_MARKERS, REPRO_MUSIC
    output:
        directory(REPRO_BISQUE)
    threads: 4
    log:
        'logs/reproduction_phase02/07.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input[0]:q} 07 > {log:q} 2>&1'

rule reproduce_08e:
    input:
        REPRO_WRAPPER, REPRO_SC + '08e_reproduce_advisor_dtangle.R', REPRO_DATA, REPRO + '/05_status.tsv', REPRO_REF_INPUTS
    output:
        directory(REPRO_DT_E)
    threads: 4
    log:
        'logs/reproduction_phase02/08e.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input[0]:q} 08e > {log:q} 2>&1'

rule reproduce_08g:
    input:
        REPRO_WRAPPER, REPRO_SC + '08g_validate_donor_mean_pseudobulk_dtangle.R', REPRO_DATA, REPRO + '/05_status.tsv', REPRO_REF_INPUTS, REPRO_DT_E
    output:
        directory(REPRO_DT_G)
    threads: 4
    log:
        'logs/reproduction_phase02/08g.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input[0]:q} 08g > {log:q} 2>&1'

rule reproduce_09:
    input:
        REPRO_WRAPPER, REPRO_SC + '09_compare_deconvolution_methods.R', REPRO_DATA, REPRO + '/05_status.tsv', REPRO_MUSIC, REPRO_BISQUE, REPRO_DT_E, REPRO + "/scripts/visualization/00_plot_style.R"
    output:
        directory(REPRO_09)
    threads: 4
    log:
        'logs/reproduction_phase02/09.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input[0]:q} 09 > {log:q} 2>&1'

rule reproduce_10:
    input:
        REPRO_WRAPPER, REPRO_SC + '10_audit_deconvolution_metadata.R', REPRO_DATA, REPRO + '/05_status.tsv'
    output:
        directory(REPRO_10)
    threads: 4
    log:
        'logs/reproduction_phase02/10.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input[0]:q} 10 > {log:q} 2>&1'

rule reproduce_11:
    input:
        REPRO_WRAPPER, REPRO_SC + '11_fit_adjusted_deconvolution_models.R', REPRO_DATA, REPRO + '/05_status.tsv', REPRO_09, REPRO_10
    output:
        directory(REPRO_11)
    threads: 4
    log:
        'logs/reproduction_phase02/11.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input[0]:q} 11 > {log:q} 2>&1'

rule reproduce_11b:
    input:
        REPRO_WRAPPER, REPRO_SC + '11b_fit_grouped_cell_models.R', REPRO_DATA, REPRO + '/05_status.tsv', REPRO_09, REPRO_10
    output:
        directory(REPRO_11B)
    threads: 4
    log:
        'logs/reproduction_phase02/11b.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input[0]:q} 11b > {log:q} 2>&1'

rule reproduce_13:
    input:
        REPRO_WRAPPER, REPRO_SC + '13_descriptive_transdiagnostic_integration.R', REPRO_DATA, REPRO + '/05_status.tsv', REPRO_11
    output:
        directory(REPRO_13)
    threads: 4
    log:
        'logs/reproduction_phase02/13.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input[0]:q} 13 > {log:q} 2>&1'

rule reproduce_13b:
    input:
        REPRO_WRAPPER, REPRO_SC + '13b_adjusted_transdiagnostic_integration.R', REPRO_DATA, REPRO + '/05_status.tsv', REPRO_11, REPRO_11B
    output:
        directory(REPRO_13B)
    threads: 4
    log:
        'logs/reproduction_phase02/13b.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input[0]:q} 13b > {log:q} 2>&1'

rule reproduce_14:
    input:
        REPRO_WRAPPER, REPRO_SC + '14_shared_control_aware_inference.R', REPRO_DATA, REPRO + '/05_status.tsv', REPRO_09, REPRO_10, REPRO_11, REPRO_11B, REPRO + "/scripts/visualization/00_plot_style.R"
    output:
        directory(REPRO_14)
    threads: 4
    log:
        'logs/reproduction_phase02/14.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input[0]:q} 14 > {log:q} 2>&1'

# 08 transcriptomic integration, isolated and optional until numeric review.
rule reproduce_transcriptomic_integration:
    input:
        script='scripts/phase01b_GSE125583/08_integrate_AD_HD_PD_GSE125583.R',
        style='scripts/visualization/00_plot_style.R',
        ad='results/phase01/GSE125583/deseq2/GSE125583_deseq2_results.tsv',
        hd='results/phase01/core/deseq2/HD_deseq2_results.tsv',
        pd='results/phase01/core/deseq2/PD_deseq2_results.tsv',
        rosmap='results/phase01/ROSMAP/deseq2/ROSMAP_deseq2_results.tsv',
        rosmap_adj='results/phase01/ROSMAP/deseq2/ROSMAP_deseq2_results_adjusted.tsv'
    output:
        directory(REPRO + '/transcriptomic_integration')
    threads: 4
    log:
        'logs/reproduction_phase02/transcriptomic_integration.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && TCC_REPRO_EXPRESSION_OUTPUT={output:q} '
        'Rscript {input.script:q} > {log:q} 2>&1 && '
        'test -s {output:q}/tables/final_AD_HD_PD_integration_summary.tsv && '
        'test -s {output:q}/ROSMAP_validation/ROSMAP_validation_summary.tsv'

# Comparison records differences rather than declaring equivalence by default.
rule compare_reproduction_historical:
    input:
        script='scripts/maintenance/24_compare_reproduction.py',
        stages=[REPRO_MUSIC, REPRO_BISQUE, REPRO_DT_E, REPRO_DT_G, REPRO_09, REPRO_11, REPRO_11B, REPRO_14],
        historical=['results/deconvolution/' + f for f in [
          'MuSiC2/06_proportions_long_all.tsv', 'BisqueRNA/07_proportions_long_all.tsv',
          'dtangle/08e_replicacao_orientador/08e_proportions_long_all.tsv',
          'dtangle/08g_media_por_doador/08g_proportions_long_all.tsv',
          'Integrated_Comparison/09/09_proportions_long_harmonized.tsv',
          'Integrated_Comparison/11_adjusted/11_adjusted_pp_HC3.tsv',
          'Integrated_Comparison/11b_grouped/11b_grouped_adjusted_pp_HC3.tsv',
          'Integrated_Comparison/14_joint/14_joint_inference_with_classification.tsv']]
    output:
        REPRO + '/comparison_with_historical.tsv'
    log:
        'logs/reproduction_phase02/compare_historical.log'
    shell:
        'mkdir -p logs/reproduction_phase02 && python3 {input.script:q} > {log:q} 2>&1'
