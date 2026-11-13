# Fase 01c — ROSMAP | auditoria, DESeq2, GSEA e comparacao com GSE125583.
# Executar na raiz do repositorio:
# snakemake --snakefile workflow/Snakefile_phase01c.smk --cores 1 --dry-run phase01c_core
# snakemake --snakefile workflow/Snakefile_phase01c.smk --cores 1 --rerun-incomplete --printshellcmds phase01c_core
# A etapa 08 (integracao transdiagnostica) ficara no Snakefile geral, nao aqui.

BASE = 'results/phase01/ROSMAP'
GSE = 'results/phase01/GSE125583'
FIG = BASE + '/figures'
SC = 'scripts/phase01c_ROSMAP'
STYLE = 'scripts/visualization/00_plot_style.R'
RAW = 'data/raw/ROSMAP'
RAW_COUNTS = RAW + '/ROSMAP_batch2_gene_all_counts_matrix_clean.txt'
RAW_ASSAY = RAW + '/ROSMAP_assay_rnaSeq_metadata.csv'
RAW_BIOSPEC = RAW + '/ROSMAP_biospecimen_metadata.csv'
RAW_CLINICAL = RAW + '/ROSMAP_clinical.csv'

rule phase01c_core:
    input:
        BASE + '/visualization/phase01c_figures_audit.tsv'

rule audit_ROSMAP:
    input:
        script = SC + '/00_audit.R',
        counts = RAW_COUNTS,
        assay = RAW_ASSAY,
        biospecimen = RAW_BIOSPEC,
        clinical = RAW_CLINICAL
    output:
        report = BASE + '/audit/00_audit_ROSMAP.txt',
        criteria = BASE + '/audit/00_predefined_selection_criteria.tsv'
    log: 'logs/phase01c/00_audit.log'
    shell:
        'mkdir -p logs/phase01c && Rscript {input.script} > {log} 2>&1 '
        '&& for f in {output}; do test -s "$f" || {{ echo "Missing/empty: $f" >&2; exit 1; }}; done'

rule prepare_metadata_ROSMAP:
    input:
        script = SC + '/01_prepare_metadata.R',
        audit = BASE + '/audit/00_predefined_selection_criteria.tsv',
        counts = RAW_COUNTS,
        assay = RAW_ASSAY,
        biospecimen = RAW_BIOSPEC,
        clinical = RAW_CLINICAL
    output:
        BASE + '/metadata/metadata_ROSMAP.tsv'
    log: 'logs/phase01c/01_metadata.log'
    shell:
        'mkdir -p logs/phase01c && Rscript {input.script} > {log} 2>&1 '
        '&& for f in {output}; do test -s "$f" || {{ echo "Missing/empty: $f" >&2; exit 1; }}; done'

rule prepare_counts_ROSMAP:
    input:
        script = SC + '/02_prepare_counts.R',
        metadata = BASE + '/metadata/metadata_ROSMAP.tsv',
        counts = RAW_COUNTS
    output:
        BASE + '/counts/counts_ROSMAP_raw_main.tsv.gz'
    log: 'logs/phase01c/02_counts.log'
    shell:
        'mkdir -p logs/phase01c && Rscript {input.script} > {log} 2>&1 '
        '&& for f in {output}; do test -s "$f" || {{ echo "Missing/empty: $f" >&2; exit 1; }}; done'

rule harmonize_genes_ROSMAP:
    input:
        script = SC + '/03_harmonize_genes.R',
        counts = BASE + '/counts/counts_ROSMAP_raw_main.tsv.gz',
        metadata = BASE + '/metadata/metadata_ROSMAP.tsv'
    output:
        counts = BASE + '/harmonization/counts_ROSMAP_GeneID_main.tsv.gz',
        annotation = BASE + '/harmonization/gene_annotation_ROSMAP_GeneID.tsv'
    log: 'logs/phase01c/03_harmonization.log'
    shell:
        'mkdir -p logs/phase01c && Rscript {input.script} > {log} 2>&1 '
        '&& for f in {output}; do test -s "$f" || {{ echo "Missing/empty: $f" >&2; exit 1; }}; done'

rule qc_ROSMAP:
    input:
        script = SC + '/04_qc_counts.R',
        style = STYLE,
        counts = BASE + '/harmonization/counts_ROSMAP_GeneID_main.tsv.gz',
        annotation = BASE + '/harmonization/gene_annotation_ROSMAP_GeneID.tsv',
        metadata = BASE + '/metadata/metadata_ROSMAP.tsv'
    output:
        counts = BASE + '/qc/counts_ROSMAP_GeneID_filtered.tsv.gz',
        annotation = BASE + '/qc/gene_annotation_ROSMAP_filtered.tsv',
        vst = BASE + '/qc/vst_ROSMAP_filtered.rds',
        pca_pdf = FIG + '/qc/PCA_ROSMAP_group.pdf',
        batch_pdf = FIG + '/qc/PCA_ROSMAP_sequencingBatch.pdf'
    log: 'logs/phase01c/04_qc.log'
    shell:
        'mkdir -p logs/phase01c && Rscript {input.script} > {log} 2>&1 '
        '&& for f in {output}; do test -s "$f" || {{ echo "Missing/empty: $f" >&2; exit 1; }}; done'

rule differential_expression_ROSMAP:
    input:
        script = SC + '/05_deseq2.R',
        style = STYLE,
        counts = BASE + '/qc/counts_ROSMAP_GeneID_filtered.tsv.gz',
        annotation = BASE + '/qc/gene_annotation_ROSMAP_filtered.tsv',
        vst = BASE + '/qc/vst_ROSMAP_filtered.rds',
        metadata = BASE + '/metadata/metadata_ROSMAP.tsv'
    output:
        main = BASE + '/deseq2/ROSMAP_deseq2_results.tsv',
        adjusted = BASE + '/deseq2/ROSMAP_deseq2_results_adjusted.tsv',
        model = BASE + '/deseq2/ROSMAP_deseq2_model_summary.tsv',
        ma_pdf = FIG + '/deseq2/MA_ROSMAP.pdf',
        volcano_pdf = FIG + '/deseq2/volcano_ROSMAP.pdf',
        stability_pdf = FIG + '/deseq2/log2FC_main_vs_adjusted_ROSMAP.pdf'
    log: 'logs/phase01c/05_deseq2.log'
    shell:
        'mkdir -p logs/phase01c && Rscript {input.script} > {log} 2>&1 '
        '&& for f in {output}; do test -s "$f" || {{ echo "Missing/empty: $f" >&2; exit 1; }}; done'

rule functional_enrichment_ROSMAP:
    input:
        script = SC + '/06_pathway_enrichment.R',
        style = STYLE,
        main = BASE + '/deseq2/ROSMAP_deseq2_results.tsv',
        adjusted = BASE + '/deseq2/ROSMAP_deseq2_results_adjusted.tsv'
    output:
        summary = BASE + '/enrichment/ROSMAP_enrichment_summary.tsv',
        ora_status = BASE + '/enrichment/ORA/ROSMAP_ORA_analysis_status.tsv',
        gsea_status = BASE + '/enrichment/GSEA/ROSMAP_GSEA_analysis_status.tsv'
    log: 'logs/phase01c/06_enrichment.log'
    shell:
        'mkdir -p logs/phase01c && Rscript {input.script} > {log} 2>&1 '
        '&& for f in {output}; do test -s "$f" || {{ echo "Missing/empty: $f" >&2; exit 1; }}; done'

rule compare_ROSMAP_GSE125583:
    input:
        script = SC + '/07_compare_AD_candidates.R',
        style = STYLE,
        criteria = BASE + '/audit/00_predefined_selection_criteria.tsv',
        rosmap_main = BASE + '/deseq2/ROSMAP_deseq2_results.tsv',
        rosmap_adjusted = BASE + '/deseq2/ROSMAP_deseq2_results_adjusted.tsv',
        enrichment = BASE + '/enrichment/ROSMAP_enrichment_summary.tsv',
        gse_main = GSE + '/deseq2/GSE125583_deseq2_results.tsv',
        gse_adjusted = GSE + '/deseq2/GSE125583_deseq2_adjusted_results.tsv'
    output:
        summary = BASE + '/comparison_GSE125583/AD_candidate_predefined_criteria_summary.tsv',
        gene = BASE + '/comparison_GSE125583/gene_level/AD_candidate_gene_concordance_summary.tsv',
        functional = BASE + '/comparison_GSE125583/functional/AD_candidate_GSEA_concordance_summary.tsv',
        scatter_pdf = FIG + '/comparison_GSE125583/log2FC_GSE125583_vs_ROSMAP_main.pdf',
        adjusted_pdf = FIG + '/comparison_GSE125583/log2FC_GSE125583_vs_ROSMAP_adjusted.pdf'
    log: 'logs/phase01c/07_comparison.log'
    shell:
        'mkdir -p logs/phase01c && Rscript {input.script} > {log} 2>&1 '
        '&& for f in {output}; do test -s "$f" || {{ echo "Missing/empty: $f" >&2; exit 1; }}; done'

rule audit_phase01c_figures:
    input:
        comparison = BASE + '/comparison_GSE125583/AD_candidate_predefined_criteria_summary.tsv',
        scatter_pdf = FIG + '/comparison_GSE125583/log2FC_GSE125583_vs_ROSMAP_main.pdf',
        pca_pdf = FIG + '/qc/PCA_ROSMAP_group.pdf',
        volcano_pdf = FIG + '/deseq2/volcano_ROSMAP.pdf',
        script = 'scripts/visualization/99_validate_phase01c_outputs.py'
    output:
        BASE + '/visualization/phase01c_figures_audit.tsv'
    params:
        root=BASE
    log: 'logs/phase01c/99_figure_audit.log'
    shell:
        'mkdir -p logs/phase01c && python3 {input.script} --root {params.root} --output {output} > {log} 2>&1 '
        '&& test -s {output}'
