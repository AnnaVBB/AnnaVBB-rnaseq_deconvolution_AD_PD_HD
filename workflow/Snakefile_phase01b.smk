# Fase 01b: GSE125583 vs GSE53697, sem incluir ROSMAP nesta etapa.
# Executar da raiz: snakemake -s workflow/Snakefile_phase01b.smk -n --cores 1 phase01b_core
# As regras da Fase 01 original ja devem ter sido executadas antes.
# O arquivo 08_integrate_AD_HD_PD_GSE125583.R exige ROSMAP, portanto NAO e
# executado por este workflow (sera adicionado ao Snakefile geral apos phase01c).

from pathlib import Path

BASE = 'results/phase01/GSE125583'
CORE = 'results/phase01/core'
F = BASE + '/figures'
SC = 'scripts/phase01b_GSE125583'
STYLE = 'scripts/visualization/00_plot_style.R'
RAW_AD = 'data/raw/GSE125583/GSE125583_raw_counts_GRCh38.p13_NCBI.tsv.gz'
SOFT_AD = 'data/raw/GSE125583/GSE125583_family.soft.gz'
RAW_HD = 'data/raw/GSE64810/GSE64810_raw_counts_GRCh38.p13_NCBI.tsv.gz'
RAW_PD = 'data/raw/GSE68719/GSE68719_raw_counts_GRCh38.p13_NCBI.tsv.gz'
ANNOT = 'data/raw/Human.GRCh38.p13.annot.tsv.gz'

rule phase01b_core:
    input:
        BASE + '/visualization/phase01b_figures_audit.tsv'

rule audit_GSE125583:
    input:
        script = SC + '/00_audit_GSE125583.R',
        raw_ad = RAW_AD,
        soft_ad = SOFT_AD,
        raw_hd = RAW_HD,
        raw_pd = RAW_PD
    output:
        BASE + '/audit/00_gene_universe_raw.tsv',
        BASE + '/audit/00_audit_GSE125583.txt'
    log: 'logs/phase01b/00_audit.log'
    shell:
        'mkdir -p logs/phase01b && Rscript {input.script} > {log} 2>&1'

rule prepare_metadata_GSE125583:
    input:
        script = SC + '/01_prepare_metadata_GSE125583.R',
        previous = BASE + '/audit/00_gene_universe_raw.tsv',
        raw = RAW_AD,
        soft = SOFT_AD
    output:
        BASE + '/metadata/metadata_GSE125583.tsv'
    log: 'logs/phase01b/01_metadata.log'
    shell:
        'mkdir -p logs/phase01b && Rscript {input.script} > {log} 2>&1'

rule prepare_counts_GSE125583:
    input:
        script = SC + '/02_prepare_counts_GSE125583.R',
        meta = BASE + '/metadata/metadata_GSE125583.tsv',
        raw = RAW_AD
    output:
        BASE + '/counts/counts_GSE125583.tsv'
    log: 'logs/phase01b/02_counts.log'
    shell:
        'mkdir -p logs/phase01b && Rscript {input.script} > {log} 2>&1'

rule harmonize_genes_GSE125583:
    input:
        script = SC + '/03_harmonize_genes_GSE125583.R',
        counts = BASE + '/counts/counts_GSE125583.tsv',
        raw_hd = RAW_HD,
        raw_pd = RAW_PD,
        annotation = ANNOT
    output:
        BASE + '/harmonization/gene_master_GSE125583_HD_PD.tsv'
    log: 'logs/phase01b/03_harmonization.log'
    shell:
        'mkdir -p logs/phase01b && Rscript {input.script} > {log} 2>&1'

rule qc_GSE125583:
    input:
        script = SC + '/04_qc_counts_GSE125583.R',
        style = STYLE,
        counts = BASE + '/counts/counts_GSE125583.tsv',
        meta = BASE + '/metadata/metadata_GSE125583.tsv'
    output:
        counts = BASE + '/qc/counts_GSE125583_DE_filtered.tsv',
        sample = BASE + '/qc/sample_qc_summary.tsv',
        pca_pdf = F + '/qc/PCA_GSE125583_group.pdf',
        library_pdf = F + '/qc/library_size_GSE125583.pdf'
    log: 'logs/phase01b/04_qc.log'
    shell:
        'mkdir -p logs/phase01b && Rscript {input.script} > {log} 2>&1'

rule differential_expression_GSE125583:
    input:
        script = SC + '/05_deseq2_GSE125583.R',
        style = STYLE,
        counts = BASE + '/qc/counts_GSE125583_DE_filtered.tsv',
        meta = BASE + '/metadata/metadata_GSE125583.tsv',
        gene_master = BASE + '/harmonization/gene_master_GSE125583_HD_PD.tsv'
    output:
        results = BASE + '/deseq2/GSE125583_deseq2_results.tsv',
        adjusted = BASE + '/deseq2/GSE125583_deseq2_adjusted_results.tsv',
        summary = BASE + '/deseq2/deseq2_summary_GSE125583.tsv',
        ma_pdf = F + '/deseq2/MA_GSE125583.pdf',
        volcano_pdf = F + '/deseq2/volcano_GSE125583.pdf'
    log: 'logs/phase01b/05_deseq2.log'
    shell:
        'mkdir -p logs/phase01b && Rscript {input.script} > {log} 2>&1'

rule pathway_enrichment_GSE125583:
    input:
        script = SC + '/06_pathway_enrichment_GSE125583.R',
        style = STYLE,
        results = BASE + '/deseq2/GSE125583_deseq2_results.tsv'
    output:
        BASE + '/enrichment/enrichment_summary_GSE125583.tsv'
    log: 'logs/phase01b/06_enrichment.log'
    shell:
        'mkdir -p logs/phase01b && Rscript {input.script} > {log} 2>&1'

rule compare_AD_datasets:
    input:
        script = SC + '/07_compare_AD_datasets.R',
        style = STYLE,
        enrichment = BASE + '/enrichment/enrichment_summary_GSE125583.tsv',
        new_counts = BASE + '/counts/counts_GSE125583.tsv',
        new_filtered = BASE + '/qc/counts_GSE125583_DE_filtered.tsv',
        new_metadata = BASE + '/metadata/metadata_GSE125583.tsv',
        new_deseq = BASE + '/deseq2/GSE125583_deseq2_results.tsv',
        old_counts = CORE + '/counts/counts_AD.tsv',
        old_filtered = CORE + '/qc/counts_AD_DE_filtered.tsv',
        old_metadata = CORE + '/metadata/metadata_AD.tsv',
        old_deseq = CORE + '/deseq2/AD_deseq2_results.tsv',
        hd_filtered = CORE + '/qc/counts_HD_DE_filtered.tsv',
        pd_filtered = CORE + '/qc/counts_PD_DE_filtered.tsv'
    output:
        table = BASE + '/comparison_AD/AD_dataset_characteristics.tsv',
        counts_pdf = F + '/comparison_AD/AD_dataset_DEG_counts.pdf',
        concordance_pdf = F + '/comparison_AD/AD_old_vs_new_log2FC.pdf'
    log: 'logs/phase01b/07_comparison.log'
    shell:
        'mkdir -p logs/phase01b && Rscript {input.script} > {log} 2>&1'

rule audit_phase01b_figures:
    input:
        comparison = BASE + '/comparison_AD/AD_dataset_characteristics.tsv',
        volcano_pdf = F + '/deseq2/volcano_GSE125583.pdf',
        comparison_pdf = F + '/comparison_AD/AD_dataset_DEG_counts.pdf',
        script = 'scripts/visualization/99_validate_phase01b_outputs.py'
    output:
        BASE + '/visualization/phase01b_figures_audit.tsv'
    params:
        root=BASE
    log: 'logs/phase01b/99_figure_audit.log'
    shell:
        'mkdir -p logs/phase01b && python3 {input.script} --root {params.root} --output {output} > {log} 2>&1'
