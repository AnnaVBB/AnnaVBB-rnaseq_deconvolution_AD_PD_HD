# Nov/2026 — execucao isolada. Nao remove, move ou usa arquivos de results legados.
# Fase 01 original — AD/HD/PD. Regras alinhadas aos scripts atuais.
# Executar a partir da raiz do repositorio:
#   snakemake --snakefile workflow/Snakefile_phase01.smk --cores 1 --dry-run phase01_core
#   snakemake --snakefile workflow/Snakefile_phase01.smk --cores 1 phase01_core
# Nao altera a Fase 02, o relatorio ou o Snakefile historico.

from pathlib import Path

BASE = "scripts/phase01"
STYLE = "scripts/visualization/00_plot_style.R"
VERIFY = "scripts/visualization/99_validate_phase01_outputs.py"
RAW = [
    "data/raw/GSE53697/GSE53697_RNAseq_AD.txt.gz",
    "data/raw/GSE53697/GSE53697_family.soft.gz",
    "data/raw/GSE64810/GSE64810_raw_counts_GRCh38.p13_NCBI.tsv.gz",
    "data/raw/GSE64810/GSE64810_family.soft.gz",
    "data/raw/GSE68719/GSE68719_raw_counts_GRCh38.p13_NCBI.tsv.gz",
    "data/raw/GSE68719/GSE68719_family.soft.gz",
    "data/raw/Human.GRCh38.p13.annot.tsv.gz",
]

# Cada etapa usa como output um arquivo REAL gerado pelo R.
# Isso evita stamps falsos que indicariam sucesso sem resultado.
rule phase01_core:
    input:
        "results/phase01/core/integration/gene_integration.tsv",
        "results/phase01/core/deseq2/deseq2_summary.tsv",
        "results/phase01/core/enrichment/enrichment_summary.tsv",
        "results/phase01/core/visualization/phase01_png_audit.tsv",

rule phase01_figures:
    input:
        "results/phase01/core/visualization/phase01_png_audit.tsv"

rule audit_raw:
    input:
        raw=RAW,
        script=f"{BASE}/00_audit_raw_data.R"
    output:
        "results/phase01/core/audit/00_gene_universe_audit.tsv"
    log: "logs/phase01/00_audit_raw.log"
    shell:
        "mkdir -p logs/phase01 && Rscript {input.script:q} > {log:q} 2>&1 && test -s {output:q}"

rule prepare_metadata:
    input:
        audited="results/phase01/core/audit/00_gene_universe_audit.tsv",
        script=f"{BASE}/01_prepare_metadata.R",
        raw=RAW
    output:
        expand("results/phase01/core/metadata/metadata_{disease}.tsv", disease=["AD", "HD", "PD"])
    log: "logs/phase01/01_metadata.log"
    shell:
        "mkdir -p logs/phase01 && Rscript {input.script:q} > {log:q} 2>&1 && for f in {output:q}; do test -s \"$f\" || exit 1; done"

rule prepare_counts:
    input:
        metadata=rules.prepare_metadata.output,
        script=f"{BASE}/02_prepare_counts.R",
        raw=RAW
    output:
        expand("results/phase01/core/counts/counts_{disease}.tsv", disease=["AD", "HD", "PD"])
    log: "logs/phase01/02_counts.log"
    shell:
        "mkdir -p logs/phase01 && Rscript {input.script:q} > {log:q} 2>&1 && for f in {output:q}; do test -s \"$f\" || exit 1; done"

rule harmonize_genes:
    input:
        counts=rules.prepare_counts.output,
        script=f"{BASE}/03_harmonize_genes.R",
        annotation="data/raw/Human.GRCh38.p13.annot.tsv.gz"
    output:
        "results/phase01/core/harmonization/gene_master.tsv"
    log: "logs/phase01/03_harmonize.log"
    shell:
        "mkdir -p logs/phase01 && Rscript {input.script:q} > {log:q} 2>&1 && test -s {output:q}"

rule qc_and_pca:
    input:
        harmonization=rules.harmonize_genes.output,
        counts=rules.prepare_counts.output,
        metadata=rules.prepare_metadata.output,
        script=f"{BASE}/04_qc_counts.R",
        style=STYLE
    output:
        expand("results/phase01/core/qc/counts_{disease}_DE_filtered.tsv", disease=["AD", "HD", "PD"]),
        expand("results/phase01/core/figures/{disease}/PCA.png", disease=["AD", "HD", "PD"]),
        expand("results/phase01/core/figures/{disease}/PCA.pdf", disease=["AD", "HD", "PD"])
    log: "logs/phase01/04_qc.log"
    shell:
        "mkdir -p logs/phase01 && Rscript {input.script:q} > {log:q} 2>&1 && for f in {output:q}; do test -s \"$f\" || exit 1; done"

rule differential_expression:
    input:
        qc=expand("results/phase01/core/qc/counts_{disease}_DE_filtered.tsv", disease=["AD", "HD", "PD"]),
        metadata=rules.prepare_metadata.output,
        gene_master=rules.harmonize_genes.output,
        script=f"{BASE}/05_deseq2.R",
        style=STYLE
    output:
        expand("results/phase01/core/deseq2/{disease}_deseq2_results.tsv", disease=["AD", "HD", "PD"]),
        "results/phase01/core/deseq2/deseq2_summary.tsv",
        expand("results/phase01/core/figures/{disease}/MA_plot.pdf", disease=["AD", "HD", "PD"]),
        expand("results/phase01/core/figures/{disease}/volcano_plot.pdf", disease=["AD", "HD", "PD"])
    log: "logs/phase01/05_deseq2.log"
    shell:
        "mkdir -p logs/phase01 && Rscript {input.script:q} > {log:q} 2>&1 && for f in {output:q}; do test -s \"$f\" || exit 1; done"

rule functional_enrichment:
    input:
        deg=expand("results/phase01/core/deseq2/{disease}_deseq2_results.tsv", disease=["AD", "HD", "PD"]) + ["results/phase01/core/deseq2/deseq2_summary.tsv"],
        script=f"{BASE}/06_pathway_enrichment.R",
        style=STYLE
    output:
        "results/phase01/core/enrichment/enrichment_summary.tsv",
        "results/phase01/core/enrichment/GSEA_GO_BP.tsv",
        "results/phase01/core/enrichment/GSEA_KEGG.tsv",
        "results/phase01/core/enrichment/ORA_GO_BP.tsv",
        "results/phase01/core/enrichment/ORA_KEGG.tsv"
    log: "logs/phase01/06_enrichment.log"
    shell:
        "mkdir -p logs/phase01 && Rscript {input.script:q} > {log:q} 2>&1 && test -s results/phase01/core/enrichment/enrichment_summary.tsv && for f in results/phase01/core/enrichment/GSEA_GO_BP.tsv results/phase01/core/enrichment/GSEA_KEGG.tsv results/phase01/core/enrichment/ORA_GO_BP.tsv results/phase01/core/enrichment/ORA_KEGG.tsv; do test -e \"$f\" || exit 1; done"

rule integrate_diseases:
    input:
        deg=expand("results/phase01/core/deseq2/{disease}_deseq2_results.tsv", disease=["AD", "HD", "PD"]) + ["results/phase01/core/deseq2/deseq2_summary.tsv"],
        enrichment=rules.functional_enrichment.output,
        script=f"{BASE}/07_cross_disease_integration.R",
        style=STYLE
    output:
        "results/phase01/core/integration/gene_integration.tsv",
        "results/phase01/core/figures/integration/primary_deg_patterns.pdf",
        "results/phase01/core/figures/integration/venn_common_primary_AD_HD_PD.pdf",
        "results/phase01/core/figures/integration/venn_common_sensitivity_AD_HD_PD.pdf",
        "results/phase01/core/figures/integration/venn_article_like_nominal_AD_HD_PD.pdf",
        "results/phase01/core/figures/integration/log2FC_HD_vs_PD_pairwise.pdf"
    log: "logs/phase01/07_integration.log"
    shell:
        "mkdir -p logs/phase01 && Rscript {input.script:q} > {log:q} 2>&1 "
        "&& for f in {output:q}; do "
        "if [ ! -s \"$f\" ]; then echo \"ERRO: saida ausente ou vazia: $f\" >&2; exit 1; fi; "
        "done"

rule audit_figures:
    input:
        integration=rules.integrate_diseases.output,
        qc=rules.qc_and_pca.output,
        script=VERIFY
    output:
        "results/phase01/core/visualization/phase01_png_audit.tsv"
    log: "logs/phase01/99_png_audit.log"
    shell:
        "mkdir -p logs/phase01 && python3 {input.script:q} > {log:q} 2>&1 && test -s {output:q}"
