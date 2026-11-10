# Fase 01c — ROSMAP: instalação e execução

Este pacote contém oito scripts R (00–07) preparados para a Fase 01c, o `Snakefile_phase01c.smk`, um módulo gráfico compartilhado **igual ao da Fase 01b** e validadores Python. Não contém dados ROSMAP nem modifica a Fase 02. O script 08 NÃO é executado: a integração transdiagnóstica e a decisão final AD serão consolidadas no Snakefile geral após a auditoria.

## 1. Estrutura

- Código R: `scripts/phase01c_ROSMAP/00_audit.R` até `07_compare_AD_candidates.R`.
- Visual comum: `scripts/visualization/00_plot_style.R`.
- Workflow: `workflow/Snakefile_phase01c.smk`.
- Saídas: `results/phase01/ROSMAP/{audit,metadata,counts,harmonization,qc,deseq2,enrichment,comparison_GSE125583,figures,visualization}/`.
- Logs: `logs/phase01c/`.

**AD é roxo** `#7B2CBF`, controle cinza; PD rosa `#E75480` e HD azul `#277DA1` permanecem na identidade visual compartilhada.

## 2. Requisitos e entradas

Fase 01b concluída, incluindo:

- `results/phase01/GSE125583/deseq2/GSE125583_deseq2_results.tsv`
- `results/phase01/GSE125583/deseq2/GSE125583_deseq2_adjusted_results.tsv`

Na pasta `data/raw/ROSMAP/` são exigidos (NÃO são fornecidos neste ZIP):

- `ROSMAP_batch2_gene_all_counts_matrix_clean.txt`
- `ROSMAP_assay_rnaSeq_metadata.csv`
- `ROSMAP_biospecimen_metadata.csv`
- `ROSMAP_clinical.csv`

O R deve ter as dependências instaladas utilizadas pelos scripts (data.table, ggplot2, DESeq2, pheatmap, clusterProfiler, org.Hs.eg.db e AnnotationDbi, entre outras já registradas no código). `ragg` é opcional, mas melhora a renderização PNG.

## 3. Instalação sem unzip

Na RAIZ do repositório, depois de guardar um backup de scripts/ e workflow/:

```bash
python3 -m zipfile -e TCC_FASE01C_ROSMAP_600DPI_PDF_SNAKEMAKE.zip .
python3 scripts/maintenance/verify_phase01c_paths.py
```

Nenhuma pasta de reparação deve ser criada: o ZIP contém diretamente `scripts/...` e `workflow/...`.

## 4. Validar R e dry-run

```bash
Rscript -e 'fs <- list.files("scripts/phase01c_ROSMAP", pattern="[.]R$", full.names=TRUE); for (f in fs) { parse(file=f); cat("PASS:",f,"\n") }'

snakemake --snakefile workflow/Snakefile_phase01c.smk --cores 1 --dry-run phase01c_core
```

Observação: o teste de R verifica sintaxe, não executa os dados.

## 5. Executar sem refazer fases anteriores

```bash
snakemake --snakefile workflow/Snakefile_phase01c.smk --cores 1 --rerun-incomplete --printshellcmds phase01c_core
```

O workflow 01c NÃO recalcula 01b, mas depende de suas duas tabelas DESeq2. Se alguma estiver ausente, verifique primeiro a execução de 01b, sem copiar arquivos antigos de `results/candidate_GSE125583/`.

Para erro, abra `logs/phase01c/NN_nome.log`. Para inspecionar a auditoria das figuras:

```bash
cat results/phase01/ROSMAP/visualization/phase01c_figures_audit.tsv
find results/phase01/ROSMAP/figures -type f \( -name "*.png" -o -name "*.pdf" \) | sort
```

## 6. Limitações da entrega

- O script 08 permanece histórico/pendente até sua integração com resultados revisados de 01b, ROSMAP, HD/PD e comparação de métodos. A escolha científica já definida permanece **GSE125583 como AD principal e ROSMAP como validação**.
- As alterações propostas limitam-se a caminhos, apresentação e exportação das figuras. Nenhuma regra estatística foi intencionalmente alterada; compare os TSV finais com os anteriores para verificar equivalência.
- Heatmaps dependem de haver ao menos dois DEGs variáveis: sua ausência pode ser biologicamente/estatisticamente esperada. O verificador exige apenas PNGs obrigatórios, e cada PNG existente deve ter PDF correspondente e 600 dpi nominal.
- PDF vetorial não garante automaticamente leitura satisfatória quando reduzido para meia página. Revise especialmente os rótulos dos heatmaps no tamanho final do documento.
- Não rodamos a análise científica real neste ambiente; o `--dry-run` e a execução no seu servidor são obrigatórios.
