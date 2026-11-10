#!/usr/bin/env Rscript
# Teste nao destrutivo: apenas parse, disponibilidade do modulo e parametros visuais.
# Nao executa DESeq2, nao le FASTQ ou contagens, nao altera resultados cientificos.

base <- 'scripts'
rels <- c(
  'phase01/04_qc_counts.R',
  'phase01/05_deseq2.R',
  'phase01/06_pathway_enrichment.R',
  'phase01/07_cross_disease_integration.R',
  'phase01b_GSE125583/04_qc_counts_GSE125583.R',
  'phase01b_GSE125583/05_deseq2_GSE125583.R',
  'phase01b_GSE125583/06_pathway_enrichment_GSE125583.R',
  'phase01b_GSE125583/07_compare_AD_datasets.R',
  'phase01b_GSE125583/08_integrate_AD_HD_PD_GSE125583.R',
  'phase01c_ROSMAP/04_qc_counts.R',
  'phase01c_ROSMAP/05_deseq2.R',
  'phase01c_ROSMAP/06_pathway_enrichment.R',
  'phase01c_ROSMAP/07_compare_AD_candidates.R',
  'phase01c_ROSMAP/08_integrate_AD_HD_PD.R'
)
modulo <- file.path(base, 'visualization', '00_plot_style.R')
stopifnot(file.exists(modulo))
# `parse()` do R e a verificacao definitiva de sintaxe dos arquivos.
invisible(parse(file = modulo))
source(modulo, local = FALSE)
stopifnot(
  identical(unname(PLOT_PALETTES$disease[['AD']]), '#7B2CBF'),
  identical(unname(PLOT_PALETTES$disease[['PD']]), '#E75480'),
  identical(unname(PLOT_PALETTES$disease[['HD']]), '#277DA1'),
  TCC_STYLE$dpi >= 300L,
  length(unique(toupper(unname(unlist(PLOT_PALETTES))))) ==
    length(unlist(PLOT_PALETTES))
)

checks <- lapply(rels, function(rel) {
  f <- file.path(base, rel)
  if (!file.exists(f)) stop('Arquivo ausente: ', f)
  expr <- tryCatch(parse(file = f), error = function(e) {
    stop('Erro de sintaxe em ', f, ': ', conditionMessage(e))
  })
  code <- paste(readLines(f, warn = FALSE), collapse = '\n')
  has_style <- grepl('00_plot_style.R', code, fixed = TRUE)
  n_export <- length(gregexpr('tcc_ggsave[[:space:]]*\\(', code,
                              perl = TRUE)[[1]])
  if (n_export == 1L && !grepl('tcc_ggsave', code, fixed = TRUE)) n_export <- 0L
  if (!has_style || n_export < 1L) stop('Modulo ou exportacao ausente: ', f)
  data.frame(script = rel, sintaxe = 'PASS', expressions = length(expr),
             exports_ggplot = n_export, modulo_visual = 'PASS')
})
result <- do.call(rbind, checks)
dir.create('results/visualization', recursive = TRUE, showWarnings = FALSE)
write.table(result, file = 'results/visualization/98_validacao_fase01.tsv',
            sep = '\t', row.names = FALSE, quote = FALSE)
print(result, row.names = FALSE)
cat('\nPASS: 14 scripts com sintaxe valida e modulo visual carregado.\n')
cat('ATENCAO: isto NAO executa os dados, nem prova que todos os PNGs foram regenerados.\n')
