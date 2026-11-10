# Teste independente de matrizes para os dispositivos PNG/PDF do TCC.
# Nao gera nem altera resultados cientificos.

source(file.path('scripts', 'visualization', '00_plot_style.R'))
if (!requireNamespace('pheatmap', quietly = TRUE)) {
  stop('Pacote pheatmap ausente. Necessario para heatmap da Fase 01.')
}

testdir <- tempfile('tcc_figures_smoke_')
dir.create(testdir)

set.seed(101)
point_dt <- data.frame(x = 1:10, y = (1:10) + stats::rnorm(10))
p <- ggplot2::ggplot(point_dt, ggplot2::aes(x, y)) +
  ggplot2::geom_point(color = PLOT_PALETTES$disease[['AD']], size = 2) +
  ggplot2::labs(x = 'Eixo X', y = 'Eixo Y', title = 'Teste de exportacao') +
  tcc_theme()

png1 <- file.path(testdir, 'test_plot.png')
tcc_ggsave(png1, p, width = 7, height = 5, dpi = 600)
stopifnot(file.exists(png1), file.info(png1)$size > 1000)
stopifnot(file.exists(tcc_pdf_sidecar(png1)))
stopifnot(file.info(tcc_pdf_sidecar(png1))$size > 1000)

mat <- matrix(stats::rnorm(120), nrow = 12,
              dimnames = list(paste0('Gene', 1:12), paste0('Amostra', 1:10)))
ph <- pheatmap::pheatmap(mat, silent = TRUE, fontsize_row = 10,
                         show_colnames = FALSE, border_color = NA)
png2 <- file.path(testdir, 'test_heatmap.png')
tcc_save_heatmap(ph, filename = png2, width = 7, height = 7, dpi = 600)
stopifnot(file.exists(png2), file.info(png2)$size > 1000)
stopifnot(file.exists(tcc_pdf_sidecar(png2)))
stopifnot(file.info(tcc_pdf_sidecar(png2))$size > 1000)
unlink(testdir, recursive = TRUE)
cat('PASS: dispositivo PNG 600 dpi, PDF vetorial e heatmap.\n')
