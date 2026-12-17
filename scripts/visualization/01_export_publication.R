# Exportador independente para rotinas históricas de visualização.
# Não modifica os objetos ggplot nem as tabelas analíticas.
tcc_export_png_pdf <- function(filename, plot, width, height, dpi = 600,
                               units = "in", bg = "white", limitsize = FALSE, ...) {
  if (!inherits(plot, "ggplot")) stop("Objeto gráfico inválido.")
  if (!identical(tolower(tools::file_ext(filename)), "png"))
    stop("Esperado caminho de exportação PNG.")
  if (!is.finite(dpi) || dpi < 600) stop("Resolução inferior a 600 dpi.")
  if (!capabilities("cairo") || !isTRUE(l10n_info()[["UTF-8"]]))
    stop("A exportação requer sessão UTF-8 e suporte ao Cairo.")
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(filename, plot = plot, width = width, height = height,
                  units = units, dpi = dpi, bg = bg, device = "png",
                  type = "cairo", limitsize = limitsize, ...)
  pdf <- paste0(tools::file_path_sans_ext(filename), ".pdf")
  ggplot2::ggsave(pdf, plot = plot, width = width, height = height,
                  units = units, bg = bg, device = grDevices::cairo_pdf,
                  dpi = dpi, limitsize = limitsize, ...)
  if (!all(file.exists(c(filename, pdf))) ||
      any(file.info(c(filename, pdf))$size <= 100))
    stop("Exportação PNG/PDF incompleta.")
  invisible(filename)
}
