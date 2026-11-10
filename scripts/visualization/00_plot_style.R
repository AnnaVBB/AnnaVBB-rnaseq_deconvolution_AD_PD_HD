# 00_plot_style.R | Identidade visual centralizada para figuras do TCC
# Usar: source('scripts/visualization/00_plot_style.R')
# Nunca reutilizar uma cor com outro significado entre familias de graficos.
# Paleta de doencas CONSOLIDADA: AD roxo, PD rosa, HD azul (Fase 01).
# Nao altera resultados numéricos; aplicar source em cada script que gera figuras.

if (!requireNamespace('ggplot2', quietly = TRUE)) {
  stop('Instale ggplot2 para utilizar o modulo de visualizacao.')
}

PLOT_PALETTES <- list(
  cell = c(
    Ex = '#0072B2', In = '#D55E00', Ast = '#009E73', Oli = '#CC79A7',
    Opc = '#E69F00', Mic = '#56B4E9', End = '#7F3C8D', Per = '#8C564B'
  ),
  cell_group = c(
    Neuronios = '#284B63', Oligodendroglia = '#8F5E99',
    Vascular = '#BA5A31'
  ),
  method = c(
    dtangle = '#264653', BisqueRNA = '#B5179E', MuSiC2 = '#F77F00'
  ),
  disease = c(
    AD = '#7B2CBF', PD = '#E75480', HD = '#277DA1'
  ),
  sex = c(
    M = '#286B53', F = '#A47524', Missing = '#A8A8A8'
  ),
  AD_cohort = c(
    GSE53697 = '#9877BC', GSE125583 = '#532380', ROSMAP = '#C3A3DF'
  ),
  deg = c(
    Down = '#266D82', Not_DEG = '#B0B0B0', Up = '#BB493E'
  ),
  batch = c(
    '9' = '#657685', NYGC2 = '#BB7B3F', NYGC3 = '#30928A'
  )
)

# Reutilizar uma cor entre familias e' proibido. Verifica hex exato.
all_colors <- unlist(PLOT_PALETTES, use.names = FALSE)
if (anyDuplicated(toupper(all_colors))) {
  stop('As paletas utilizam cores hexadecimais repetidas entre categorias.')
}

TCC_STYLE <- list(
  dpi = 600L,
  width_mm = 220,
  height_mm = 150,
  base_size = 12,
  axis_line_width = 0.40,
  histogram_border = '#202020',
  histogram_border_width = 0.28,
  background = 'white'
)

tcc_theme <- function(base_size = TCC_STYLE$base_size) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(color = '#252525', linewidth = TCC_STYLE$axis_line_width),
      axis.ticks = ggplot2::element_line(color = '#252525', linewidth = 0.35),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 8)),
      axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 8)),
      plot.title = ggplot2::element_text(face = 'bold', size = ggplot2::rel(1.10)),
      plot.subtitle = ggplot2::element_text(size = ggplot2::rel(.92)),
      legend.position = 'bottom',
      legend.box = 'vertical',
      legend.spacing.y = grid::unit(2, 'mm'),
      legend.margin = ggplot2::margin(t = 5, b = 5),
      plot.margin = ggplot2::margin(t = 8, r = 12, b = 10, l = 8),
      strip.background = ggplot2::element_rect(fill = '#F4F4F4', color = '#D6D6D6'),
      strip.text = ggplot2::element_text(face = 'bold'),
      panel.grid.major.y = ggplot2::element_line(color = '#EAEAEA', linewidth = 0.25),
      plot.background = ggplot2::element_rect(fill = 'white', color = NA),
      panel.background = ggplot2::element_rect(fill = 'white', color = NA)
    )
}

tcc_scale_color <- function(family, ...) {
  values <- PLOT_PALETTES[[family]]
  if (is.null(values)) stop('Paleta desconhecida: ', family)
  ggplot2::scale_color_manual(values = values, drop = FALSE, ...)
}

tcc_scale_fill <- function(family, ...) {
  values <- PLOT_PALETTES[[family]]
  if (is.null(values)) stop('Paleta desconhecida: ', family)
  ggplot2::scale_fill_manual(values = values, drop = FALSE, ...)
}

tcc_histogram <- function(..., bins = 30L, fill = '#ACBDCE') {
  # Contorno sempre visivel, mesmo com cores claras.
  ggplot2::geom_histogram(
    ..., bins = bins, fill = fill,
    color = TCC_STYLE$histogram_border,
    linewidth = TCC_STYLE$histogram_border_width
  )
}

tcc_save_plot <- function(plot, path, width_mm = TCC_STYLE$width_mm,
                          height_mm = TCC_STYLE$height_mm,
                          dpi = TCC_STYLE$dpi) {
  if (!inherits(plot, 'ggplot')) stop('Objeto nao e ggplot')
  if (!is.finite(width_mm) || width_mm <= 0 ||
      !is.finite(height_mm) || height_mm <= 0) stop('Dimensoes invalidas')
  if (!is.finite(dpi) || dpi < 600) stop('Resolucao inferior a 600 dpi')
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tcc_ggsave(path, plot = plot, width = width_mm, height = height_mm,
             units = 'mm', dpi = dpi, bg = TCC_STYLE$background)
  invisible(path)
}

tcc_assert_axes <- function(p) {
  # Verificacao de rotulos explicitamente declarados; revisao visual ainda e' necessaria.
  labs <- ggplot2::get_labs(p)
  if (is.null(labs$x) || is.null(labs$y) ||
      !nzchar(as.character(labs$x)) || !nzchar(as.character(labs$y))) {
    stop('Grafico sem rotulos explicitos de eixo X e/ou eixo Y')
  }
  invisible(TRUE)
}

# Tamanhos por CLASSE DE FIGURA; figuras de legendas grandes exigem ajuste
# no script de origem (como forest plots do 14), nao recorte posterior.
TCC_PLOT_SIZES <- list(
  standard = c(width_mm=180, height_mm=120),
  forest = c(width_mm=220, height_mm=155),
  grouped_bar = c(width_mm=200, height_mm=130),
  square = c(width_mm=155, height_mm=155)
)

tcc_plot_size <- function(type='standard') {
  x <- TCC_PLOT_SIZES[[type]]
  if (is.null(x)) stop('Tipo de tamanho desconhecido: ', type)
  x
}


# -------- Fase 01: funcoes compatíveis com as chamadas existentes --------
# Integracao nao altera dados, filtros, modelo DESeq2 ou resultados estatisticos.
# Manter dimensoes em polegadas dos graficos originais; uniformizar dpi/estilo.

tcc_group_colors <- function(disease) {
  if (!disease %in% names(PLOT_PALETTES$disease)) {
    stop('Doenca nao reconhecida: ', disease)
  }
  stats::setNames(c('#656565', unname(PLOT_PALETTES$disease[[disease]])),
                  c('Control', disease))
}

tcc_export_theme <- function() {
  ggplot2::theme(
    text = ggplot2::element_text(family = 'sans', size = 12),
    axis.text = ggplot2::element_text(size = 10.5, colour = '#252525'),
    axis.title = ggplot2::element_text(size = 12),
    legend.text = ggplot2::element_text(size = 10.5),
    legend.title = ggplot2::element_text(size = 11),
    plot.background = ggplot2::element_rect(fill = 'white', colour = NA),
    legend.background = ggplot2::element_rect(fill = 'white', colour = NA),
    plot.margin = ggplot2::margin(t = 9, r = 12, b = 13, l = 10),
    axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 8)),
    axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 8))
  )
}

# ==========================================================================
# Exportacao de figuras: PNG 600 dpi + PDF vetorial (mesmo nome base).
# Os scripts de analise preservam nomes e locais de resultados.
# Nao converter texto do PDF para imagem: ele permanece vetorial.
# Para PNG em sistemas headless, ragg e opcional e preferido.
# ==========================================================================

tcc_png_device <- function(filename, width, height, units = 'in', res = 600,
                           bg = 'white', ...) {
  if (requireNamespace('ragg', quietly = TRUE)) {
    ragg::agg_png(filename = filename, width = width, height = height,
                  units = units, res = res, background = bg, ...)
  } else if (isTRUE(capabilities('cairo'))) {
    grDevices::png(filename = filename, width = width, height = height,
                    units = units, res = res, bg = bg, type = 'cairo', ...)
  } else {
    grDevices::png(filename = filename, width = width, height = height,
                    units = units, res = res, bg = bg, ...)
  }
}

tcc_open_pdf <- function(filename, width, height, bg = 'white') {
  if (isTRUE(capabilities('cairo'))) {
    grDevices::cairo_pdf(filename = filename, width = width, height = height,
                         bg = bg, family = 'sans', onefile = TRUE)
  } else {
    grDevices::pdf(file = filename, width = width, height = height,
                   bg = bg, family = 'Helvetica', useDingbats = FALSE)
  }
}

tcc_pdf_sidecar <- function(filename) {
  if (!grepl('\\.png$', filename, ignore.case = TRUE)) {
    stop('Arquivo de saida deve terminar em .png: ', filename)
  }
  sub('\\.png$', '.pdf', filename, ignore.case = TRUE)
}

tcc_ggsave <- function(filename, plot = ggplot2::last_plot(), ...,
                       dpi = TCC_STYLE$dpi, bg = 'white', save_pdf = TRUE) {
  if (!is.character(filename) || length(filename) != 1L || !nzchar(filename)) {
    stop('Nome de arquivo de figura invalido')
  }
  if (!inherits(plot, 'ggplot')) stop('tcc_ggsave requer um ggplot')
  if (!is.numeric(dpi) || length(dpi) != 1L || !is.finite(dpi)) {
    stop('DPI invalido')
  }
  dpi <- max(600, dpi)
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  p <- plot + tcc_export_theme()
  if (grepl('\\.png$', filename, ignore.case = TRUE)) {
    ggplot2::ggsave(filename = filename, plot = p, ...,
                    device = tcc_png_device, dpi = dpi, bg = bg,
                    limitsize = FALSE)
    if (isTRUE(save_pdf)) {
      pdf_path <- tcc_pdf_sidecar(filename)
      pdf_device <- if (isTRUE(capabilities('cairo'))) {
        grDevices::cairo_pdf
      } else {
        grDevices::pdf
      }
      ggplot2::ggsave(filename = pdf_path, plot = p, ...,
                      device = pdf_device, bg = bg, limitsize = FALSE)
      if (!file.exists(pdf_path) || file.info(pdf_path)$size == 0L) {
        stop('PDF nao gerado: ', pdf_path)
      }
    }
  } else {
    ggplot2::ggsave(filename = filename, plot = p, ...,
                    dpi = dpi, bg = bg, limitsize = FALSE)
  }
  invisible(filename)
}

# Para dispositivos base R legados. NAO cria PDF automaticamente porque
# o conteudo grafico e executado fora desta funcao.
tcc_png <- function(filename, ..., res = TCC_STYLE$dpi) {
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  tcc_png_device(filename = filename, ..., res = max(600, res))
}

# A matriz/clustering de pheatmap e calculada apenas uma vez com silent=TRUE.
# O mesmo objeto (gtable) e renderizado para PNG e PDF, sem refazer agrupamento.
tcc_save_heatmap <- function(heatmap, filename, width = 11,
                             height = 11, dpi = TCC_STYLE$dpi,
                             save_pdf = TRUE) {
  if (is.null(heatmap$gtable)) stop('Forneca objeto pheatmap(..., silent=TRUE)')
  if (!is.finite(width) || width <= 0 || !is.finite(height) || height <= 0) {
    stop('Dimensoes de heatmap invalidas')
  }
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  draw_to_device <- function(open_device) {
    open_device()
    on.exit(grDevices::dev.off(), add = TRUE)
    grid::grid.newpage()
    grid::grid.draw(heatmap$gtable)
  }
  draw_to_device(function() tcc_png_device(
    filename = filename, width = width, height = height,
    units = 'in', res = max(600, dpi), bg = 'white'
  ))
  if (isTRUE(save_pdf)) {
    pdf_path <- tcc_pdf_sidecar(filename)
    draw_to_device(function() tcc_open_pdf(
      filename = pdf_path, width = width, height = height, bg = 'white'
    ))
  }
  invisible(filename)
}

# Evitar que uma figura com eixos cartesianos perca os rotulos ao exportar.
tcc_verify_cartesian_axes <- function(plot, label = 'figura') {
  x <- plot$labels$x
  y <- plot$labels$y
  if (is.null(x) || is.null(y) || identical(x, '') || identical(y, '')) {
    warning('Inspecionar eixos de ', label, ': x/y nao declarados explicitamente.')
  }
  invisible(TRUE)
}
