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
  dpi = 300L,
  width_mm = 180,
  height_mm = 120,
  base_size = 11,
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
  if (!is.finite(dpi) || dpi < 300) stop('Resolucao inferior a 300 dpi')
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(path, plot = plot, width = width_mm, height = height_mm,
                  units = 'mm', dpi = dpi, bg = TCC_STYLE$background, limitsize = FALSE)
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
    plot.background = ggplot2::element_rect(fill = 'white', colour = NA),
    legend.background = ggplot2::element_rect(fill = 'white', colour = NA),
    plot.margin = ggplot2::margin(t = 9, r = 12, b = 13, l = 10),
    axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 8)),
    axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 8))
  )
}

# Substituto de ggsave: preserva o objeto e o tamanho original. DPI >= 300.
tcc_ggsave <- function(filename, plot = ggplot2::last_plot(), ...,
                        dpi = 300, bg = 'white') {
  if (!is.character(filename) || length(filename) != 1L || !nzchar(filename)) {
    stop('Nome de arquivo de figura invalido')
  }
  if (!inherits(plot, 'ggplot')) stop('tcc_ggsave requer um ggplot')
  if (!is.numeric(dpi) || !is.finite(dpi) || dpi < 300) dpi <- 300
  if (grepl('\\.png$', filename, ignore.case = TRUE)) dpi <- 300
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  # Nao injeta eixos em Venn, figuras 'void' ou plots sem coordenadas.
  p <- plot + tcc_export_theme()
  ggplot2::ggsave(filename = filename, plot = p, ...,
                  dpi = dpi, bg = bg, limitsize = FALSE)
  invisible(filename)
}

# Figuras em graficos base R: padronizar resolucao sem mexer nos dados.
tcc_png <- function(filename, ..., res = 300) {
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  grDevices::png(filename = filename, ..., res = 300)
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
