# Regenerador dos gráficos MA e vulcão da Fase 01, independente da estimação.
# Usa blocos de visualização dos scripts 05 das três fases; apenas os rótulos
# e o dispositivo de exportação foram alterados. Não ajusta modelos.
# Sem argumentos: gera em staging. --publish: publica após backup e validação.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(ggrepel)})
source("scripts/visualization/00_plot_style.R", encoding="UTF-8")
source("scripts/visualization/01_export_publication.R", encoding="UTF-8")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==0L || identical(args, "--publish"))
publish <- identical(args, "--publish")
root <- Sys.getenv("TCC_PHASE01_STAGE_ROOT", unset = "logs/workflow/figure_review")
dir.create(root, recursive=TRUE, showWarnings=FALSE)
stage <- tempfile("phase01_expression_", tmpdir=root)
dir.create(stage)
paths <- character()
register <- function(path) {
  paths <<- c(paths, path, sub("[.]png$", ".pdf", path))
  file.path(stage, path)
}
assert_columns <- function(dt, required, object_name) {
  missing <- setdiff(required, names(dt))
  if (length(missing)) stop(object_name, ": colunas ausentes: ", paste(missing, collapse=", "))
  invisible(TRUE)
}
read_results <- function(path, required) {
  stopifnot(file.exists(path), file.info(path)$size>0)
  dt <- fread(path, sep="\t", na.strings="NA")
  assert_columns(dt, required, path)
  stopifnot(nrow(dt)>0L, is.numeric(dt$log2FoldChange), is.numeric(dt$padj))
  dt
}
check_direction <- function(x) {
  stopifnot(!anyNA(x), all(x %in% c("Down", "Not_DEG", "Up")))
}
# Mesmos critérios e paleta dos scripts originais.
alpha <- ALPHA <- PRIMARY_ALPHA <- 0.05
lfc_threshold <- PRIMARY_LFC <- 0.58
n_volcano_labels <- VOLCANO_LABEL_N <- 10L
deg_colors <- PRIMARY_COLORS <- PLOT_PALETTES$deg
deg_labels <- c(Down="Menor expressão", Not_DEG="Não DEG", Up="Maior expressão")
core_root <- "results/phase01/core"
gse_root <- "results/phase01/GSE125583"
ros_root <- "results/phase01/ROSMAP"
inputs <- c(file.path(core_root, "deseq2", paste0(c("AD","HD","PD"), "_deseq2_results.tsv")),
            file.path(gse_root, "deseq2/GSE125583_deseq2_results.tsv"),
            file.path(ros_root, "deseq2", c("ROSMAP_deseq2_results.tsv", "ROSMAP_deseq2_results_adjusted.tsv")))
stopifnot(all(file.exists(inputs)))
before <- tools::md5sum(inputs)

# Núcleo original: conserva a ordem das categorias, seleção de rótulos e piso do padj.
plots_dir <- file.path(core_root, "figures")
for (dataset_name in c("AD", "HD", "PD")) {
  res_dt <- read_results(file.path(core_root,"deseq2",paste0(dataset_name,"_deseq2_results.tsv")),
    c("baseMean","log2FoldChange","padj","direction","DEG","abs_log2FoldChange","plot_label"))
  check_direction(res_dt$direction)
  res_dt[, direction := factor(direction, levels=c("Down","Not_DEG","Up"))]
  ma_dt <- res_dt[
    !is.na(baseMean) &
      baseMean > 0 &
      !is.na(log2FoldChange)
  ]


  ma_plot <- ggplot(
    ma_dt,
    aes(
      x = baseMean,
      y = log2FoldChange,
      color = direction
    )
  ) +
    geom_point(
      alpha = 0.55,
      size = 1.3
    ) +
    geom_hline(
      yintercept = c(
        -lfc_threshold,
        lfc_threshold
      ),
      linetype = "dashed",
      linewidth = 0.45
    ) +
    scale_x_log10() +
    scale_color_manual(
      values = deg_colors,
      labels = function(x) unname(deg_labels[x]),
      drop = FALSE
    ) +
    labs(
      title = paste0(
        "Gráfico MA — ",
        dataset_name
      ),
      subtitle = paste0(
        "Critério principal: FDR < 0,05 e |log2FC| > 0,58"
      ),
      x = "Expressão média normalizada (baseMean)",
      y = "log2FC",
      color = "Classificação"
    ) +
    theme_classic(
      base_size = 12
    ) +
    theme(
      legend.position = "right",
      plot.title = element_text(
        face = "bold"
      )
    )


  ma_output <- register(file.path(plots_dir, dataset_name, "MA_plot.png"))


  tcc_export_png_pdf(
    filename = ma_output,
    plot = ma_plot,
    width = 9.5,
    height = 7,
    dpi = 600
  )


  cat(
    "MA plot:",
    ma_output,
    "\n"
  )


  # ============================================================================
  # 7.18. VOLCANO PLOT
  #
  # x = log2FoldChange
  # y = -log10(padj)
  #
  # Linhas:
  #   FDR = 0.05
  #   log2FC = +/- 0.58
  #
  # Os 10 DEGs com menor padj são rotulados.
  # ============================================================================

  volcano_dt <- copy(
    res_dt[
      !is.na(log2FoldChange) &
        !is.na(padj)
    ]
  )


  # Evitar -log10(0) = Inf exclusivamente para visualização.
  #
  # Os valores originais de padj NÃO são modificados na tabela do DESeq2.

  positive_padj <- volcano_dt[
    padj > 0,
    padj
  ]


  if (length(positive_padj) > 0) {

    plot_padj_floor <- min(
      positive_padj
    ) / 10

  } else {

    plot_padj_floor <- .Machine$double.xmin
  }


  plot_padj_floor <- max(
    plot_padj_floor,
    .Machine$double.xmin
  )


  volcano_dt[
    ,
    padj_plot := pmax(
      padj,
      plot_padj_floor
    )
  ]


  volcano_dt[
    ,
    neg_log10_padj := -log10(
      padj_plot
    )
  ]


  # Top genes para labels:
  # primeiro menor padj, depois maior |log2FC|.

  volcano_labels <- volcano_dt[
    DEG == TRUE
  ]


  setorder(
    volcano_labels,
    padj,
    -abs_log2FoldChange,
    na.last = TRUE
  )


  volcano_labels <- head(
    volcano_labels,
    n_volcano_labels
  )


  volcano_plot <- ggplot(
    volcano_dt,
    aes(
      x = log2FoldChange,
      y = neg_log10_padj,
      color = direction
    )
  ) +
    geom_point(
      alpha = 0.60,
      size = 1.4
    ) +
    geom_vline(
      xintercept = c(
        -lfc_threshold,
        lfc_threshold
      ),
      linetype = "dashed",
      linewidth = 0.45
    ) +
    geom_hline(
      yintercept = -log10(
        alpha
      ),
      linetype = "dashed",
      linewidth = 0.45
    ) +
    scale_color_manual(
      values = deg_colors,
      labels = function(x) unname(deg_labels[x]),
      drop = FALSE
    ) +
    labs(
      title = paste0(
        "Gráfico vulcão — ",
        dataset_name
      ),
      subtitle = paste0(
        "Critério principal: FDR < 0,05 e |log2FC| > 0,58"
      ),
      x = "log2FC",
      y = expression(
        -log[10]("valor de p ajustado")
      ),
      color = "Classificação"
    ) +
    theme_classic(
      base_size = 12
    ) +
    theme(
      legend.position = "right",
      plot.title = element_text(
        face = "bold"
      )
    )


  if (nrow(volcano_labels) > 0) {

    volcano_plot <- volcano_plot +
      geom_text_repel(
        data = volcano_labels,
        aes(
          label = plot_label
        ),
        size = 3.6,
        box.padding = 0.45,
        point.padding = 0.25,
        min.segment.length = 0,
        max.overlaps = Inf,
        show.legend = FALSE,
        seed = 123
      )
  }


  volcano_output <- register(file.path(plots_dir, dataset_name, "volcano_plot.png"))


  tcc_export_png_pdf(
    filename = volcano_output,
    plot = volcano_plot,
    width = 10,
    height = 7.5,
    dpi = 600
  )


  cat(
    "Volcano plot:",
    volcano_output,
    "\n"
  )



}

# GSE125583: preserva a seleção por Symbol, escala, dimensão e piso original.
main_results <- read_results(file.path(gse_root, "deseq2/GSE125583_deseq2_results.tsv"),
  c("baseMean", "log2FoldChange", "padj", "primary_direction", "Symbol"))
check_direction(main_results$primary_direction)
ma_plot_file <- register(file.path(gse_root, "figures/deseq2/MA_GSE125583.png"))
volcano_plot_file <- register(file.path(gse_root, "figures/deseq2/volcano_GSE125583.png"))
plot_theme <- function() {

  theme_bw(
    base_size = 12
  ) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 15
      ),
      plot.subtitle = element_text(
        size = 11
      ),
      axis.title = element_text(
        face = "bold"
      ),
      legend.title = element_text(
        face = "bold"
      )
    )
}

ma_data <- copy(
  main_results
)

ma_data[
  ,
  baseMean_plot := pmax(
    baseMean,
    1e-6
  )
]

p_ma <- ggplot(
  ma_data[
    !is.na(
      log2FoldChange
    )
  ],
  aes(
    x = baseMean_plot,
    y = log2FoldChange,
    color = primary_direction
  )
) +
  geom_point(
    alpha = 0.45,
    size = 1.2
  ) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.5
  ) +
  geom_hline(
    yintercept = c(
      -PRIMARY_LFC,
      PRIMARY_LFC
    ),
    linetype = "dashed",
    linewidth = 0.5
  ) +
  scale_x_log10() +
  scale_color_manual(
    values = PRIMARY_COLORS,
    labels = function(x) unname(deg_labels[x]),
    breaks = c(
      "Up",
      "Down",
      "Not_DEG"
    )
  ) +
  labs(
    title = "Gráfico MA — GSE125583",
    subtitle = "AD versus controle. FDR < 0,05 e |log2FC| > 0,58",
    x = "Contagens médias normalizadas (baseMean, log10)",
    y = "log2FC",
    color = "Classificação"
  ) +
  plot_theme()

tcc_export_png_pdf(
  filename = ma_plot_file,
  plot = p_ma,
  width = 8,
  height = 6,
  dpi = 600
)


# ==============================================================================
# 16. VOLCANO PLOT
# ==============================================================================
#
# O volcano plot combina:
#
#   eixo x -> magnitude do efeito (log2FoldChange)
#   eixo y -> significância estatística (-log10 do padj)
#
# Os genes são classificados segundo o critério principal:
#
#   FDR < 0,05 e |log2FC| > 0,58
#
# Para manter o padrão visual utilizado nos volcano plots de HD e PD,
# rotulamos os 10 DEGs principais com menor padj.
# ==============================================================================


# ------------------------------------------------------------------------------
# 16.1 Preparar dados do volcano
# ------------------------------------------------------------------------------

volcano_data <- copy(
  main_results
)


# Para visualização, genes sem padj ou log2FC não entram no volcano.
volcano_data <- volcano_data[
  !is.na(
    padj
  ) &
    !is.na(
      log2FoldChange
    )
]


# ------------------------------------------------------------------------------
# 16.2 Evitar valores infinitos em -log10(padj)
# ------------------------------------------------------------------------------
#
# Se algum padj for numericamente igual a zero, -log10(0) produziria Inf.
# Substituímos apenas para fins gráficos pelo menor padj positivo observado.

min_positive_padj <- min(
  volcano_data$padj[
    volcano_data$padj > 0
  ],
  na.rm = TRUE
)

if (
  !is.finite(
    min_positive_padj
  )
) {
  min_positive_padj <- .Machine$double.xmin
}


volcano_data[
  ,
  padj_plot := pmax(
    padj,
    min_positive_padj
  )
]


volcano_data[
  ,
  minus_log10_padj := -log10(
    padj_plot
  )
]


# ------------------------------------------------------------------------------
# 16.3 Selecionar genes para rotular
# ------------------------------------------------------------------------------
#
# Selecionamos somente genes classificados como DEG pelo critério principal.
#
# Critério de ordenação:
#   1. menor padj;
#   2. maior |log2FoldChange| em caso de empate.
#
# Apenas genes com Symbol disponível são considerados.
#
# A seleção é objetiva e reproduzível, evitando escolher genes manualmente.

volcano_labels <- volcano_data[
  primary_direction != "Not_DEG" &
    !is.na(Symbol) &
    trimws(Symbol) != ""
]


# order() permite utilizar expressões como abs(log2FoldChange),
# ao contrário de setorder(), que trabalha diretamente com nomes de colunas.
volcano_labels <- volcano_labels[
  order(
    padj,
    -abs(log2FoldChange)
  )
]


# Manter apenas os 10 DEGs principais mais significativos.
volcano_labels <- head(
  volcano_labels,
  10L
)

# ------------------------------------------------------------------------------
# 16.4 Construir volcano plot
# ------------------------------------------------------------------------------

p_volcano <- ggplot(
  volcano_data,
  aes(
    x = log2FoldChange,
    y = minus_log10_padj,
    color = primary_direction
  )
) +

  geom_point(
    alpha = 0.55,
    size = 1.3
  ) +

  # Limiares de magnitude do efeito
  geom_vline(
    xintercept = c(
      -PRIMARY_LFC,
      PRIMARY_LFC
    ),
    linetype = "dashed",
    linewidth = 0.5
  ) +

  # Limiar de FDR = 0,05
  geom_hline(
    yintercept = -log10(
      ALPHA
    ),
    linetype = "dashed",
    linewidth = 0.5
  ) +

  scale_color_manual(
    values = PRIMARY_COLORS,
    labels = function(x) unname(deg_labels[x]),
    breaks = c(
      "Down",
      "Not_DEG",
      "Up"
    )
  ) +

  # --------------------------------------------------------------------------
  # Rótulos dos top 10 DEGs
  # --------------------------------------------------------------------------
  #
  # geom_text_repel reposiciona os nomes automaticamente para reduzir
  # sobreposição entre os rótulos.

  ggrepel::geom_text_repel(
    data = volcano_labels,
    aes(
      label = Symbol
    ),
    size = 3.8,
    box.padding = 0.45,
    point.padding = 0.25,
    min.segment.length = 0,
    max.overlaps = Inf,
    seed = 123,
    show.legend = FALSE
  ) +

  labs(
    title = "Gráfico vulcão — GSE125583",

    subtitle = "AD versus controle. FDR < 0,05 e |log2FC| > 0,58",

    x = "log2FC",

    # Mesmo significado de FDR/padj, mas mais próximo da nomenclatura
    # usada nos gráficos anteriores de HD e PD.
    y = expression(
      -log[10]("valor de p ajustado")
    ),

    color = "Classificação"
  ) +

  plot_theme()


# ------------------------------------------------------------------------------
# 16.5 Salvar figura
# ------------------------------------------------------------------------------

tcc_export_png_pdf(
  filename = volcano_plot_file,
  plot = p_volcano,
  width = 9,
  height = 7,
  dpi = 600
)



# ROSMAP: preserva a função de volcano validada anteriormente, incluindo
# a verificação da classificação salva e a substituição gráfica de zeros.
make_volcano <- function(res_dt, output_file, model_label) {
  assert_columns(res_dt, c("log2FoldChange", "padj"), model_label)
  if (!is.numeric(res_dt$log2FoldChange) || !is.numeric(res_dt$padj)) {
    stop(model_label, ": log2FoldChange e padj devem ser numéricos.")
  }

  volcano_dt <- copy(res_dt)
  valid <- is.finite(volcano_dt$log2FoldChange) &
    is.finite(volcano_dt$padj) &
    volcano_dt$padj >= 0 & volcano_dt$padj <= 1
  volcano_dt <- volcano_dt[valid]
  if (nrow(volcano_dt) == 0L) {
    stop(model_label, ": nenhum gene válido para o volcano.")
  }

  positive_padj <- volcano_dt$padj[volcano_dt$padj > 0]
  padj_floor <- if (length(positive_padj)) {
    max(min(positive_padj) / 10, .Machine$double.xmin)
  } else {
    .Machine$double.xmin
  }
  # Substituir somente zeros; manter todos os valores positivos originais.
  volcano_dt[, padj_plot := fifelse(padj == 0, padj_floor, padj)]
  volcano_dt[, minus_log10_padj := -log10(padj_plot)]

  # Mesmos limites estritos usados por classify_results().
  volcano_dt[, volcano_class := fifelse(
    padj < PRIMARY_ALPHA & log2FoldChange > PRIMARY_LFC, "Up",
    fifelse(padj < PRIMARY_ALPHA & log2FoldChange < -PRIMARY_LFC,
            "Down", "Not_DEG")
  )]
  if ("direction" %in% names(volcano_dt)) {
    if (anyNA(volcano_dt$direction) ||
        any(as.character(volcano_dt$direction) != volcano_dt$volcano_class)) {
      stop(model_label, ": classificação do TSV diverge do critério principal.")
    }
  }
  volcano_dt[, volcano_class := factor(
    volcano_class, levels = c("Down", "Not_DEG", "Up")
  )]

  # Preservar rótulos do script original, com fallback para GeneID.
  if (!"plot_label" %in% names(volcano_dt)) {
    if ("GeneID" %in% names(volcano_dt)) {
      volcano_dt[, plot_label := as.character(GeneID)]
    } else {
      volcano_dt[, plot_label := NA_character_]
    }
    if ("symbol" %in% names(volcano_dt)) {
      volcano_dt[!is.na(symbol) & nzchar(trimws(as.character(symbol))),
                 plot_label := as.character(symbol)]
    }
  }
  volcano_dt[, plot_label := as.character(plot_label)]
  volcano_labels <- head(
    volcano_dt[volcano_class != "Not_DEG" &
                 !is.na(plot_label) & nzchar(trimws(plot_label))][
      order(padj, -abs(log2FoldChange))
    ], VOLCANO_LABEL_N
  )

  p <- ggplot(
    volcano_dt,
    aes(x = log2FoldChange, y = minus_log10_padj, color = volcano_class)
  ) +
    geom_point(alpha = 0.60, size = 1.4) +
    geom_vline(xintercept = c(-PRIMARY_LFC, PRIMARY_LFC),
               linetype = "dashed", linewidth = 0.45) +
    geom_hline(yintercept = -log10(PRIMARY_ALPHA),
               linetype = "dashed", linewidth = 0.45) +
    scale_color_manual(values = PLOT_PALETTES$deg,
                       labels = function(x) unname(deg_labels[x]),
                       breaks = c("Down", "Not_DEG", "Up"), drop = FALSE) +
    labs(
      title = paste0("ROSMAP — Gráfico vulcão | ", model_label),
      subtitle = "Critério principal: BH-FDR < 0,05 e |log2FC| > 0,58",
      x = "log2FC (AD / controle)",
      y = expression(-log[10]("valor de p ajustado")),
      color = "Classificação"
    ) +
    tcc_theme(base_size = 13)

  if (nrow(volcano_labels) > 0L) {
    p <- p + ggrepel::geom_text_repel(
      data = volcano_labels, aes(label = plot_label),
      size = 3.6, box.padding = 0.45, point.padding = 0.25,
      min.segment.length = 0, max.overlaps = Inf,
      seed = 123, show.legend = FALSE
    )
  }
  tcc_export_png_pdf(filename = output_file, plot = p,
             width = 10, height = 7.5, dpi = 600)
  message(model_label, ": ", nrow(volcano_dt), " genes plotados; ",
          sum(!valid), " excluídos; ",
          sum(volcano_dt$volcano_class != "Not_DEG"), " DEGs principais.")
  invisible(p)
}


make_volcano(read_results(inputs[5], c("log2FoldChange", "padj")),
             register(file.path(ros_root, "figures/deseq2/volcano_ROSMAP.png")), "modelo principal")
make_volcano(read_results(inputs[6], c("log2FoldChange", "padj")),
             register(file.path(ros_root, "figures/deseq2/volcano_ROSMAP_adjusted.png")), "modelo ajustado")
stopifnot(identical(before, tools::md5sum(inputs)))
cat("PASS: seis tabelas DESeq2 preservadas (MD5).\n")
stopifnot(length(paths) == 20L, !anyDuplicated(paths),
          all(file.exists(file.path(stage, paths))),
          all(file.info(file.path(stage, paths))$size > 100))
fwrite(data.table(path = paths), file.path(stage, "manifest.tsv"), sep = "\t")
cat("PASS: 10 pares PNG/PDF produzidos em", stage, "\n")
if (publish) {
  # Exige que as 20 arquivos originais existam, e salva todas antes da substituição.
  stopifnot(all(file.exists(paths)), all(file.info(paths)$size > 100))
  backup <- tempfile("phase01_expression_", tmpdir = "backups")
  dir.create(backup, recursive = TRUE)
  for (path in paths) {
    dest <- file.path(backup, path)
    dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
    if (!file.copy(path, dest, overwrite = FALSE, copy.date = TRUE))
      stop("Falha ao preservar ", path)
  }
  if (!identical(unname(tools::md5sum(paths)),
                 unname(tools::md5sum(file.path(backup, paths)))))
    stop("Falha de integridade do backup.")
  ok <- tryCatch({
    all(file.copy(file.path(stage, paths), paths, overwrite = TRUE)) &&
      identical(unname(tools::md5sum(file.path(stage, paths))),
                unname(tools::md5sum(paths)))
  }, error = function(e) FALSE)
  if (!ok) {
    restored <- file.copy(file.path(backup, paths), paths, overwrite = TRUE, copy.date = TRUE)
    stop("Falha na publicação. Restauração: ", all(restored), ". Backup: ", backup)
  }
  cat("PASS: somente os 20 arquivos publicados. Backup:", backup, "\n")
} else {
  cat("Nenhuma figura oficial modificada. Use --publish para aplicar após conferir.\n")
}
