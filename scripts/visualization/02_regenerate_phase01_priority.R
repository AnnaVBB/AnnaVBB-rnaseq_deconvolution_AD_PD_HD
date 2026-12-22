# Regeneração independente das figuras prioritárias da Fase 01.
# Entradas: tabelas científicas existentes. Não executa DESeq2, ORA, GSEA ou
# integração de expressão diferencial; apenas renderiza dados já calculados.
# Uso: Rscript scripts/visualization/02_regenerate_phase01_priority.R
#      Rscript scripts/visualization/02_regenerate_phase01_priority.R --publish
# A opção --publish gera primeiro todas as figuras em staging, preserva as
# originais em backups/ e então copia apenas os pares PNG/PDF aprovados.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
source("scripts/visualization/00_plot_style.R", encoding = "UTF-8")
source("scripts/visualization/01_export_publication.R", encoding = "UTF-8")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 0L || identical(args, "--publish"))
publish <- identical(args, "--publish")
COLOR_AD <- PLOT_PALETTES$disease[["AD"]]
COLOR_HD <- PLOT_PALETTES$disease[["HD"]]
COLOR_PD <- PLOT_PALETTES$disease[["PD"]]
root <- Sys.getenv("TCC_PHASE01_STAGE_ROOT", unset = "logs/workflow/figure_review")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
stage <- tempfile("phase01_priority_", tmpdir = root)
dir.create(stage)
ora_input <- "results/phase01/ROSMAP/enrichment/ORA"
ora_output <- "results/phase01/ROSMAP/figures/enrichment"
integration <- "results/reproduction_phase02/transcriptomic_integration"
ora_status <- fread(file.path(ora_input, "ROSMAP_ORA_analysis_status.tsv"))
stopifnot(all(c("analysis_type", "database", "model", "direction",
                "n_input_genes", "status") %in% names(ora_status)))
regions <- fread(file.path(integration, "tables/final_threeway_regions.tsv"))
stopifnot(all(c("criterion", "region", "N") %in% names(regions)))
paths <- character()
register <- function(relative_path) {
  paths <<- c(paths, relative_path, sub("[.]png$", ".pdf", relative_path))
  file.path(stage, relative_path)
}

# Reutiliza a geometria e as cores do script 08 da integração original.
plot_threeway_venn <- function(
  region_dt,
  title,
  subtitle,
  output_file
) {

  # --------------------------------------------------------------------------
  # Esta função reproduz o padrão visual já estabelecido na Fase 01b:
  #
  #   AD = roxo  (#7B2CBF)
  #   HD = azul  (#2783A5)
  #   PD = rosa  (#ED4C78)
  #
  # O fundo é explicitamente branco para evitar PNG transparente/escuro.
  # --------------------------------------------------------------------------

  circle_points <- function(
    cx,
    cy,
    radius = 2.35,
    n = 500,
    group
  ) {

    theta <- seq(
      0,
      2 * pi,
      length.out = n
    )

    data.table(
      x = cx + radius * cos(theta),
      y = cy + radius * sin(theta),
      group = group
    )
  }

  get_n <- function(region_name) {

    value <- region_dt[
      region == region_name,
      N
    ]

    if (length(value) == 0) {
      return(0L)
    }

    as.integer(value[1])
  }

  # Mesma geometria utilizada no script 08 da Fase 01b.
  circles <- rbindlist(
    list(
      circle_points(
        3.90,
        5.45,
        group = "AD"
      ),
      circle_points(
        6.60,
        5.45,
        group = "HD"
      ),
      circle_points(
        5.25,
        3.15,
        group = "PD"
      )
    )
  )

  # Posições das sete regiões do Venn.
  label_positions <- data.table(
    region = c(
      "AD_only",
      "HD_only",
      "PD_only",
      "AD_HD_only",
      "AD_PD_only",
      "HD_PD_only",
      "AD_HD_PD"
    ),
    x = c(
      3.25,
      7.25,
      5.25,
      5.25,
      4.10,
      6.40,
      5.25
    ),
    y = c(
      5.75,
      5.75,
      2.20,
      6.35,
      4.05,
      4.05,
      4.95
    ),
    n = c(
      get_n("AD_only"),
      get_n("HD_only"),
      get_n("PD_only"),
      get_n("AD_HD_only"),
      get_n("AD_PD_only"),
      get_n("HD_PD_only"),
      get_n("AD_HD_PD")
    )
  )

  # Rótulos das doenças.
  set_labels <- data.table(
    label = c(
      "AD",
      "HD",
      "PD"
    ),
    x = c(
      2.35,
      8.15,
      5.25
    ),
    y = c(
      8.15,
      8.15,
      0.10
    ),
    color = c(
      COLOR_AD,
      COLOR_HD,
      COLOR_PD
    )
  )

  p <- ggplot() +

    # AD — roxo.
    geom_polygon(
      data = circles[
        group == "AD"
      ],
      aes(
        x = x,
        y = y
      ),
      fill = COLOR_AD,
      alpha = 0.25,
      color = COLOR_AD,
      linewidth = 1.25
    ) +

    # HD — azul.
    geom_polygon(
      data = circles[
        group == "HD"
      ],
      aes(
        x = x,
        y = y
      ),
      fill = COLOR_HD,
      alpha = 0.25,
      color = COLOR_HD,
      linewidth = 1.25
    ) +

    # PD — rosa.
    geom_polygon(
      data = circles[
        group == "PD"
      ],
      aes(
        x = x,
        y = y
      ),
      fill = COLOR_PD,
      alpha = 0.25,
      color = COLOR_PD,
      linewidth = 1.25
    ) +

    # Números das sete regiões, sem caixas, como no padrão anterior.
    geom_text(
      data = label_positions,
      aes(
        x = x,
        y = y,
        label = n
      ),
      size = 7,
      color = "black"
    ) +

    # Nome de cada doença na cor correspondente.
    geom_text(
      data = set_labels,
      aes(
        x = x,
        y = y,
        label = label,
        color = color
      ),
      size = 10,
      fontface = "bold",
      show.legend = FALSE
    ) +

    scale_color_identity() +

    coord_fixed(
      xlim = c(
        0.7,
        9.8
      ),
      ylim = c(
        -0.4,
        9.5
      ),
      clip = "off"
    ) +

    labs(
      title = title,
      subtitle = subtitle
    ) +

    theme_void(
      base_size = 16
    ) +

    theme(
      plot.background = element_rect(
        fill = "white",
        color = NA
      ),
      panel.background = element_rect(
        fill = "white",
        color = NA
      ),
      plot.title = element_text(
        face = "bold",
        size = 22,
        hjust = 0.5,
        margin = margin(
          b = 5
        ),
        color = "black"
      ),
      plot.subtitle = element_text(
        size = 14,
        hjust = 0.5,
        margin = margin(
          b = 15
        ),
        color = "black"
      ),
      plot.margin = margin(
        20,
        20,
        20,
        20
      )
    )

  tcc_export_png_pdf(
    filename = output_file,
    plot = p,
    width = 11,
    height = 8.5,
    dpi = 600,
    bg = "white"
  )

  invisible(p)
}

# Reconstrói os três Venn exclusivamente a partir das sete regiões armazenadas.
# Os tamanhos das listas são somas das respectivas regiões, não novos testes.
region_names <- c("AD_only", "HD_only", "PD_only", "AD_HD_only",
                  "AD_PD_only", "HD_PD_only", "AD_HD_PD")
venn_plan <- data.table(
  criterion = c("primary_common_universe", "strict_common_universe",
                "article_like_nominal_full_lists"),
  title = c("Interseção dos DEGs — critério principal",
            "Interseção dos DEGs — análise de sensibilidade",
            "Interseção dos genes — critério comparativo nominal"),
  threshold = c("Universo testável comum: FDR < 0,05 e |log2FC| > 0,58",
                "Universo testável comum: FDR < 0,05 e |log2FC| > 1",
                "p < 0,05 e |log2FC| > 1"),
  filename = c("venn_final_primary_AD_HD_PD.png", "venn_final_strict_AD_HD_PD.png",
               "venn_final_article_like_nominal_AD_HD_PD.png")
)
for (i in seq_len(nrow(venn_plan))) {
  plan <- venn_plan[i]
  d <- regions[criterion == plan$criterion]
  stopifnot(nrow(d) == 7L, !anyDuplicated(d$region),
            setequal(d$region, region_names),
            is.numeric(d$N), all(is.finite(d$N)),
            all(d$N >= 0), all(d$N == floor(d$N)))
  n <- setNames(d$N, d$region)
  totals <- c(AD = sum(n[c("AD_only", "AD_HD_only", "AD_PD_only", "AD_HD_PD")]),
              HD = sum(n[c("HD_only", "AD_HD_only", "HD_PD_only", "AD_HD_PD")]),
              PD = sum(n[c("PD_only", "AD_PD_only", "HD_PD_only", "AD_HD_PD")]))
  label <- if (i == 3L) "Listas completas" else "Listas no universo comum"
  subtitle <- paste0(plan$threshold, "\n", label, ": ",
                     paste(names(totals), totals, sep = " = ", collapse = ", "))
  plot_threeway_venn(d, plan$title, subtitle,
                     register(file.path(integration, "plots", plan$filename)))
  cat("PASS: Venn", plan$criterion, "interseção tripla:", n[["AD_HD_PD"]], "\n")
}

# ORA: os quatro gráficos prioritários detectados na inspeção visual.
# O status registrado diferencia execução concluída de análise pulada.
ora_plan <- data.table(
  database = c("GO_BP", "GO_BP", "KEGG", "KEGG"),
  model = c("adjusted", "main", "adjusted", "adjusted"),
  direction = c("up", "all", "down", "up"),
  expected_status = c("skipped_too_few_genes", "completed", "completed", "skipped_too_few_genes")
)

parse_ratio <- function(x) {
  vapply(strsplit(as.character(x), "/", fixed = TRUE), function(z) {
    if (length(z) != 2L) stop("GeneRatio inválido.")
    values <- as.numeric(z)
    stopifnot(all(is.finite(values)), values[2] > 0,
              values[1] >= 0, values[1] <= values[2])
    values[1] / values[2]
  }, numeric(1))
}

for (i in seq_len(nrow(ora_plan))) {
  plan <- ora_plan[i]
  record <- ora_status[analysis_type == "ORA" & database == plan$database &
                         model == plan$model & direction == plan$direction]
  stopifnot(nrow(record) == 1L, identical(record$status, plan$expected_status))
  stem <- paste("ORA", plan$database, plan$model, plan$direction, sep = "_")
  input <- file.path(ora_input, paste0(stem, ".tsv"))
  stopifnot(file.exists(input), file.info(input)$size > 0)
  d <- fread(input)
  db <- if (plan$database == "GO_BP") "GO:BP" else "KEGG"
  model_pt <- if (plan$model == "main") "modelo principal" else "modelo ajustado"
  direction_pt <- c(all = "todos os DEGs", up = "maior expressão", down = "menor expressão")[[plan$direction]]
  title <- paste0("ROSMAP — ORA ", db, " | ", model_pt, " | ", direction_pt)
  if (record$status == "skipped_too_few_genes") {
    stopifnot(nrow(d) == 0L, is.finite(record$n_input_genes),
              record$n_input_genes >= 0, record$n_input_genes < 5L)
    p <- ggplot() +
      annotate("text", x = 0.5, y = 0.5,
               label = "Análise não executada\nNúmero insuficiente de genes", size = 5) +
      xlim(0, 1) + ylim(0, 1) +
      labs(title = title, subtitle = paste0(record$n_input_genes,
            " genes disponíveis (mínimo exigido: 5)")) +
      theme_void(base_size = 12) +
      theme(plot.title = element_text(face = "bold"),
            plot.margin = margin(15, 15, 15, 15))
    width <- 11; height <- 6.5
  } else {
    stopifnot(all(c("p.adjust", "GeneRatio", "Description", "Count") %in% names(d)),
              is.numeric(d$p.adjust))
    sig <- d[!is.na(p.adjust) & p.adjust < 0.05]
    # As duas figuras concluídas continham termos significativos na prévia.
    # Uma alteração inesperada da tabela é motivo para parar, não inventar dados.
    stopifnot(nrow(sig) > 0L, all(is.finite(sig$p.adjust)), all(sig$p.adjust > 0))
    sig[, GeneRatio_numeric := parse_ratio(GeneRatio)]
    sig <- sig[order(p.adjust, -GeneRatio_numeric)][seq_len(min(.N, 15L))]
    stopifnot(!anyNA(sig$Description), !anyDuplicated(sig$Description),
              is.numeric(sig$Count), all(is.finite(sig$Count)), all(sig$Count > 0))
    sig[, Description_plot := factor(Description, levels = rev(Description))]
    # Dois valores-limite bastam para evitar sobreposição de rótulos na barra.
    color_ticks <- unique(range(-log10(sig$p.adjust)))
    color_labels <- function(x) {
      # Aumenta a precisão se os limites forem muito próximos.
      for (digits in 4:15) {
        a <- format(x, digits = digits, trim = TRUE)
        if (!anyDuplicated(a)) return(a)
      }
      format(x, digits = 16, trim = TRUE)
    }
    p <- ggplot(sig, aes(x = GeneRatio_numeric, y = Description_plot,
                         size = Count, color = -log10(p.adjust))) +
      geom_point(alpha = 0.85) +
      scale_size_continuous(breaks = unique(sort(sig$Count))) +
      scale_color_continuous(breaks = color_ticks, labels = color_labels) +
      labs(title = title, x = "Proporção de genes (GeneRatio)",
           y = NULL, size = "Genes", color = "−log10(FDR)") +
      guides(color = guide_colorbar(barwidth = grid::unit(75, "mm"),
                                   barheight = grid::unit(5, "mm"))) +
      tcc_theme(base_size = 11) +
      theme(legend.box = "vertical", plot.margin = margin(12, 18, 12, 12))
    width <- 12; height <- 8.5
  }
  tcc_export_png_pdf(register(file.path(ora_output, paste0(stem, ".png"))),
                      p, width = width, height = height, dpi = 600)
  cat("PASS: ORA", stem, record$status, "\n")
}

stopifnot(length(paths) == 14L, !anyDuplicated(paths),
          all(file.exists(file.path(stage, paths))),
          all(file.info(file.path(stage, paths))$size > 100))
fwrite(data.table(path = paths), file.path(stage, "manifest.tsv"), sep = "\t")
cat("PASS: 7 pares PNG/PDF produzidos em", stage, "\n")
if (publish) {
  # Exige que as 14 figuras originais existam, e salva todas antes da substituição.
  stopifnot(all(file.exists(paths)), all(file.info(paths)$size > 100))
  backup <- tempfile("phase01_priority_", tmpdir = "backups")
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
  cat("PASS: somente as 14 figuras publicadas. Backup:", backup, "\n")
} else {
  cat("Nenhuma figura oficial modificada. Use --publish para aplicar após conferir.\n")
}
