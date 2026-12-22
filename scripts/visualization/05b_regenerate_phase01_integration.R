# Regeneração independente da integração transcriptômica e estabilidade dos modelos.
# Não executa DESeq2, VST, PCA, ORA ou GSEA. Somente leitura e visualização.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source("scripts/visualization/00_plot_style.R", encoding="UTF-8")
source("scripts/visualization/01_export_publication.R", encoding="UTF-8")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==0L || identical(args, "--publish"))
publish <- identical(args, "--publish")
root <- Sys.getenv("TCC_PHASE01_STAGE_ROOT", unset = "logs/workflow/figure_review")
dir.create(root, recursive=TRUE, showWarnings=FALSE)
stage <- tempfile("phase01_integration_", tmpdir=root)
dir.create(stage)
paths <- character()
inputs <- character()
md5_before <- character()
read_table <- function(path) {
  stopifnot(file.exists(path), file.info(path)$size > 0)
  if (!path %in% inputs) {
    inputs <<- c(inputs, path)
    md5_before <<- c(md5_before, tools::md5sum(path))
  }
  fread(path, sep="\t", na.strings=c("NA", ""))
}
tcc_ggsave <- function(filename, plot, width, height, dpi=600, bg="white") {
  stopifnot(!filename %in% paths, grepl("[.]png$",filename))
  paths <<- c(paths, filename, sub("[.]png$", ".pdf", filename))
  tcc_export_png_pdf(file.path(stage, filename), plot, width, height, dpi)
}

core <- "results/phase01/core"
gse <- "results/phase01/GSE125583"
ros <- "results/phase01/ROSMAP"
final <- "results/reproduction_phase02/transcriptomic_integration"
plot_dir <- file.path(core,"figures/integration")
alpha <- 0.05
pattern_levels <- c("AD only","HD only","PD only","AD+HD","AD+PD","HD+PD","AD+HD+PD","None")
disease_colors <- PLOT_PALETTES$disease

pattern_colors <- c(
  "AD only" = PLOT_PALETTES$disease[["AD"]],
  "HD only" = PLOT_PALETTES$disease[["HD"]],
  "PD only" = PLOT_PALETTES$disease[["PD"]],
  "AD+HD" = "#B17A2C", "AD+PD" = "#B65D65",
  "HD+PD" = "#2A887B", "AD+HD+PD" = "#4F668A")

scatter_colors <- c("Not_DEG" = "#CFCFCF",
                     "HD_only" = PLOT_PALETTES$disease[["HD"]],
                     "PD_only" = PLOT_PALETTES$disease[["PD"]],
                     "HD+PD" = "#B17A2C")

scatter_alpha <- c(
  "Not_DEG" = 0.28,
  "HD_only" = 0.62,
  "PD_only" = 0.62,
  "HD+PD" = 0.85
)
create_venn_plot <- function(
  venn_result,
  title,
  subtitle
) {

  dt <- copy(
    venn_result$regions
  )

  get_n <- function(pattern_name) {

    value <- dt[
      pattern == pattern_name,
      n_genes
    ]

    if (length(value) == 0) {
      return(0L)
    }

    return(
      as.integer(
        value[1]
      )
    )
  }

  theta <- seq(
    0,
    2 * pi,
    length.out = 600
  )

  circle_data <- rbindlist(
    list(
      data.table(
        x = -0.85 + 1.45 * cos(theta),
        y =  0.55 + 1.45 * sin(theta),
        disease = "AD"
      ),
      data.table(
        x =  0.85 + 1.45 * cos(theta),
        y =  0.55 + 1.45 * sin(theta),
        disease = "HD"
      ),
      data.table(
        x =  0.00 + 1.45 * cos(theta),
        y = -0.85 + 1.45 * sin(theta),
        disease = "PD"
      )
    )
  )

  counts <- data.table(
    pattern = c(
      "AD only",
      "HD only",
      "PD only",
      "AD+HD",
      "AD+PD",
      "HD+PD",
      "AD+HD+PD"
    ),
    n = c(
      get_n("AD only"),
      get_n("HD only"),
      get_n("PD only"),
      get_n("AD+HD"),
      get_n("AD+PD"),
      get_n("HD+PD"),
      get_n("AD+HD+PD")
    ),
    x = c(
      -1.25,
       1.25,
       0.00,
       0.00,
      -0.75,
       0.75,
       0.00
    ),
    y = c(
       0.85,
       0.85,
      -1.35,
       1.25,
      -0.35,
      -0.35,
       0.25
    )
  )

  # Evitar corte dos titulos longos no PNG e no relatorio HTML.
  titulo_curto <- paste(strwrap(title, width = 38), collapse = "\n")
  subtitulo_curto <- paste(strwrap(subtitle, width = 60), collapse = "\n")

  p <- ggplot() +

    geom_polygon(
      data = circle_data,
      aes(
        x = x,
        y = y,
        group = disease,
        fill = disease
      ),
      alpha = 0.28,
      color = NA
    ) +

    geom_path(
      data = circle_data,
      aes(
        x = x,
        y = y,
        group = disease,
        color = disease
      ),
      linewidth = 1.4
    ) +

    geom_text(
      data = counts,
      aes(
        x = x,
        y = y,
        label = n
      ),
      size = 7
    ) +

    annotate(
      "text",
      x = -1.75,
      y = 2.15,
      label = "AD",
      color = unname(
        disease_colors["AD"]
      ),
      size = 9,
      fontface = "bold"
    ) +

    annotate(
      "text",
      x = 1.75,
      y = 2.15,
      label = "HD",
      color = unname(
        disease_colors["HD"]
      ),
      size = 9,
      fontface = "bold"
    ) +

    annotate(
      "text",
      x = 0,
      y = -2.45,
      label = "PD",
      color = unname(
        disease_colors["PD"]
      ),
      size = 9,
      fontface = "bold"
    ) +

    scale_fill_manual(
      values = disease_colors
    ) +

    scale_color_manual(
      values = disease_colors
    ) +

    coord_fixed(
      xlim = c(
        -2.5,
        2.5
      ),
      ylim = c(
        -2.7,
        2.5
      ),
      clip = "off"
    ) +

    labs(
      title = titulo_curto,
      subtitle = subtitulo_curto
    ) +

    theme_void() +

    theme(
      legend.position = "none",

      plot.title = element_text(
        size = 17,
        face = "bold",
        hjust = 0.5,
        lineheight = 1.12,
        margin = margin(b = 7)
      ),

      plot.subtitle = element_text(
        size = 11,
        hjust = 0.5,
        lineheight = 1.15,
        margin = margin(b = 10)
      ),

      plot.title.position = "plot",
      plot.margin = margin(35, 65, 30, 65)
    )

  return(p)
}

# As sete regiões já estão calculadas. Nenhum teste é repetido.
regions <- read_table(file.path(core,"integration/venn_regions.tsv"))
get_venn <- function(id) {
  dt <- regions[venn==id, .(pattern,n_genes)]
  stopifnot(nrow(dt)==7L,!anyDuplicated(dt$pattern),
    setequal(dt$pattern,pattern_levels[pattern_levels!="None"]),
    all(is.finite(dt$n_genes)),all(dt$n_genes>=0),all(dt$n_genes==as.integer(dt$n_genes)))
  totals <- data.table(dataset=c("AD","HD","PD"),n_genes=vapply(c("AD","HD","PD"),
      function(x) sum(dt$n_genes[grepl(x,dt$pattern,fixed=TRUE)]),numeric(1)))
  list(regions=dt,totals=totals)
}
venn_common_primary <- get_venn("common_primary")
venn_common_sensitivity <- get_venn("common_sensitivity")
venn_article_like <- get_venn("article_like_nominal")
primary_pattern_summary <- read_table(file.path(core,"integration/primary_pattern_summary.tsv"))
stopifnot(nrow(primary_pattern_summary)==8L,
          setequal(primary_pattern_summary$primary_pattern,pattern_levels),
          !anyDuplicated(primary_pattern_summary$primary_pattern),
          all(is.finite(primary_pattern_summary$n_genes)),all(primary_pattern_summary$n_genes>=0))
n_common <- sum(primary_pattern_summary$n_genes)
stopifnot(n_common>0L)
stopifnot(all(venn_common_primary$regions$n_genes==primary_pattern_summary$n_genes[
  match(venn_common_primary$regions$pattern,primary_pattern_summary$primary_pattern)]))
hd_pd_pairwise <- read_table(file.path(core,"integration/hd_pd_pairwise_integration.tsv"))
correlation_summary <- read_table(file.path(core,"integration/log2FC_spearman_correlations.tsv"))
shared_hd_pd <- read_table(file.path(core,"integration/shared_primary_HD_PD.tsv"))
rho_hd_pd <- correlation_summary[pair=="HD-PD",spearman_rho]
n_hd_pd_pair <- correlation_summary[pair=="HD-PD",n_genes]
stopifnot(length(rho_hd_pd)==1L,length(n_hd_pd_pair)==1L,n_hd_pd_pair==nrow(hd_pd_pairwise),
          nrow(shared_hd_pd)==sum(hd_pd_pairwise$primary_class=="HD+PD",na.rm=TRUE))
# A tabela publicada é larga; recupera apenas as células significativas
# presentes originalmente em shared_long, sem recalcular enriquecimento.
read_shared_gsea <- function(database) {
  dt <- read_table(file.path(core,"integration",paste0("shared_GSEA_",database,".tsv")))
  cols <- c("ID","Description","n_sig_diseases","min_FDR","max_abs_NES")
  stopifnot(all(cols %in% names(dt)),nrow(dt)>0,!anyDuplicated(dt$ID))
  out <- rbindlist(lapply(c("AD","HD","PD"),function(ds) {
    nc <- paste0("NES_",ds); pc <- paste0("p.adjust_",ds)
    if (!nc %in% names(dt)) return(NULL)
    stopifnot(pc %in% names(dt))
    z <- copy(dt[is.finite(get(nc)) & is.finite(get(pc)) & get(pc)<alpha])
    if (!nrow(z)) return(NULL)
    z[, `:=`(dataset=ds, NES=get(nc))]
    z[, c(cols,"dataset","NES"),with=FALSE]
  }))
  stopifnot(nrow(out)>0,!anyDuplicated(out[,.(ID,Description,dataset)]))
  chk <- out[,.(actual=.N,expected=unique(n_sig_diseases)),by=.(ID,Description)]
  stopifnot(nrow(chk)==nrow(dt),all(chk$actual==chk$expected))
  setorder(out,ID,Description,dataset)
  list(long=out)
}
gsea_go <- read_shared_gsea("GO_BP")
gsea_kegg <- read_shared_gsea("KEGG")
primary_plot_dt <- primary_pattern_summary[
  primary_pattern != "None"
]

primary_plot_dt[
  ,
  primary_pattern := factor(
    primary_pattern,
    levels = pattern_levels[
      pattern_levels != "None"
    ]
  )
]

p_primary <- ggplot(
  primary_plot_dt,
  aes(
    x = primary_pattern,
    y = n_genes,
    fill = primary_pattern
  )
) +

  geom_col(
    width = 0.75
  ) +

  geom_text(
    aes(
      label = n_genes
    ),
    vjust = -0.35,
    size = 4
  ) +

  scale_fill_manual(
    values = pattern_colors,
    drop = FALSE
  ) +
  scale_x_discrete(labels=c("AD only"="Somente AD", "HD only"="Somente HD", "PD only"="Somente PD", "AD+HD"="AD + HD", "AD+PD"="AD + PD", "HD+PD"="HD + PD", "AD+HD+PD"="AD + HD + PD")) +

  labs(
    title = "Distribuição dos DEGs entre AD, HD e PD",
    subtitle = paste0(
      "Critério principal. Universo comum testável AD∩HD∩PD = ",
      format(
        n_common,
        big.mark = "."
      ),
      " genes"
    ),
    x = "Classificação de interseção",
    y = "Número de genes"
  ) +

  theme_classic(
    base_size = 12
  ) +

  theme(
    legend.position = "none",

    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    ),

    plot.title = element_text(
      face = "bold"
    )
  )

tcc_ggsave(
  file.path(
    plot_dir,
    "primary_deg_patterns.png"
  ),
  p_primary,
  width = 9,
  height = 6,
  dpi = 600,
  bg = "white"
)


# ==============================================================================
# 27. VENN — UNIVERSO COMUM / CRITÉRIO PRINCIPAL
# ==============================================================================

p_venn_common_primary <- create_venn_plot(
  venn_result = venn_common_primary,

  title = "DEGs no universo comum — critério principal",

  subtitle = paste0(
    "FDR < 0,05 e |log2FC| > 0,58. AD∩HD∩PD = ",
    format(
      n_common,
      big.mark = "."
    ),
    " genes"
  )
)

tcc_ggsave(
  file.path(
    plot_dir,
    "venn_common_primary_AD_HD_PD.png"
  ),
  p_venn_common_primary,
  width = 12.5,
  height = 9,
  dpi = 600,
  bg = "white"
)


# ==============================================================================
# 28. VENN — UNIVERSO COMUM / SENSIBILIDADE
# ==============================================================================

p_venn_common_sensitivity <- create_venn_plot(
  venn_result = venn_common_sensitivity,

  title = "DEGs no universo comum — critério estrito",

  subtitle = paste0(
    "FDR < 0,05 e |log2FC| > 1. AD∩HD∩PD = ",
    format(
      n_common,
      big.mark = "."
    ),
    " genes"
  )
)

tcc_ggsave(
  file.path(
    plot_dir,
    "venn_common_sensitivity_AD_HD_PD.png"
  ),
  p_venn_common_sensitivity,
  width = 12.5,
  height = 9,
  dpi = 600,
  bg = "white"
)


# ==============================================================================
# 29. VENN — COMPARAÇÃO NOMINAL "ARTICLE-LIKE"
# ==============================================================================

article_totals <- setNames(
  venn_article_like$totals$n_genes,
  venn_article_like$totals$dataset
)

p_venn_article_like <- create_venn_plot(
  venn_result = venn_article_like,

  title = "Interseção nominal — comparação com o artigo",

  subtitle = paste0(
    "p < 0,05 e |log2FC| > 1. Listas completas: AD = ",
    article_totals[["AD"]],
    ", HD = ",
    format(
      article_totals[["HD"]],
      big.mark = "."
    ),
    ", PD = ",
    format(
      article_totals[["PD"]],
      big.mark = "."
    )
  )
)

tcc_ggsave(
  file.path(
    plot_dir,
    "venn_article_like_nominal_AD_HD_PD.png"
  ),
  p_venn_article_like,
  width = 12.5,
  height = 9,
  dpi = 600,
  bg = "white"
)


# ==============================================================================
# 30. SCATTER — CONCORDÂNCIA DOS EFEITOS HD vs PD
#
# Agora usa o universo pareado HD∩PD.
# ==============================================================================

scatter_dt <- copy(
  hd_pd_pairwise
)

scatter_dt[
  ,
  primary_class := factor(
    primary_class,
    levels = c(
      "Not_DEG",
      "HD_only",
      "PD_only",
      "HD+PD"
    )
  )
]

p_hd_pd <- ggplot(
  scatter_dt,
  aes(
    x = log2FoldChange_HD,
    y = log2FoldChange_PD
  )
) +

  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "solid",
    linewidth = 0.45,
    color = "#7A7A7A"
  ) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +

  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +

  geom_point(
    aes(
      color = primary_class,
      alpha = primary_class
    ),
    size = 1.35
  ) +

  scale_color_manual(
    values = scatter_colors,
    labels = c(
      "Not_DEG" = "Não DEG",
      "HD_only" = "HD",
      "PD_only" = "PD",
      "HD+PD" = "HD+PD"
    )
  ) +

  scale_alpha_manual(
    values = scatter_alpha,
    guide = "none"
  ) +

  labs(
    title = "Concordância de efeito — HD vs PD",

    subtitle = paste0(
      "Universo pareado HD∩PD = ",
      format(
        n_hd_pd_pair,
        big.mark = "."
      ),
      " genes. ρ de Spearman = ",
      sprintf(
        "%.3f",
        rho_hd_pd
      ),
      "\nDEGs compartilhados = ",
      nrow(
        shared_hd_pd
      )
    ),

    x = "log2FC — HD",
    y = "log2FC — PD",
    color = "Classificação"
  ) +

  theme_classic(
    base_size = 12
  ) +

  theme(
    plot.title = element_text(
      face = "bold"
    )
  )

tcc_ggsave(
  file.path(
    plot_dir,
    "log2FC_HD_vs_PD_pairwise.png"
  ),
  p_hd_pd,
  width = 8.5,
  height = 6.8,
  dpi = 600,
  bg = "white"
)


# ==============================================================================
# 31. HEATMAP DE NES DOS TERMOS GSEA COMPARTILHADOS
# ==============================================================================

plot_shared_gsea <- function(
  gsea_result,
  database_name,
  top_n = 25
) {

  if (nrow(gsea_result$long) == 0) {
    message(
      database_name,
      ": nenhum termo GSEA significativo em pelo menos duas doenças."
    )

    return(
      invisible(NULL)
    )
  }

  ranking <- unique(
    gsea_result$long[
      ,
      .(
        ID,
        Description,
        n_sig_diseases,
        min_FDR,
        max_abs_NES
      )
    ]
  )

  setorder(
    ranking,
    -n_sig_diseases,
    min_FDR,
    -max_abs_NES
  )

  ranking <- head(
    ranking,
    top_n
  )

  ranking[
    ,
    plot_label := vapply(
      Description,
      function(label) paste(strwrap(label, width = 56), collapse = "\n"),
      character(1)
    )
  ]

  duplicated_labels <- (
    duplicated(
      ranking$plot_label
    ) |
      duplicated(
        ranking$plot_label,
        fromLast = TRUE
      )
  )

  ranking[
    duplicated_labels,
    plot_label := paste0(
      plot_label,
      " [",
      ID,
      "]"
    )
  ]

  plot_dt <- merge(
    gsea_result$long,
    ranking[
      ,
      .(
        ID,
        plot_label
      )
    ],
    by = "ID",
    all = FALSE
  )

  plot_dt[
    ,
    plot_label := factor(
      plot_label,
      levels = rev(
        ranking$plot_label
      )
    )
  ]

  p <- ggplot(
    plot_dt,
    aes(
      x = dataset,
      y = plot_label,
      fill = NES
    )
  ) +

    geom_tile(
      color = "white",
      linewidth = 0.5
    ) +

    geom_text(
      aes(
        label = sprintf(
          "%.2f",
          NES
        )
      ),
      size = 3
    ) +

    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      na.value = "grey95"
    ) +

    labs(
      title = paste0(
        "GSEA compartilhado — ",
        database_name
      ),
      subtitle = paste0(
        "Termos significativos (BH-FDR < ",
        "0,05",
        ") em pelo menos duas doenças"
      ),
      x = "Doença",
      y = "Termos enriquecidos",
      fill = "NES"
    ) +

    theme_classic(
      base_size = 11
    ) +

    theme(
      plot.title = element_text(
        face = "bold"
      ),

      axis.text.y = element_text(
        size = 10
      )
    )

  tcc_ggsave(
    file.path(
      plot_dir,
      paste0(
        "shared_GSEA_",
        database_name,
        ".png"
      )
    ),
    p,
    width = 12.5,
    height = max(
      7.5,
      0.52 *
        nrow(ranking) +
        2.5
    ),
    dpi = 600,
    bg = "white"
  )

  invisible(NULL)
}

plot_shared_gsea(
  gsea_go,
  "GO_BP"
)

plot_shared_gsea(
  gsea_kegg,
  "KEGG"
)


# Integração definitiva: GSE125583 como AD principal, ROSMAP como validação.
plot_dir <- file.path(final,"plots")
common_effects <- read_table(file.path(final,"tables/final_common_universe_effects_AD_HD_PD.tsv"))
validation_genes <- read_table(file.path(final,"ROSMAP_validation/ROSMAP_validation_transdiagnostic_AD_genes.tsv"))
stopifnot(nrow(common_effects)>0L,!anyDuplicated(common_effects$GeneID),
          nrow(validation_genes)>0L,!anyDuplicated(validation_genes$GeneID))
COLOR_AD <- disease_colors[["AD"]]; COLOR_HD <- disease_colors[["HD"]]; COLOR_PD <- disease_colors[["PD"]]
fmt_num <- function(
  x,
  digits = 4
) {

  if (length(x) == 0 || is.na(x)) {
    return("NA")
  }

  format(
    round(as.numeric(x), digits),
    nsmall = digits,
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}


safe_cor <- function(
  x,
  y,
  method = "spearman"
) {

  ok <- is.finite(x) & is.finite(y)

  if (sum(ok) < 3) {
    return(NA_real_)
  }

  suppressWarnings(
    cor(
      x[ok],
      y[ok],
      method = method
    )
  )
}


plot_pairwise_effects <- function(
  dt,
  x_col,
  y_col,
  x_primary_col,
  y_primary_col,
  x_name,
  y_name,
  x_color,
  y_color,
  output_file
) {

  plot_dt <- copy(dt)

  rho <- safe_cor(
    plot_dt[[x_col]],
    plot_dt[[y_col]],
    "spearman"
  )

  # Classificação visual:
  #   - genes não-primary em nenhum dataset ficam cinza;
  #   - genes primary exclusivos recebem a cor da respectiva doença;
  #   - genes primary compartilhados e concordantes ficam roxos;
  #   - compartilhados com direção oposta ficam vermelhos.
  plot_dt[
    ,
    plot_class := fifelse(
      get(x_primary_col) == TRUE &
        get(y_primary_col) == TRUE &
        sign(get(x_col)) == sign(get(y_col)),
      "Compartilhados na mesma direção",
      fifelse(
        get(x_primary_col) == TRUE &
          get(y_primary_col) == TRUE &
          sign(get(x_col)) != sign(get(y_col)),
        "Compartilhados em direções opostas",
        fifelse(
          get(x_primary_col) == TRUE,
          paste0(
            x_name,
            " — exclusivo"
          ),
          fifelse(
            get(y_primary_col) == TRUE,
            paste0(
              y_name,
              " — exclusivo"
            ),
            "Nenhuma doença"
          )
        )
      )
    )
  ]

  class_levels <- c(
    "Nenhuma doença",
    paste0(
      x_name,
      " — exclusivo"
    ),
    paste0(
      y_name,
      " — exclusivo"
    ),
    "Compartilhados na mesma direção",
    "Compartilhados em direções opostas"
  )

  plot_dt[
    ,
    plot_class := factor(
      plot_class,
      levels = class_levels
    )
  ]

  color_values <- c(
    "Nenhuma doença" = "#BDBDBD",
    setNames(
      x_color,
      paste0(
        x_name,
        " — exclusivo"
      )
    ),
    setNames(
      y_color,
      paste0(
        y_name,
        " — exclusivo"
      )
    ),
    "Compartilhados na mesma direção" = "#444444",
    "Compartilhados em direções opostas" = "#D73027"
  )

  alpha_values <- c(
    "Nenhuma doença" = 0.18,
    setNames(
      0.58,
      paste0(
        x_name,
        " — exclusivo"
      )
    ),
    setNames(
      0.58,
      paste0(
        y_name,
        " — exclusivo"
      )
    ),
    "Compartilhados na mesma direção" = 0.82,
    "Compartilhados em direções opostas" = 0.95
  )

  size_values <- c(
    "Nenhuma doença" = 0.75,
    setNames(
      1.05,
      paste0(
        x_name,
        " — exclusivo"
      )
    ),
    setNames(
      1.05,
      paste0(
        y_name,
        " — exclusivo"
      )
    ),
    "Compartilhados na mesma direção" = 1.45,
    "Compartilhados em direções opostas" = 1.70
  )

  p <- ggplot(
    plot_dt,
    aes(
      x = .data[[x_col]],
      y = .data[[y_col]]
    )
  ) +

    geom_hline(
      yintercept = 0,
      linewidth = 0.3,
      color = "black"
    ) +

    geom_vline(
      xintercept = 0,
      linewidth = 0.3,
      color = "black"
    ) +

    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = 2,
      linewidth = 0.55,
      color = "black"
    ) +

    geom_point(
      aes(
        color = plot_class,
        alpha = plot_class,
        size = plot_class
      )
    ) +

    scale_color_manual(
      values = color_values,
      drop = FALSE
    ) +

    scale_alpha_manual(
      values = alpha_values,
      drop = FALSE
    ) +

    scale_size_manual(
      values = size_values,
      drop = FALSE
    ) +

    guides(
      color = guide_legend(nrow=2, byrow=TRUE),
      alpha = "none",
      size = "none"
    ) +

    labs(
      title = paste0(
        x_name,
        " × ",
        y_name,
        " — efeitos no universo comum"
      ),
      subtitle = paste0(
        "ρ de Spearman = ",
        fmt_num(
          rho,
          3
        ),
        "\nCores: DEGs do critério principal"
      ),
      x = paste0(
        "log2FC — ",
        x_name
      ),
      y = paste0(
        "log2FC — ",
        y_name
      ),
      color = "Critério principal"
    ) +

    theme_bw(
      base_size = 12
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
        face = "bold"
      ),
      legend.position = "bottom",
      legend.text = element_text(size=9)
    )

  tcc_ggsave(
    output_file,
    p,
    width = 8.6,
    height = 7.8,
    dpi = 600,
    bg = "white"
  )
}

plot_pairwise_effects(
  common_effects,
  "log2FC_AD",
  "log2FC_HD",
  "primary_AD",
  "primary_HD",
  "AD",
  "HD",
  COLOR_AD,
  COLOR_HD,
  file.path(
    plot_dir,
    "log2FC_AD_vs_HD_common_universe.png"
  )
)

plot_pairwise_effects(
  common_effects,
  "log2FC_AD",
  "log2FC_PD",
  "primary_AD",
  "primary_PD",
  "AD",
  "PD",
  COLOR_AD,
  COLOR_PD,
  file.path(
    plot_dir,
    "log2FC_AD_vs_PD_common_universe.png"
  )
)

plot_pairwise_effects(
  common_effects,
  "log2FC_HD",
  "log2FC_PD",
  "primary_HD",
  "primary_PD",
  "HD",
  "PD",
  COLOR_HD,
  COLOR_PD,
  file.path(
    plot_dir,
    "log2FC_HD_vs_PD_common_universe.png"
  )
)

validation_plot_main_output <- file.path(
  plot_dir,
  "ROSMAP_validation_transdiagnostic_AD_main.png"
)

validation_plot_adjusted_output <- file.path(
  plot_dir,
  "ROSMAP_validation_transdiagnostic_AD_adjusted.png"
)


if (nrow(validation_genes) > 0) {

  validation_genes[
    ,
    validation_class_main := fifelse(
      primary_ROSMAP_main == TRUE &
        same_direction_AD_ROSMAP_main == TRUE,
      "Mesma direção + DEG principal no ROSMAP",
      fifelse(
        same_direction_AD_ROSMAP_main == TRUE,
        "Mesma direção",
        "Direção oposta"
      )
    )
  ]

  validation_genes[
    ,
    validation_class_adjusted := fifelse(
      primary_ROSMAP_adjusted == TRUE &
        same_direction_AD_ROSMAP_adjusted == TRUE,
      "Mesma direção + DEG principal no ROSMAP",
      fifelse(
        same_direction_AD_ROSMAP_adjusted == TRUE,
        "Mesma direção",
        "Direção oposta"
      )
    )
  ]


  p_val_main <- ggplot(
    validation_genes[
      is.finite(log2FC_AD) &
        is.finite(log2FC_ROSMAP_main)
    ],
    aes(
      x = log2FC_AD,
      y = log2FC_ROSMAP_main,
      color = validation_class_main
    )
  ) +
    geom_hline(
      yintercept = 0,
      linewidth = 0.3
    ) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.3
    ) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = 2
    ) +
    geom_point(
      alpha = 0.78,
      size = 2
    ) +
    scale_color_manual(
      values = c(
        "Direção oposta" = "#E76F51",
        "Mesma direção" = "#2A9D8F",
        "Mesma direção + DEG principal no ROSMAP" = "#457B9D"
      )
    ) +
    labs(
      title = "Validação ROSMAP da assinatura AD transdiagnóstica",
      subtitle = paste0(
        "ROSMAP principal\nGenes AD compartilhados com HD e/ou PD. ρ de Spearman = ",
        fmt_num(
          safe_cor(
            validation_genes$log2FC_AD,
            validation_genes$log2FC_ROSMAP_main,
            "spearman"
          ),
          3
        )
      ),
      x = "log2FC AD — GSE125583",
      y = "log2FC AD — ROSMAP principal",
      color = "Validação"
    ) +
    guides(color=guide_legend(nrow=2,byrow=TRUE)) +
    theme_bw(
      base_size = 12
    ) +
    theme(
      plot.background = element_rect(
        fill = "white",
        color = NA
      ),
      legend.position="bottom",
      legend.text=element_text(size=9)
    )

  tcc_ggsave(
    validation_plot_main_output,
    p_val_main,
    width = 8,
    height = 7.8,
    dpi = 600,
    bg = "white"
  )


  p_val_adjusted <- ggplot(
    validation_genes[
      is.finite(log2FC_AD) &
        is.finite(log2FC_ROSMAP_adjusted)
    ],
    aes(
      x = log2FC_AD,
      y = log2FC_ROSMAP_adjusted,
      color = validation_class_adjusted
    )
  ) +
    geom_hline(
      yintercept = 0,
      linewidth = 0.3
    ) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.3
    ) +
    geom_abline(
      slope = 1,
      intercept = 0,
      linetype = 2
    ) +
    geom_point(
      alpha = 0.78,
      size = 2
    ) +
    scale_color_manual(
      values = c(
        "Direção oposta" = "#E76F51",
        "Mesma direção" = "#2A9D8F",
        "Mesma direção + DEG principal no ROSMAP" = "#457B9D"
      )
    ) +
    labs(
      title = "Validação ROSMAP da assinatura AD transdiagnóstica",
      subtitle = paste0(
        "ROSMAP ajustado\nGenes AD compartilhados com HD e/ou PD. ρ de Spearman = ",
        fmt_num(
          safe_cor(
            validation_genes$log2FC_AD,
            validation_genes$log2FC_ROSMAP_adjusted,
            "spearman"
          ),
          3
        )
      ),
      x = "log2FC AD — GSE125583",
      y = "log2FC AD — ROSMAP ajustado",
      color = "Validação"
    ) +
    guides(color=guide_legend(nrow=2,byrow=TRUE)) +
    theme_bw(
      base_size = 12
    ) +
    theme(
      plot.background = element_rect(
        fill = "white",
        color = NA
      ),
      legend.position="bottom",
      legend.text=element_text(size=9)
    )

  tcc_ggsave(
    validation_plot_adjusted_output,
    p_val_adjusted,
    width = 8,
    height = 7.8,
    dpi = 600,
    bg = "white"
  )
}


# Estabilidade dos modelos de expressão e GSEA. Somente estatísticas descritivas do gráfico.
format_num <- fmt_num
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

model_comparison <- read_table(file.path(gse,"deseq2/GSE125583_main_vs_adjusted.tsv"))
valid_lfc_comparison <- model_comparison[!is.na(main_log2FoldChange) & !is.na(adjusted_log2FoldChange)]
rho_main_adjusted <- safe_cor(valid_lfc_comparison$main_log2FoldChange,valid_lfc_comparison$adjusted_log2FoldChange)
model_comparison_plot_file <- file.path(gse,"figures/deseq2/log2FC_main_vs_adjusted_GSE125583.png")
comparison_plot_data <- copy(
  valid_lfc_comparison
)

comparison_plot_data[
  ,
  plot_class := factor(
    primary_status,
    levels = c(
      "Neither",
      "Main_only",
      "Adjusted_only",
      "Both"
    )
  )
]

# Categoria de concordancia entre modelos: cores proprias,
# sem reutilizar a paleta fixa dos tipos celulares.
comparison_colors <- c(
  "Neither" = "#B4B2AD",
  "Main_only" = "#A56C1D",
  "Adjusted_only" = "#426F8C",
  "Both" = "#39836B"
)

p_model_comparison <- ggplot(
  comparison_plot_data,
  aes(
    x = main_log2FoldChange,
    y = adjusted_log2FoldChange,
    color = plot_class
  )
) +
  geom_point(
    alpha = 0.45,
    size = 1.2
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    color = "grey40",
    linewidth = 0.7
  ) +
  scale_color_manual(
    values = comparison_colors,
    labels=c("Neither"="Nenhum", "Main_only"="Somente principal", "Adjusted_only"="Somente ajustado", "Both"="Ambos")
  ) +
  labs(
    title = "Estabilidade do efeito de AD — GSE125583",
    subtitle = paste0(
      "Modelo principal versus ajustado. ρ de Spearman = ",
      format_num(
        rho_main_adjusted,
        digits = 3
      )
    ),
    x = "log2FC — modelo principal",
    y = "log2FC — ajustado por idade e sexo",
    color = "DEG principal"
  ) +
  plot_theme()

tcc_ggsave(
  filename = model_comparison_plot_file,
  plot = p_model_comparison,
  width = 8,
  height = 7,
  dpi = 600
)


stability <- read_table(file.path(ros,"deseq2/ROSMAP_model_stability_gene_level.tsv"))
spearman_all <- safe_cor(stability$log2FC_main,stability$log2FC_adjusted)
stability_plot_output <- file.path(ros,"figures/deseq2/log2FC_main_vs_adjusted_ROSMAP.png")
stability_plot <- ggplot(
  stability,
  aes(
    x = log2FC_main,
    y = log2FC_adjusted,
    color = primary_overlap_class
  )
) +
  geom_hline(
    yintercept = 0,
    linewidth = 0.3
  ) +
  geom_vline(
    xintercept = 0,
    linewidth = 0.3
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2
  ) +
  geom_point(
    alpha = 0.45,
    size = 1.5
  ) +
  scale_color_discrete(labels=c("Neither"="Nenhum", "Main_only"="Somente principal", "Adjusted_only"="Somente ajustado", "Shared_primary"="Ambos")) +
  labs(
    title = "ROSMAP — Estabilidade do efeito AD",
    subtitle = paste0(
      "log2FC principal versus ajustado. ρ de Spearman = ",
      fmt_num(spearman_all, 3)
    ),
    x = "log2FC — modelo principal",
    y = "log2FC — modelo ajustado",
    color = "Critério principal"
  ) +
  tcc_theme(base_size = 13)

tcc_ggsave(
  stability_plot_output,
  stability_plot,
  width = 9,
  height = 7,
  dpi = 600
)


gsea_comparison_terms <- read_table(file.path(ros,"enrichment/model_comparison/ROSMAP_functional_stability_terms.tsv"))
gsea_stability_plot_output <- file.path(ros,"figures/enrichment/GSEA_NES_main_vs_adjusted_ROSMAP.png")
save_empty_plot <- function(title, subtitle, output_file) {
  p <- ggplot() + annotate("text", x=0.5,y=0.5,label=subtitle,size=4.5) +
    xlim(0,1)+ylim(0,1)+labs(title=title)+theme_void()
  tcc_ggsave(output_file,p,width=9,height=6.5,dpi=600)
}
if (nrow(gsea_comparison_terms) == 0) {

  save_empty_plot(
    "ROSMAP — Estabilidade funcional da GSEA",
    "Nenhum termo significativo em GO:BP ou KEGG",
    gsea_stability_plot_output
  )

} else {

  plot_dt <- gsea_comparison_terms[
    is.finite(NES_main) &
      is.finite(NES_adjusted)
  ]

  if (nrow(plot_dt) == 0) {

    save_empty_plot(
      "ROSMAP — Estabilidade funcional da GSEA",
      "Não há termos com NES disponível nos dois modelos",
      gsea_stability_plot_output
    )

  } else {

    plot_dt[
      ,
      significance_class := fifelse(
        significant_main &
          significant_adjusted,
        "Significativo em ambos",
        fifelse(
          significant_main,
          "Somente principal",
          "Somente ajustado"
        )
      )
    ]

    p <- ggplot(
      plot_dt,
      aes(
        x = NES_main,
        y = NES_adjusted,
        color = significance_class,
        shape = database
      )
    ) +
      geom_hline(
        yintercept = 0,
        linewidth = 0.3
      ) +
      geom_vline(
        xintercept = 0,
        linewidth = 0.3
      ) +
      geom_abline(
        slope = 1,
        intercept = 0,
        linetype = 2
      ) +
      geom_point(
        alpha = 0.75,
        size = 2.4
      ) +
      labs(
        title = "ROSMAP — Estabilidade funcional da GSEA",
        subtitle = "Termos significativos em pelo menos um modelo",
        x = "NES — modelo principal",
        y = "NES — modelo ajustado",
        color = "Significância",
        shape = "Base"
      ) +
      tcc_theme(base_size = 12)

    tcc_ggsave(
      gsea_stability_plot_output,
      p,
      width = 10,
      height = 8,
      dpi = 600
    )
  }
}


expected_png <- c(
 file.path(core,"figures/integration",paste0(c("primary_deg_patterns","venn_common_primary_AD_HD_PD","venn_common_sensitivity_AD_HD_PD","venn_article_like_nominal_AD_HD_PD","log2FC_HD_vs_PD_pairwise","shared_GSEA_GO_BP","shared_GSEA_KEGG"),".png")),
 file.path(final,"plots",paste0(c("log2FC_AD_vs_HD_common_universe","log2FC_AD_vs_PD_common_universe","log2FC_HD_vs_PD_common_universe","ROSMAP_validation_transdiagnostic_AD_main","ROSMAP_validation_transdiagnostic_AD_adjusted"),".png")),
 model_comparison_plot_file,stability_plot_output,gsea_stability_plot_output)
stopifnot(length(expected_png)==15L,setequal(paths,c(expected_png,sub("[.]png$",".pdf",expected_png))))
stopifnot(identical(unname(md5_before),unname(tools::md5sum(inputs))))
cat("PASS: insumos de integração e estabilidade preservados (MD5).\n")
stopifnot(length(paths) == 30L, !anyDuplicated(paths),
          all(file.exists(file.path(stage, paths))),
          all(file.info(file.path(stage, paths))$size > 100))
fwrite(data.table(path = paths), file.path(stage, "manifest.tsv"), sep = "\t")
cat("PASS: 15 pares PNG/PDF produzidos em", stage, "\n")
if (publish) {
  # Exige que os 30 arquivos originais existam e salva todos antes da substituição.
  stopifnot(all(file.exists(paths)), all(file.info(paths)$size > 100))
  backup <- tempfile("phase01_integration_", tmpdir = "backups")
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
  cat("PASS: somente os 30 arquivos publicados. Backup:", backup, "\n")
} else {
  cat("Nenhuma figura oficial modificada. Use --publish para aplicar após conferir.\n")
}
