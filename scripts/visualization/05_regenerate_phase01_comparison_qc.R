# Regeneração independente das comparações AD e figuras QC com insumos armazenados.
# Não executa DESeq2, VST, PCA, ORA ou GSEA. Somente leitura e visualização.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source("scripts/visualization/00_plot_style.R", encoding="UTF-8")
source("scripts/visualization/01_export_publication.R", encoding="UTF-8")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==0L || identical(args, "--publish"))
publish <- identical(args, "--publish")
root <- Sys.getenv("TCC_PHASE01_STAGE_ROOT", unset = "logs/workflow/figure_review")
dir.create(root, recursive=TRUE, showWarnings=FALSE)
stage <- tempfile("phase01_comparison_qc_", tmpdir=root)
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
tcc_ggsave <- function(filename, plot, width, height, dpi=600) {
  stopifnot(!filename %in% paths, grepl("[.]png$",filename))
  paths <<- c(paths, filename, sub("[.]png$", ".pdf", filename))
  tcc_export_png_pdf(file.path(stage, filename), plot, width, height, dpi)
}
gse <- "results/phase01/GSE125583"
ros <- "results/phase01/ROSMAP"
# Reprodutibilidade do deslocamento meramente gráfico dos pontos QC.
set.seed(1234L)


DATASET_COLORS <- PLOT_PALETTES$AD_cohort[c("GSE53697", "GSE125583")]

# Paleta para o scatter de concordância dos efeitos.
# O critério usado aqui é o nominal comparativo (article-like):
# p < 0,05 e |log2FC| > 1.
EFFECT_CLASS_COLORS <- c(
  "Nenhum" = "#B7B7B7",
  "GSE53697" = PLOT_PALETTES$AD_cohort[["GSE53697"]],
  "GSE125583" = PLOT_PALETTES$AD_cohort[["GSE125583"]],
  "Ambos" = "#486F6F")

format_int <- function(x) {

  format(
    x,
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}


format_num <- function(
  x,
  digits = 3
) {

  format(
    round(
      x,
      digits
    ),
    big.mark = ".",
    decimal.mark = ",",
    scientific = FALSE,
    trim = TRUE
  )
}


comparison_theme <- function() {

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
fmt_num <- function(
  x,
  digits = 4
) {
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


qc_theme <- function() {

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


plot_dir <- file.path(gse,"figures/comparison_AD")
characteristics <- read_table(file.path(gse,"comparison_AD/AD_dataset_characteristics.tsv"))
deg_comparison <- read_table(file.path(gse,"comparison_AD/AD_DEG_comparison.tsv"))
common_comparison <- read_table(file.path(gse,"comparison_AD/AD_old_vs_new_common_genes.tsv"))
stopifnot(nrow(characteristics)==2L,nrow(deg_comparison)==2L,
          setequal(characteristics$dataset,c("GSE53697","GSE125583")),
          setequal(deg_comparison$dataset,c("GSE53697","GSE125583")))
SENSITIVITY_LFC <- 1
valid_effects <- common_comparison[
  !is.na(
    old_log2FC
  ) &
    !is.na(
      new_log2FC
    ) &
    is.finite(
      old_log2FC
    ) &
    is.finite(
      new_log2FC
    )
]

rho_old_new <- if (
  nrow(
    valid_effects
  ) >= 3
) {

  suppressWarnings(
    cor(
      valid_effects$old_log2FC,
      valid_effects$new_log2FC,
      method = "spearman"
    )
  )

} else {

  NA_real_
}
plot_samples_dt <- melt(
  characteristics[
    ,
    .(
      dataset,
      AD = n_AD,
      Control = n_Control
    )
  ],
  id.vars = "dataset",
  variable.name = "group",
  value.name = "n"
)

p_samples <- ggplot(
  plot_samples_dt,
  aes(
    x = dataset,
    y = n,
    fill = group
  )
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65
  ) +
  geom_text(
    aes(label = n),
    position = position_dodge(width = 0.75),
    vjust = -0.35,
    size = 4
  ) +
  scale_fill_manual(
    values = c(
      "Control" = tcc_group_colors("AD")[["Control"]],
      "AD" = tcc_group_colors("AD")[["AD"]]
    ), labels = c(Control="Controle", AD="AD")
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    title = "Tamanho amostral das coortes de AD",
    subtitle = "GSE53697 original versus GSE125583 candidato",
    x = "Coorte de Alzheimer",
    y = "Número de amostras",
    fill = "Grupo"
  ) +
  comparison_theme()

tcc_ggsave(
  filename = file.path(
    plot_dir,
    "AD_dataset_sample_size.png"
  ),
  plot = p_samples,
  width = 7,
  height = 5,
  dpi = 600
)


# ==============================================================================
# 18. GRÁFICO — GENES TESTÁVEIS
# ==============================================================================
#
# Mantemos uma convenção visual consistente:
#
#   GSE53697  -> turquesa
#   GSE125583 -> laranja
#
# Isso permite que o leitor reconheça imediatamente cada dataset nos gráficos
# subsequentes.

p_testable <- ggplot(
  characteristics,
  aes(
    x = dataset,
    y = n_testable_genes,
    fill = dataset
  )
) +
  geom_col(
    width = 0.65
  ) +
  geom_text(
    aes(
      label = format_int(
        n_testable_genes
      )
    ),
    vjust = -0.4,
    size = 4
  ) +
  scale_fill_manual(
    values = DATASET_COLORS,
    guide = "none"
  ) +
  scale_y_continuous(
    labels = scales::label_number(
      big.mark = ".",
      decimal.mark = ","
    ),
    expand = expansion(
      mult = c(
        0,
        0.12
      )
    )
  ) +
  labs(
    title = "Universo testável das coortes de AD",
    subtitle = "Genes retidos após o pré-filtro para expressão diferencial",
    x = "Coorte de Alzheimer",
    y = "Genes testáveis"
  ) +
  comparison_theme()

tcc_ggsave(
  filename = file.path(
    plot_dir,
    "AD_dataset_testable_genes.png"
  ),
  plot = p_testable,
  width = 7,
  height = 5,
  dpi = 600
)


# ==============================================================================
# 19. GRÁFICO — CONTAGEM DE DEGs
# ==============================================================================
#
# Os três critérios são mostrados lado a lado:
#
#   Primary:
#     FDR < 0,05 e |log2FC| > 0,58
#
#   Sensitivity:
#     FDR < 0,05 e |log2FC| > 1
#
#   Article_like:
#     p < 0,05 e |log2FC| > 1
#
# A mesma paleta é usada para os dois datasets em todos os gráficos.

deg_plot_dt <- melt(
  deg_comparison[
    ,
    .(
      dataset,
      Primary = n_primary,
      Sensitivity = n_sensitivity,
      Article_like = n_article_like
    )
  ],
  id.vars = "dataset",
  variable.name = "criterion",
  value.name = "n_genes"
)

deg_plot_dt[
  ,
  criterion := factor(
    criterion,
    levels = c(
      "Primary",
      "Sensitivity",
      "Article_like"
    )
  )
]

p_deg <- ggplot(
  deg_plot_dt,
  aes(
    x = criterion,
    y = n_genes,
    fill = dataset
  )
) +
  geom_col(
    position = position_dodge(
      width = 0.8
    ),
    width = 0.7
  ) +
  geom_text(
    aes(
      label = format_int(
        n_genes
      )
    ),
    position = position_dodge(
      width = 0.8
    ),
    vjust = -0.35,
    size = 3.6
  ) +
  scale_fill_manual(
    values = DATASET_COLORS
  ) +
  scale_y_continuous(
    labels = scales::label_number(
      big.mark = ".",
      decimal.mark = ","
    ),
    expand = expansion(
      mult = c(
        0,
        0.12
      )
    )
  ) +
  labs(
    title = "Expressão diferencial nas duas coortes de AD",
    subtitle = "Mesmos limiares aplicados aos dois resultados DESeq2",
    x = "Critério de expressão diferencial",
    y = "Número de genes",
    fill = "Coorte"
  ) +
  scale_x_discrete(labels=c(Primary="Principal", Sensitivity="Sensibilidade", Article_like="Comparativo nominal")) +
  comparison_theme()

tcc_ggsave(
  filename = file.path(
    plot_dir,
    "AD_dataset_DEG_counts.png"
  ),
  plot = p_deg,
  width = 8,
  height = 5.5,
  dpi = 600
)


# ==============================================================================
# 20. GRÁFICO — CORRELAÇÃO DOS EFEITOS
# ==============================================================================
#
# Cada ponto representa um gene testável em ambos os datasets.
#
# Para evitar um scatter visualmente dominado por milhares de pontos cinza,
# classificamos os genes segundo o critério nominal comparativo:
#
#   p < 0,05 e |log2FC| > 1
#
# Classes:
#
#   Nenhum     -> não satisfaz o critério em nenhum dataset
#   GSE53697   -> satisfaz apenas no dataset original
#   GSE125583  -> satisfaz apenas no dataset candidato
#   Ambos      -> satisfaz nos dois datasets
#
# Essa escolha é deliberada:
#
#   - o GSE53697 não possui DEGs pelo critério principal;
#   - o critério nominal comparativo permite visualizar os genes com maior
#     evidência/effect size em ambos os estudos;
#   - ele NÃO substitui o critério principal baseado em FDR.
#
# A linha diagonal y = x é apenas uma referência visual de perfeita concordância,
# e NÃO representa uma regressão.
# ==============================================================================

valid_effects[
  ,
  comparison_class := fcase(
    old_article_like &
      new_article_like,
    "Ambos",

    old_article_like,
    "GSE53697",

    new_article_like,
    "GSE125583",

    default = "Nenhum"
  )
]

valid_effects[
  ,
  comparison_class := factor(
    comparison_class,
    levels = c(
      "Nenhum",
      "GSE53697",
      "GSE125583",
      "Ambos"
    )
  )
]

effect_class_counts <- valid_effects[
  ,
  .N,
  by = comparison_class
]

p_effect <- ggplot(
  valid_effects,
  aes(
    x = old_log2FC,
    y = new_log2FC,
    color = comparison_class
  )
) +
  geom_point(
    alpha = 0.45,
    size = 1.15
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
    color = "grey35",
    linewidth = 0.65
  ) +
  scale_color_manual(
    values = EFFECT_CLASS_COLORS,
    drop = FALSE
  ) +
  labs(
    title = "Efeito de AD — GSE53697 vs GSE125583",
    subtitle = paste0(
      "Genes testáveis em ambas as coortes | rho de Spearman = ",
      format_num(
        rho_old_new,
        digits = 3
      )
    ),
    x = "log2FC — GSE53697",
    y = "log2FC — GSE125583",
    color = paste0(
      "Critério nominal\np < 0,05 e |log2FC| > ",
      SENSITIVITY_LFC
    )
  ) +
  comparison_theme()

tcc_ggsave(
  filename = file.path(
    plot_dir,
    "AD_old_vs_new_log2FC.png"
  ),
  plot = p_effect,
  width = 8.5,
  height = 7,
  dpi = 600
)


plot_dir <- file.path(ros,"figures/comparison_GSE125583")
common_main <- read_table(file.path(ros,"comparison_GSE125583/gene_level/GSE125583_ROSMAP_common_gene_effects.tsv"))
common_rosmap_adjusted <- read_table(file.path(ros,"comparison_GSE125583/gene_level/GSE125583_ROSMAP_adjusted_common_gene_effects.tsv"))
rho_main <- safe_cor(common_main$log2FC_GSE125583,common_main$log2FC_ROSMAP)
rho_gse_vs_rosmap_adjusted <- safe_cor(common_rosmap_adjusted$log2FC_GSE125583,common_rosmap_adjusted$log2FC_ROSMAP_adjusted)
functional_summary <- read_table(file.path(ros,"comparison_GSE125583/functional/AD_candidate_GSEA_concordance_summary.tsv"))
functional_terms <- read_table(file.path(ros,"comparison_GSE125583/functional/AD_candidate_GSEA_term_level.tsv"))
gene_scatter_main_output <- file.path(
  plot_dir,
  "log2FC_GSE125583_vs_ROSMAP_main.png"
)

gene_scatter_adjusted_output <- file.path(
  plot_dir,
  "log2FC_GSE125583_vs_ROSMAP_adjusted.png"
)


plot_main_dt <- copy(
  common_main
)

plot_main_dt[
  ,
  plot_class := factor(
    primary_overlap_class,
    levels = c(
      "Neither",
      "GSE125583_only",
      "ROSMAP_only",
      "Shared_primary"
    )
  )
]

p_main <- ggplot(
  plot_main_dt,
  aes(
    x = log2FC_GSE125583,
    y = log2FC_ROSMAP,
    color = plot_class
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
    size = 1.4
  ) +
  labs(
    title = "Alzheimer — concordância dos efeitos",
    subtitle = paste0(
      "GSE125583 principal versus ROSMAP principal | rho de Spearman = ",
      fmt_num(rho_main, 3)
    ),
    x = "log2FC — GSE125583",
    y = "log2FC — ROSMAP",
    color = "DEG principal"
  ) +
  scale_color_manual(values = c(
    Neither = "#8A8A8A", GSE125583_only = "#532380",
    ROSMAP_only = "#C3A3DF", ROSMAP_adjusted_only = "#C3A3DF",
    Shared_primary = "#2B645B"
  ), labels = c(Neither="Nenhuma coorte", GSE125583_only="Somente GSE125583", ROSMAP_only="Somente ROSMAP", ROSMAP_adjusted_only="Somente ROSMAP ajustado", Shared_primary="Compartilhados")) +
  theme_bw(
    base_size = 12
  )

tcc_ggsave(
  gene_scatter_main_output,
  p_main,
  width = 10,
  height = 8,
  dpi = 600
)


plot_adjusted_dt <- copy(
  common_rosmap_adjusted
)

plot_adjusted_dt[
  ,
  plot_class := factor(
    fifelse(
      DEG_GSE125583 &
        DEG_ROSMAP_adjusted,
      "Shared_primary",
      fifelse(
        DEG_GSE125583 &
          !DEG_ROSMAP_adjusted,
        "GSE125583_only",
        fifelse(
          !DEG_GSE125583 &
            DEG_ROSMAP_adjusted,
          "ROSMAP_adjusted_only",
          "Neither"
        )
      )
    ),
    levels = c(
      "Neither",
      "GSE125583_only",
      "ROSMAP_adjusted_only",
      "Shared_primary"
    )
  )
]

p_adjusted <- ggplot(
  plot_adjusted_dt,
  aes(
    x = log2FC_GSE125583,
    y = log2FC_ROSMAP_adjusted,
    color = plot_class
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
    size = 1.4
  ) +
  labs(
    title = "Alzheimer — concordância dos efeitos",
    subtitle = paste0(
      "GSE125583 principal versus ROSMAP ajustado | rho de Spearman = ",
      fmt_num(
        rho_gse_vs_rosmap_adjusted,
        3
      )
    ),
    x = "log2FC — GSE125583",
    y = "log2FC — ROSMAP ajustado",
    color = "DEG principal"
  ) +
  scale_color_manual(values = c(
    Neither = "#8A8A8A", GSE125583_only = "#532380",
    ROSMAP_only = "#C3A3DF", ROSMAP_adjusted_only = "#C3A3DF",
    Shared_primary = "#2B645B"
  ), labels = c(Neither="Nenhuma coorte", GSE125583_only="Somente GSE125583", ROSMAP_only="Somente ROSMAP", ROSMAP_adjusted_only="Somente ROSMAP ajustado", Shared_primary="Compartilhados")) +
  theme_bw(
    base_size = 12
  )

tcc_ggsave(
  gene_scatter_adjusted_output,
  p_adjusted,
  width = 10,
  height = 8,
  dpi = 600
)
make_gsea_scatter <- function(
  terms_dt,
  comparison_name,
  database_name,
  output_file
) {

  dt <- terms_dt[
    comparison ==
      comparison_name &
      database ==
      database_name
  ]

  if (nrow(dt) == 0) {
    return(
      invisible(NULL)
    )
  }

  dt[
    ,
    significance_class := factor(
      fifelse(
        significant_x &
          significant_y,
        "Significativo em ambos",
        fifelse(
          significant_x,
          "Somente GSE125583",
          "Somente ROSMAP"
        )
      ),
      levels = c(
        "Somente GSE125583",
        "Somente ROSMAP",
        "Significativo em ambos"
      )
    )
  ]

  p <- ggplot(
    dt[
      is.finite(NES_x) &
        is.finite(NES_y)
    ],
    aes(
      x = NES_x,
      y = NES_y,
      color = significance_class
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
      alpha = 0.7,
      size = 2
    ) +
    labs(
      title = paste0(
        "Alzheimer — concordância funcional | ",
        if (database_name=="GO_BP") "GO:BP" else database_name
      ),
      subtitle = gsub("adjusted", "ajustado", gsub("main", "principal", gsub(" vs ", " versus ", gsub("_", " ", comparison_name)))),
      x = "NES — GSE125583",
      y = "NES — ROSMAP",
      color = "Significância"
    ) +
    tcc_theme(base_size = 12)

  tcc_ggsave(
    output_file,
    p,
    width = 10,
    height = 8,
    dpi = 600
  )
}


for (comparison_name in unique(
  functional_summary$comparison
)) {

  for (database_name in c(
    "GO_BP",
    "KEGG"
  )) {

    output_file <- file.path(
      plot_dir,
      paste0(
        "GSEA_NES_",
        comparison_name,
        "_",
        database_name,
        ".png"
      )
    )

    make_gsea_scatter(
      functional_terms,
      comparison_name,
      database_name,
      output_file
    )
  }
}


GROUP_COLORS <- tcc_group_colors("AD")
plot_dir <- file.path(gse,"figures/qc")
library_size_plot_file <- file.path(plot_dir,"library_size_GSE125583.png")
detected_genes_plot_file <- file.path(plot_dir,"detected_genes_GSE125583.png")
sample_qc <- read_table(file.path(gse,"qc/sample_qc_summary.tsv"))
p_library <- ggplot(
  sample_qc,
  aes(
    x = group,
    y = library_size,
    fill = group
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.75,
    width = 0.6
  ) +
  geom_jitter(
    width = 0.18,
    alpha = 0.45,
    size = 1.4
  ) +
  scale_fill_manual(
    values = GROUP_COLORS
  ) +
  scale_y_log10(
    labels = scales::label_number(
      big.mark = ".",
      decimal.mark = ","
    )
  ) +
  labs(
    title = "Tamanho da biblioteca — GSE125583",
    subtitle = "Contagens brutas antes do pré-filtro",
    x = "Grupo",
    y = "Tamanho da biblioteca (escala log10)",
    fill = "Grupo"
  ) +
  scale_x_discrete(labels=c(Control="Controle", AD="AD")) +
  qc_theme() +
  theme(
    legend.position = "none"
  )

tcc_ggsave(
  filename = library_size_plot_file,
  plot = p_library,
  width = 7,
  height = 5,
  dpi = 600
)


# ==============================================================================
# 21. GRÁFICO — GENES DETECTADOS POR AMOSTRA
# ==============================================================================

p_detected <- ggplot(
  sample_qc,
  aes(
    x = group,
    y = detected_genes,
    fill = group
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.75,
    width = 0.6
  ) +
  geom_jitter(
    width = 0.18,
    alpha = 0.45,
    size = 1.4
  ) +
  scale_fill_manual(
    values = GROUP_COLORS
  ) +
  scale_y_continuous(
    labels = scales::label_number(
      big.mark = ".",
      decimal.mark = ","
    )
  ) +
  labs(
    title = "Genes detectados por amostra — GSE125583",
    subtitle = "Gene detectado: contagem maior que zero",
    x = "Grupo",
    y = "Número de genes detectados",
    fill = "Grupo"
  ) +
  scale_x_discrete(labels=c(Control="Controle", AD="AD")) +
  qc_theme() +
  theme(
    legend.position = "none"
  )

tcc_ggsave(
  filename = detected_genes_plot_file,
  plot = p_detected,
  width = 7,
  height = 5,
  dpi = 600
)


plot_dir <- file.path(ros,"figures/qc")
library_size_plot_output <- file.path(plot_dir,"library_size_by_group_ROSMAP.png")
detected_genes_plot_output <- file.path(plot_dir,"detected_genes_by_group_ROSMAP.png")
pca_group_plot_output <- file.path(plot_dir,"PCA_ROSMAP_group.png")
pca_batch_plot_output <- file.path(plot_dir,"PCA_ROSMAP_sequencingBatch.png")
sample_qc <- read_table(file.path(ros,"qc/sample_qc_ROSMAP.tsv"))
pca_scores <- read_table(file.path(ros,"qc/pca_scores_ROSMAP.tsv"))
pca_variance <- read_table(file.path(ros,"qc/pca_variance_ROSMAP.tsv"))
variance_explained <- pca_variance$percent_variance[match(c("PC1","PC2"),pca_variance$component)]
stopifnot(all(is.finite(variance_explained)))
# O número de genes é obtido a partir da matriz VST existente, sem refazer VST/PCA.
vst_path <- file.path(ros,"qc/vst_ROSMAP_filtered.rds")
stopifnot(file.exists(vst_path))
inputs <- c(inputs,vst_path); md5_before <- c(md5_before,tools::md5sum(vst_path))
vst_matrix <- readRDS(vst_path)
stopifnot(length(dim(vst_matrix))==2L,nrow(vst_matrix)>0)
n_top_actual <- min(500L,nrow(vst_matrix)); rm(vst_matrix)
library_size_plot <- ggplot(
  sample_qc,
  aes(
    x = group,
    y = library_size_before_filter,
    fill = group
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.5
  ) +
  geom_jitter(
    width = 0.15,
    height = 0,
    alpha = 0.6,
    size = 1.8
  ) +
  scale_fill_manual(values = tcc_group_colors("AD")) +
  scale_x_discrete(labels=c(Control="Controle", AD="AD")) +
  labs(
    title = "ROSMAP — Tamanho da biblioteca por grupo",
    subtitle = "Contagens brutas harmonizadas antes do filtro de baixa expressão",
    x = NULL,
    y = "Tamanho da biblioteca"
  ) +
  tcc_theme(base_size = 13) +
  theme(
    legend.position = "none"
  )

tcc_ggsave(
  filename = library_size_plot_output,
  plot = library_size_plot,
  width = 9,
  height = 6.5,
  dpi = 600
)


# ==============================================================================
# 20. PLOTS — GENES DETECTADOS
# ==============================================================================

detected_genes_plot <- ggplot(
  sample_qc,
  aes(
    x = group,
    y = detected_genes_gt0_before,
    fill = group
  )
) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 0.5
  ) +
  geom_jitter(
    width = 0.15,
    height = 0,
    alpha = 0.6,
    size = 1.8
  ) +
  scale_fill_manual(values = tcc_group_colors("AD")) +
  scale_x_discrete(labels=c(Control="Controle", AD="AD")) +
  labs(
    title = "ROSMAP — Genes detectados por grupo",
    subtitle = "Número de GeneIDs com contagem maior que zero antes da filtragem",
    x = NULL,
    y = "GeneIDs detectados"
  ) +
  tcc_theme(base_size = 13) +
  theme(
    legend.position = "none"
  )

tcc_ggsave(
  filename = detected_genes_plot_output,
  plot = detected_genes_plot,
  width = 9,
  height = 6.5,
  dpi = 600
)


# ==============================================================================
# 21. PLOT PCA — GROUP
# ==============================================================================

pc1_label <- paste0(
  "PC1 (",
  fmt_num(
    variance_explained[1],
    2
  ),
  "%)"
)

pc2_label <- paste0(
  "PC2 (",
  fmt_num(
    variance_explained[2],
    2
  ),
  "%)"
)

pca_group_plot <- ggplot(
  pca_scores,
  aes(
    x = PC1,
    y = PC2,
    color = group
  )
) +
  geom_point(
    size = 2.7,
    alpha = 0.8
  ) +
  labs(
    title = "ROSMAP — PCA por diagnóstico",
    subtitle = paste0(
      "VST sem informação dos grupos | ",
      n_top_actual,
      " genes de maior variância"
    ),
    x = pc1_label,
    y = pc2_label,
    color = "Grupo"
  ) +
  scale_color_manual(values = tcc_group_colors("AD"), labels=c(Control="Controle", AD="AD")) +
  tcc_theme(base_size = 13)

tcc_ggsave(
  filename = pca_group_plot_output,
  plot = pca_group_plot,
  width = 9,
  height = 7,
  dpi = 600
)


# ==============================================================================
# 22. PLOT PCA — sequencingBatch
# ==============================================================================


# Cor por lote independente das cores das doencas.
rosmap_batch_levels <- sort(unique(as.character(pca_scores$sequencingBatch)))
rosmap_batch_levels <- rosmap_batch_levels[!is.na(rosmap_batch_levels)]
rosmap_batch_colors <- stats::setNames(
  grDevices::hcl.colors(length(rosmap_batch_levels), palette = "Dark 3"),
  rosmap_batch_levels
)

pca_batch_plot <- ggplot(
  pca_scores,
  aes(
    x = PC1,
    y = PC2,
    color = sequencingBatch
  )
) +
  geom_point(
    size = 2.7,
    alpha = 0.8
  ) +
  labs(
    title = "ROSMAP — PCA por lote de sequenciamento",
    subtitle = paste0(
      "VST sem informação dos grupos | ",
      n_top_actual,
      " genes de maior variância"
    ),
    x = pc1_label,
    y = pc2_label,
    color = "Lote de sequenciamento"
  ) +
  scale_color_manual(values = rosmap_batch_colors) +
  tcc_theme(base_size = 13)

tcc_ggsave(
  filename = pca_batch_plot_output,
  plot = pca_batch_plot,
  width = 9,
  height = 7,
  dpi = 600
)


expected_png <- c(
 file.path(gse,"figures/comparison_AD",paste0(c("AD_dataset_sample_size","AD_dataset_testable_genes","AD_dataset_DEG_counts","AD_old_vs_new_log2FC"),".png")),
 file.path(ros,"figures/comparison_GSE125583",paste0(c("log2FC_GSE125583_vs_ROSMAP_main","log2FC_GSE125583_vs_ROSMAP_adjusted", as.vector(outer(c("GSEA_NES_GSE125583_adjusted_vs_ROSMAP_adjusted","GSEA_NES_GSE125583_main_vs_ROSMAP_adjusted","GSEA_NES_GSE125583_main_vs_ROSMAP_main"),c("GO_BP","KEGG"),paste,sep="_"))),".png")),
 file.path(gse,"figures/qc",c("library_size_GSE125583.png","detected_genes_GSE125583.png")),
 file.path(ros,"figures/qc",c("library_size_by_group_ROSMAP.png","detected_genes_by_group_ROSMAP.png","PCA_ROSMAP_group.png","PCA_ROSMAP_sequencingBatch.png")))
stopifnot(length(expected_png)==18L, setequal(paths,c(expected_png,sub("[.]png$",".pdf",expected_png))))
stopifnot(identical(unname(md5_before),unname(tools::md5sum(inputs))))
cat("PASS: insumos de comparação e QC preservados (MD5).\n")


stopifnot(length(paths) == 36L, !anyDuplicated(paths),
          all(file.exists(file.path(stage, paths))),
          all(file.info(file.path(stage, paths))$size > 100))
fwrite(data.table(path = paths), file.path(stage, "manifest.tsv"), sep = "\t")
cat("PASS: 18 pares PNG/PDF produzidos em", stage, "\n")
if (publish) {
  # Exige que os 36 arquivos originais existam e salva todos antes da substituição.
  stopifnot(all(file.exists(paths)), all(file.info(paths)$size > 100))
  backup <- tempfile("phase01_comparison_qc_", tmpdir = "backups")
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
  cat("PASS: somente os 36 arquivos publicados. Backup:", backup, "\n")
} else {
  cat("Nenhuma figura oficial modificada. Use --publish para aplicar após conferir.\n")
}
