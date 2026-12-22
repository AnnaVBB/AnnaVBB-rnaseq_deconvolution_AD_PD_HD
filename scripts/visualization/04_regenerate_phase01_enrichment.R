# Regenerador das figuras de enriquecimento da Fase 01, sem refazer ORA/GSEA.
# Usa blocos de visualização dos scripts 06 das três fases, com rótulos,
# legendas, tratamento de resultados vazios e exportação revisados. Não ajusta modelos.
# Sem argumentos: gera em staging. --publish: publica após backup e validação.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(grid)})
source("scripts/visualization/00_plot_style.R", encoding="UTF-8")
source("scripts/visualization/01_export_publication.R", encoding="UTF-8")
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==0L || identical(args, "--publish"))
publish <- identical(args, "--publish")
root <- Sys.getenv("TCC_PHASE01_STAGE_ROOT", unset = "logs/workflow/figure_review")
dir.create(root, recursive=TRUE, showWarnings=FALSE)
stage <- tempfile("phase01_enrichment_", tmpdir=root)
dir.create(stage)
paths <- character()
register <- function(path) {
  paths <<- c(paths, path, sub("[.]png$", ".pdf", path))
  file.path(stage, path)
}

alpha <- FDR_CUTOFF <- FUNCTIONAL_ALPHA <- 0.05
n_ora_terms_per_set <- 7L
n_gsea_terms <- N_TERMS_PLOT <- TOP_PLOT_TERMS <- 15L
direction_colors <- PLOT_PALETTES$deg[c("Down", "Up")]
ora_colors <- c(All = "#666666", Down = PLOT_PALETTES$deg[["Down"]], Up = PLOT_PALETTES$deg[["Up"]])
pt_direction <- c(Down = "Menor expressão", Up = "Maior expressão", All = "Todos os DEGs")
pt_set <- function(x) unname(pt_direction[as.character(x)])
core_root <- "results/phase01/core"
gse_root <- "results/phase01/GSE125583"
ros_root <- "results/phase01/ROSMAP"
core_names <- c("ORA_GO_BP", "ORA_KEGG", "GSEA_GO_BP", "GSEA_KEGG")
gse_names <- c(outer(c("ora_GO_BP", "ora_KEGG"), c("all", "up", "down"), paste, sep="_"), "gsea_GO_BP", "gsea_KEGG")
ros_ora <- CJ(database=c("GO_BP", "KEGG"), model=c("main", "adjusted"), direction=c("all", "up", "down"))
ros_ora[, stem := paste("ORA", database, model, direction, sep="_")]
# Quatro figuras já corrigidas e validadas pelo regenerador 02.
ros_ora <- ros_ora[!stem %in% c("ORA_GO_BP_adjusted_up", "ORA_GO_BP_main_all", "ORA_KEGG_adjusted_down", "ORA_KEGG_adjusted_up")]
ros_gsea <- CJ(database=c("GO_BP", "KEGG"), model=c("main", "adjusted"))
ros_gsea[, stem := paste("GSEA", database, model, sep="_")]
inputs <- c(file.path(core_root, "enrichment", paste0(core_names, ".tsv")),
            file.path(gse_root, "enrichment", paste0(gse_names, ".tsv")),
            file.path(ros_root, "enrichment/ORA", paste0(ros_ora$stem, ".tsv")),
            file.path(ros_root, "enrichment/GSEA", paste0(ros_gsea$stem, ".tsv")),
            file.path(ros_root, "enrichment/ORA/ROSMAP_ORA_analysis_status.tsv"),
            file.path(ros_root, "enrichment/GSEA/ROSMAP_GSEA_analysis_status.tsv"))
stopifnot(all(file.exists(inputs)), all(file.info(inputs)$size > 0))
before <- tools::md5sum(inputs)
read_table <- function(path) fread(path, sep="\t", na.strings=c("NA", ""))
plots_dir <- file.path(core_root, "figures")
wrap_label <- function(
  x,
  width = 50
) {

  vapply(
    x,
    function(label) {

      paste(
        strwrap(
          label,
          width = width
        ),
        collapse = "\n"
      )

    },
    character(1)
  )
}
core_plot_ora <- function(
  ora_dt,
  dataset_name,
  database_name
) {

  if (
    is.null(ora_dt) ||
    nrow(ora_dt) == 0
  ) {

    return(
      invisible(NULL)
    )
  }


  plot_dt <- ora_dt[
    dataset == dataset_name &
      database == database_name &
      significant == TRUE
  ]


  if (nrow(plot_dt) == 0) {

    message(
      dataset_name,
      " - ",
      database_name,
      ": nenhum termo ORA com FDR < ",
      alpha,
      "."
    )

    return(
      invisible(NULL)
    )
  }


  # Selecionar os termos mais significativos
  # dentro de cada conjunto All / Up / Down.

  plot_dt <- plot_dt[
    order(
      p.adjust,
      -Count
    ),
    head(
      .SD,
      n_ora_terms_per_set
    ),
    by = gene_set
  ]


  plot_dt[
    ,
    p_adjust_plot := pmax(
      p.adjust,
      .Machine$double.xmin
    )
  ]


  plot_dt[
    ,
    neg_log10_fdr := -log10(
      p_adjust_plot
    )
  ]


  plot_dt[
    ,
    plot_label := paste0(
      wrap_label(
        Description,
        width = 45
      ),
      " [",
      pt_set(gene_set),
      "]"
    )
  ]


  plot_dt <- plot_dt[
    order(
      neg_log10_fdr
    )
  ]


  plot_dt[
    ,
    plot_label := factor(
      plot_label,
      levels = unique(
        plot_label
      )
    )
  ]


  p <- ggplot(
    plot_dt,
    aes(
      x = neg_log10_fdr,
      y = plot_label,
      color = gene_set,
      size = Count
    )
  ) +
    geom_point(
      alpha = 0.85
    ) +
    scale_color_manual(
      values = ora_colors,
      labels = pt_set,
      drop = FALSE
    ) +
    labs(
      title = paste0(
        database_name,
        " ORA - ",
        dataset_name
      ),
      subtitle = paste0(
        "Termos significativos: BH-FDR < 0,05"
      ),
      x = expression(
        -log[10]("valor de p ajustado")
      ),
      y = "Termos enriquecidos",
      color = "Conjunto de genes",
      size = "Genes"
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
      ),
      legend.position = "right"
    )


  output_file <- file.path(
    plots_dir,
    dataset_name,
    paste0(
      "enrichment_ORA_",
      database_name,
      ".png"
    )
  )


  tcc_export_png_pdf(
    filename = register(output_file),
    plot = p,
    width = 12,
    height = max(7.5, 2.5 + 0.46 * nrow(plot_dt)),
    dpi = 600
  )


  message(
    "Gráfico salvo: ",
    output_file
  )


  invisible(NULL)
}
core_plot_gsea <- function(
  gsea_dt,
  dataset_name,
  database_name
) {

  if (
    is.null(gsea_dt) ||
    nrow(gsea_dt) == 0
  ) {

    return(
      invisible(NULL)
    )
  }


  plot_dt <- gsea_dt[
    dataset == dataset_name &
      database == database_name &
      significant == TRUE
  ]


  if (nrow(plot_dt) == 0) {

    message(
      dataset_name,
      " - ",
      database_name,
      ": nenhum termo GSEA com FDR < ",
      alpha,
      "."
    )

    return(
      invisible(NULL)
    )
  }


  plot_dt[
    ,
    abs_NES := abs(
      NES
    )
  ]


  setorder(
    plot_dt,
    p.adjust,
    -abs_NES
  )


  plot_dt <- head(
    plot_dt,
    n_gsea_terms
  )


  plot_dt[
    ,
    plot_label := wrap_label(
      Description,
      width = 48
    )
  ]


  plot_dt <- plot_dt[
    order(
      NES
    )
  ]


  plot_dt[
    ,
    plot_label := factor(
      plot_label,
      levels = unique(
        plot_label
      )
    )
  ]


  p <- ggplot(
    plot_dt,
    aes(
      x = NES,
      y = plot_label,
      color = direction,
      size = setSize
    )
  ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.4
    ) +
    geom_point(
      alpha = 0.9
    ) +
    scale_color_manual(
      values = direction_colors,
      labels = c(Down = "NES negativo", Up = "NES positivo"),
      drop = FALSE
    ) +
    labs(
      title = paste0(
        database_name,
        " GSEA - ",
        dataset_name
      ),
      subtitle = paste0(
        "Termos significativos: BH-FDR < 0,05"
      ),
      x = "Escore de enriquecimento normalizado (NES)",
      y = "Conjuntos de genes",
      color = "Direção",
      size = "Tamanho do conjunto gênico"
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
      ),
      legend.position = "right"
    )


  output_file <- file.path(
    plots_dir,
    dataset_name,
    paste0(
      "enrichment_GSEA_",
      database_name,
      ".png"
    )
  )


  tcc_export_png_pdf(
    filename = register(output_file),
    plot = p,
    width = 12,
    height = max(7.5, 2.5 + 0.46 * nrow(plot_dt)),
    dpi = 600
  )


  message(
    "Gráfico salvo: ",
    output_file
  )


  invisible(NULL)
}

for (db in c("GO_BP", "KEGG")) {
  od <- read_table(file.path(core_root, "enrichment", paste0("ORA_", db, ".tsv")))
  gd <- read_table(file.path(core_root, "enrichment", paste0("GSEA_", db, ".tsv")))
  stopifnot(all(c("dataset", "database", "significant", "gene_set", "Count", "p.adjust", "Description") %in% names(od)),
            all(c("dataset", "database", "significant", "direction", "setSize", "NES", "p.adjust", "Description") %in% names(gd)))
  stopifnot(all(na.omit(od$gene_set) %in% names(ora_colors)), all(na.omit(gd$direction) %in% names(direction_colors)))
  for (ds in c("AD", "HD", "PD")) {
    # Não criar ORA de AD original: não havia figura no inventário validado.
    if (ds != "AD") core_plot_ora(od, ds, db)
    core_plot_gsea(gd, ds, db)
  }
}
enrichment_theme <- function() {

  theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 14
      ),
      plot.subtitle = element_text(
        size = 10
      ),
      axis.title = element_text(
        face = "bold"
      ),
      axis.text.y = element_text(
        size = 9
      ),
      legend.title = element_text(
        face = "bold"
      )
    )
}
gse_plot_ora <- function(
  ora_dt,
  title,
  subtitle,
  output_file
) {

  if (
    nrow(ora_dt) == 0 ||
    !"p.adjust" %in% names(ora_dt)
  ) {
    return(FALSE)
  }

  sig <- copy(
    ora_dt[
      !is.na(p.adjust) &
        p.adjust < FDR_CUTOFF
    ]
  )

  if (nrow(sig) == 0) {
    return(FALSE)
  }

  # GeneRatio vem como "número_de_hits/tamanho_da_lista".
  sig[
    ,
    GeneRatio_numeric := vapply(
      strsplit(
        as.character(GeneRatio),
        "/",
        fixed = TRUE
      ),
      function(x) {
        as.numeric(x[1]) /
          as.numeric(x[2])
      },
      numeric(1)
    )
  ]

  sig[
    ,
    minus_log10_fdr := -log10(
      pmax(
        p.adjust,
        .Machine$double.xmin
      )
    )
  ]

  setorder(
    sig,
    p.adjust,
    -Count
  )

  sig <- head(
    sig,
    N_TERMS_PLOT
  )

  sig[
    ,
    Description_plot := factor(
      Description,
      levels = rev(Description)
    )
  ]

  p <- ggplot(
    sig,
    aes(
      x = GeneRatio_numeric,
      y = Description_plot,
      size = Count,
      color = minus_log10_fdr
    )
  ) +
    geom_point(
      alpha = 0.85
    ) +
    scale_color_viridis_c(
      option = "viridis"
    ) +
    labs(
      title = title,
      subtitle = subtitle,
      x = "Proporção de genes (GeneRatio)",
      y = "Termos enriquecidos",
      size = "Genes",
      color = "-log10(FDR)"
    ) +
    enrichment_theme()

  tcc_export_png_pdf(
    filename = register(output_file),
    plot = p,
    width = 10,
    height = 7,
    dpi = 600
  )

  TRUE
}
gse_plot_gsea <- function(
  gsea_dt,
  title,
  output_file
) {

  if (
    nrow(gsea_dt) == 0 ||
    !"p.adjust" %in% names(gsea_dt) ||
    !"NES" %in% names(gsea_dt)
  ) {
    return(FALSE)
  }

  sig <- copy(
    gsea_dt[
      !is.na(p.adjust) &
        p.adjust < FDR_CUTOFF &
        !is.na(NES)
    ]
  )

  if (nrow(sig) == 0) {
    return(FALSE)
  }

  positive <- sig[
    NES > 0
  ][
    order(
      p.adjust,
      -NES
    )
  ]

  negative <- sig[
    NES < 0
  ][
    order(
      p.adjust,
      NES
    )
  ]

  # Mostrar termos dos dois sentidos sempre que possível.
  n_each <- ceiling(
    N_TERMS_PLOT / 2
  )

  selected <- rbind(
    head(positive, n_each),
    head(negative, n_each),
    fill = TRUE
  )

  if (nrow(selected) > N_TERMS_PLOT) {

    selected <- selected[
      order(
        p.adjust,
        -abs(NES)
      )
    ][
      seq_len(N_TERMS_PLOT)
    ]
  }

  selected[
    ,
    Direction := fifelse(
      NES > 0,
      "AD-up",
      "AD-down"
    )
  ]

  selected[
    ,
    minus_log10_fdr := -log10(
      pmax(
        p.adjust,
        .Machine$double.xmin
      )
    )
  ]

  setorder(
    selected,
    NES
  )

  selected[
    ,
    Description_plot := factor(
      Description,
      levels = Description
    )
  ]

  p <- ggplot(
    selected,
    aes(
      x = NES,
      y = Description_plot,
      size = minus_log10_fdr,
      color = Direction
    )
  ) +
    geom_vline(
      xintercept = 0,
      linewidth = 0.4
    ) +
    geom_point(
      alpha = 0.85
    ) +
    scale_color_manual(
      values = c(
        "AD-up" = PLOT_PALETTES$deg[["Up"]],
        "AD-down" = PLOT_PALETTES$deg[["Down"]]
      ), labels = c("AD-up" = "Direção AD", "AD-down" = "Direção controle")
    ) +
    labs(
      title = title,
      subtitle = "BH-FDR < 0,05. Ordenação pela estatística de Wald",
      x = "Escore de enriquecimento normalizado (NES)",
      y = "Termos enriquecidos",
      size = "-log10(FDR)",
      color = "Direção"
    ) +
    enrichment_theme()

  tcc_export_png_pdf(
    filename = register(output_file),
    plot = p,
    width = 11,
    height = 7.5,
    dpi = 600
  )

  TRUE
}

for (db in c("GO_BP", "KEGG")) {
  db_label <- if (db == "GO_BP") "GO:BP" else "KEGG"
  for (side in c("all", "up", "down")) {
    stem <- paste("ora", db, side, sep="_")
    title <- paste0("ORA ", db_label, " — AD (", c(all="todos os DEGs", up="maior expressão", down="menor expressão")[[side]], ")")
    subtitle <- c(all="DEGs principais. Universo: genes testados no DESeq2", up="DEGs principais com maior expressão em AD", down="DEGs principais com menor expressão em AD")[[side]]
    stopifnot(gse_plot_ora(read_table(file.path(gse_root,"enrichment",paste0(stem,".tsv"))), title, subtitle,
      file.path(gse_root,"figures/enrichment",paste0(stem,".png"))))
  }
  stem <- paste0("gsea_",db)
  stopifnot(gse_plot_gsea(read_table(file.path(gse_root,"enrichment",paste0(stem,".tsv"))), paste0("GSEA — ", db_label, " — AD"),
     file.path(gse_root,"figures/enrichment",paste0(stem,".png"))))
}
parse_ratio <- function(x) {
  vapply(
    x,
    function(z) {
      z <- strsplit(as.character(z), "/", fixed = TRUE)[[1]]
      if (length(z) != 2) return(NA_real_)
      as.numeric(z[1]) / as.numeric(z[2])
    },
    numeric(1)
  )
}
ros_plot_ora <- function(dt, title, output_file) {

  sig <- dt[
    !is.na(p.adjust) &
      p.adjust < FUNCTIONAL_ALPHA
  ]

  if (nrow(sig) == 0) {
    ros_empty(title, "ORA", "Análise concluída sem termos significativos\n(BH-FDR < 0,05)", output_file)
    return(invisible(NULL))
  }

  sig[, GeneRatio_numeric := parse_ratio(GeneRatio)]
  sig <- sig[
    order(p.adjust, -GeneRatio_numeric)
  ][
    seq_len(min(.N, TOP_PLOT_TERMS))
  ]

  sig[
    ,
    Description_plot := factor(
      Description,
      levels = rev(Description)
    )
  ]

  p <- ggplot(
    sig,
    aes(
      x = GeneRatio_numeric,
      y = Description_plot,
      size = Count,
      color = -log10(pmax(p.adjust, .Machine$double.xmin))
    )
  ) +
    geom_point(alpha = 0.85) +
    scale_color_continuous(breaks=unique(range(-log10(pmax(sig$p.adjust, .Machine$double.xmin)))),
      labels=function(x) { for (digits in 4:15) { a <- format(x, digits=digits, trim=TRUE); if (!anyDuplicated(a)) return(a) }; format(x,digits=16,trim=TRUE) }) +
    guides(color=guide_colorbar(barwidth=grid::unit(75,"mm"), barheight=grid::unit(5,"mm"))) +
    labs(
      title = title,
      x = "Proporção de genes (GeneRatio)",
      y = NULL,
      size = "Genes",
      color = "-log10(FDR)"
    ) +
    tcc_theme(base_size = 11) + theme(legend.box = "vertical", plot.margin=margin(12,18,12,12))

  tcc_export_png_pdf(
    register(output_file),
    p,
    width = 12,
    height = 8.5,
    dpi = 600
  )
}
ros_plot_gsea <- function(dt, title, output_file) {

  sig <- dt[
    !is.na(p.adjust) &
      p.adjust < FUNCTIONAL_ALPHA &
      is.finite(NES)
  ]

  if (nrow(sig) == 0) {
    ros_empty(title, "GSEA", "Análise concluída sem termos significativos\n(BH-FDR < 0,05)", output_file)
    return(invisible(NULL))
  }

  sig[, abs_NES := abs(NES)]

  sig <- sig[
    order(p.adjust, -abs_NES)
  ][
    seq_len(min(.N, TOP_PLOT_TERMS))
  ]

  sig[, direction := fifelse(NES > 0, "AD", "Control")]

  sig[
    ,
    Description_plot := factor(
      Description,
      levels = rev(Description)
    )
  ]

  p <- ggplot(
    sig,
    aes(
      x = NES,
      y = Description_plot,
      fill = direction
    )
  ) +
    geom_col() +
    scale_fill_manual(values = tcc_group_colors("AD"), labels=c(AD="AD", Control="Controle")) +
    geom_vline(xintercept = 0, linewidth = 0.4) +
    labs(
      title = title,
      subtitle = "NES > 0: direção AD | NES < 0: direção controle",
      x = "Escore de enriquecimento normalizado (NES)",
      y = NULL,
      fill = "Direção"
    ) +
    tcc_theme(base_size = 11)

  tcc_export_png_pdf(
    register(output_file),
    p,
    width = 12,
    height = 8.5,
    dpi = 600
  )
}

ros_empty <- function(title, subtitle, label, output_file) {
  p <- ggplot() + annotate("text",x=0.5,y=0.5,label=label,size=5) +
    xlim(0,1) + ylim(0,1) + labs(title=title,subtitle=subtitle) +
    theme_void(base_size=12) + theme(plot.title=element_text(face="bold"),plot.margin=margin(15,15,15,15))
  tcc_export_png_pdf(register(output_file),p,width=12,height=6.5,dpi=600)
}
for (analysis in c("ORA", "GSEA")) {
  status <- read_table(file.path(ros_root,"enrichment",analysis,paste0("ROSMAP_",analysis,"_analysis_status.tsv")))
  plan <- if (analysis=="ORA") ros_ora else copy(ros_gsea)[, direction := "ranked_all_genes"]
  stopifnot(all(c("analysis_type","database","model","direction","status","n_input_genes") %in% names(status)))
  for (i in seq_len(nrow(plan))) {
    r <- plan[i]
    record <- status[analysis_type==analysis & database==r$database & model==r$model & direction==r$direction]
    stopifnot(nrow(record)==1L)
    db <- if(r$database=="GO_BP") "GO:BP" else "KEGG"
    model_pt <- if(r$model=="main") "modelo principal" else "modelo ajustado"
    title <- paste0("ROSMAP — ",analysis," ",db," | ", model_pt)
    if(analysis=="ORA") title <- paste0(title," | ",c(all="todos os DEGs",up="maior expressão",down="menor expressão")[[r$direction]])
    d <- read_table(file.path(ros_root,"enrichment",analysis,paste0(r$stem,".tsv")))
    output <- file.path(ros_root,"figures/enrichment",paste0(r$stem,".png"))
    if (record$status=="skipped_too_few_genes") {
      stopifnot(nrow(d)==0L, record$n_input_genes < 5L)
      ros_empty(title,paste0(record$n_input_genes," genes disponíveis (mínimo exigido: 5)"),"Análise não executada\nNúmero insuficiente de genes",output)
    } else if (record$status=="error") {
      stop("Análise com erro registrado: ",r$stem,". Revisão necessária antes de publicar.")
    } else if (record$status=="completed") {
      if (nrow(d)==0L) {
        ros_empty(title,analysis,"Análise concluída sem termos significativos\n(BH-FDR < 0,05)",output)
      } else if (analysis=="ORA") {
        ros_plot_ora(d,title,output)
      } else {
        ros_plot_gsea(d,title,output)
      }
    } else stop("Status inesperado: ",record$status)
  }
}

expected_png <- c(
  unlist(lapply(c("AD","HD","PD"),function(ds) file.path(core_root,"figures",ds,
    paste0("enrichment_", if(ds=="AD") c("GSEA_GO_BP","GSEA_KEGG") else core_names,".png")))),
  file.path(gse_root,"figures/enrichment",paste0(gse_names,".png")),
  file.path(ros_root,"figures/enrichment",paste0(c(ros_ora$stem,ros_gsea$stem),".png")))
stopifnot(length(expected_png)==30L, setequal(paths,c(expected_png,sub("[.]png$",".pdf",expected_png))))
stopifnot(identical(before, tools::md5sum(inputs)))
cat("PASS: tabelas e status de enriquecimento preservados (MD5).\n")
stopifnot(length(paths) == 60L, !anyDuplicated(paths),
          all(file.exists(file.path(stage, paths))),
          all(file.info(file.path(stage, paths))$size > 100))
fwrite(data.table(path = paths), file.path(stage, "manifest.tsv"), sep = "\t")
cat("PASS: 30 pares PNG/PDF produzidos em", stage, "\n")
if (publish) {
  # Exige que os 60 arquivos originais existam e salva todos antes da substituição.
  stopifnot(all(file.exists(paths)), all(file.info(paths)$size > 100))
  backup <- tempfile("phase01_enrichment_", tmpdir = "backups")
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
  cat("PASS: somente os 60 arquivos publicados. Backup:", backup, "\n")
} else {
  cat("Nenhuma figura oficial modificada. Use --publish para aplicar após conferir.\n")
}
