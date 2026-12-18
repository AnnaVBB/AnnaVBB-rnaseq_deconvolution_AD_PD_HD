#!/usr/bin/env Rscript
# Render BisqueRNA summaries WITHOUT rerunning its solver.
# Requires historical numeric tables under results/deconvolution/BisqueRNA/.
# Outputs only results/phase02/BisqueRNA/figures/, 600-dpi PNG + vector PDF.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
source("scripts/visualization/00_plot_style.R")
if (!exists("tcc_ggsave", mode="function")) {
  stop("Expected the validated 600-dpi 00_plot_style.R (tcc_ggsave missing).")
}

ROOT <- "results/deconvolution/BisqueRNA"
AUDIT_ROOT <- "results/deconvolution/BisqueRNA_Audit/07d"
OUT <- "results/phase02/BisqueRNA/figures"
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
CELL_TYPES <- c("Ex", "In", "Ast", "Oli", "Opc", "Mic", "End", "Per")
DATASETS <- c("ROSMAP", "GSE125583", "GSE64810", "GSE68719")
DISEASE <- c(ROSMAP="AD", GSE125583="AD", GSE64810="HD", GSE68719="PD")
ROLE <- c(ROSMAP="validation", GSE125583="principal", GSE64810="principal", GSE68719="principal")
PLOT_THEME <- tcc_theme(13) + theme(axis.text=element_text(size=11),
                                      strip.text=element_text(size=12, face="bold"))
manifest <- list()
record <- function(file, section, status, note="") {
  manifest[[length(manifest)+1L]] <<- data.table(
    section=section, file=file, status=status, note=note)
}
plot_save <- function(plot, basename, width=11, height=7, section="07") {
  png <- file.path(OUT, paste0(basename, ".png"))
  tcc_ggsave(filename=png, plot=plot, width=width, height=height,
             units="in", dpi=600, save_pdf=TRUE)
  pdf <- sub("[.]png$", ".pdf", png)
  if (!file.exists(png) || !file.exists(pdf) ||
      file.info(png)$size <= 0 || file.info(pdf)$size <= 0) {
    stop("PNG/PDF missing or empty for ", basename)
  }
  record(png, section, "PASS", "Vector PDF paired with 600-dpi PNG")
}
required <- function(df, columns, what) {
  absent <- setdiff(columns, names(df))
  if (length(absent)) stop(what, ": missing columns: ", paste(absent, collapse=", "))
}
read_required <- function(path, columns) {
  if (!file.exists(path)) stop("Required historical table is missing: ",path)
  dt <- fread(path)
  required(dt,columns,path)
  dt
}
long <- read_required(file.path(ROOT, "07_proportions_long_all.tsv"),
  c("dataset","reference_version","marker_set","sample_id","group","cell_type","proportion"))
long <- long[reference_version=="main24" & marker_set=="top300"]
if (!setequal(unique(long$dataset),DATASETS)) stop("Bisque: four expected datasets are not present")
if (!setequal(unique(long$cell_type),CELL_TYPES)) stop("Bisque: missing/extra cell types")
if (anyNA(long$proportion) || any(!is.finite(long$proportion)) ||
    any(long$proportion < -1e-8) || any(long$proportion > 1+1e-8))
  stop("Bisque: invalid fractions")
if (anyDuplicated(long[,.(dataset,sample_id,cell_type)]))
  stop("Bisque: duplicated dataset/sample/type records")
closed <- long[, .(n_types=.N, total=sum(proportion), n_group=uniqueN(group)),
               by=.(dataset,sample_id)]
if (any(closed$n_types!=8L) || any(closed$n_group!=1L) ||
    any(abs(closed$total-1)>1e-3)) stop("Bisque: sample fractions fail closure/unique group QC")
# Historical cohort_role might encode an old AD decision. Use the approved registry
# only for figure legends, not to overwrite historical numeric inputs.
if ("cohort_role" %in% names(long)) {
  mismatch <- long[!is.na(cohort_role) & cohort_role != ROLE[dataset], .N]
  if (mismatch) message("NOTE: historical Bisque cohort_role differs for ",mismatch,
                         " records; applying approved labels only to newly rendered figures.")
}
long[, cell_type := factor(cell_type, levels=CELL_TYPES)]
long[, pct := 100*proportion]
variability <- read_required(file.path(ROOT, "07_celltype_variability_all.tsv"),
  c("dataset","reference_version","marker_set","group","cell_type","sd_pp","fraction_zero"))
variability <- variability[reference_version=="main24" & marker_set=="top300" & group=="ALL"]
if (anyDuplicated(variability[,.(dataset,cell_type)]) ||
    anyNA(variability$sd_pp) || anyNA(variability$fraction_zero) ||
    nrow(variability)!=32L) stop("Bisque: invalid variability table")
variability[, cell_type:=factor(cell_type,levels=CELL_TYPES)]
# Numerical parity with the saved fractions (visual-only calculations do not
# replace or renormalize the source statistics).
qc <- long[,.(sd_check=100*stats::sd(proportion),
               zero_check=mean(proportion<=1e-10)),by=.(dataset,cell_type)]
vc <- merge(variability, qc, by=c("dataset","cell_type"), all=TRUE)
if (anyNA(vc$sd_check) || max(abs(vc$sd_check-vc$sd_pp))>1e-7 ||
    max(abs(vc$zero_check-vc$fraction_zero))>1e-9) {
  stop("Bisque: historical fraction and variability tables disagree")
}

for (ds in DATASETS) {
  d <- copy(long[dataset==ds])
  q <- copy(variability[dataset==ds])
  disease <- DISEASE[[ds]]
  if (!setequal(as.character(unique(d$group)),c("Control",disease)))
    stop("Bisque: case/control labels wrong in ",ds)
  # In data.table, `disease` is also a column in `d`. Evaluating
  # levels=c("Control", disease) inside d[...] would use the entire column,
  # producing duplicated factor levels. Build/validate levels outside [.data.table.
  case_label <- unname(as.character(DISEASE[[ds]]))
  group_levels <- c("Control", case_label)
  if (length(case_label) != 1L || is.na(case_label) ||
      anyDuplicated(group_levels) ||
      !setequal(unique(as.character(d[["group"]])), group_levels)) {
    stop("Bisque: invalid case/control group labels for ", ds,
         "; observed: ", paste(unique(as.character(d[["group"]])), collapse=", "))
  }
  data.table::set(d, j="group",
                  value=factor(as.character(d[["group"]]), levels=group_levels))
  grouped_colors <- tcc_group_colors(disease)
  base <- paste0("07_",ds,"_")
  p1 <- ggplot(d,aes(x=group,y=pct,fill=group))+
    geom_boxplot(outlier.shape=NA, alpha=.75, width=.6, linewidth=.4)+
    geom_point(position=position_jitter(width=.12,height=0,seed=20261021L),
               size=.85,alpha=.32,color="#333333")+
    facet_wrap(~cell_type,ncol=4,scales="free_y")+
    scale_fill_manual(values=grouped_colors,drop=FALSE,labels=function(x) ifelse(x=="Control","Controle",x))+
    scale_x_discrete(expand=expansion(add=.40),labels=function(x) ifelse(x=="Control","Controle",x))+
    scale_y_continuous(expand=expansion(mult=c(.13,.23)))+
    coord_cartesian(clip="off")+
    labs(title=paste("BisqueRNA —",ds,"— estimativas individuais"),
         subtitle="Cada ponto é uma amostra. Escalas independentes por painel",
         x="Grupo",y="Contribuição relativa estimada (%)",fill="Grupo")+
    PLOT_THEME+theme(legend.position="bottom",panel.spacing=grid::unit(1.0,"lines"),
                     axis.text.x=element_text(angle=20,hjust=1))
  plot_save(p1,paste0(base,"boxplots"),14.5,9.0)

  means <- d[,.(mean_pct=mean(pct)),by=.(group,cell_type)]
  totals <- means[,.(total=sum(mean_pct), types=.N),by=group]
  if (any(totals$types!=8L) || any(abs(totals$total-100)>1e-4))
    stop("Bisque: stacked composition does not close for ",ds)
  p2 <- ggplot(means,aes(x=group,y=mean_pct,fill=cell_type))+
    geom_col(width=.55,color="white",linewidth=.15)+
    scale_fill_manual(values=PLOT_PALETTES$cell,drop=FALSE)+
    scale_x_discrete(labels=function(x) ifelse(x=="Control","Controle",x))+
    scale_y_continuous(breaks=seq(0,100,25),expand=expansion(mult=c(0,.02)))+
    coord_cartesian(ylim=c(0,100))+
    labs(title=paste("BisqueRNA —",ds,"— composição média"),
         subtitle="Proporção estimada de RNA, não contagem absoluta de células",
         x="Grupo",y="Contribuição média (%)",fill="Tipo celular")+PLOT_THEME
  plot_save(p2,paste0(base,"mean_composition"),10.5,6.6)

  p3 <- ggplot(q,aes(x=cell_type,y=sd_pp,fill=cell_type))+
    geom_col(show.legend=FALSE,color="#222222",linewidth=.22,width=.72)+
    geom_hline(yintercept=.20,linetype="dashed",color="#474747")+
    scale_fill_manual(values=PLOT_PALETTES$cell)+
    labs(title=paste("BisqueRNA —",ds,"— variabilidade"),
         subtitle="Linha tracejada: limiar técnico de 0,20 ponto percentual",
         x="Tipo celular",y="Desvio-padrão (pontos percentuais)")+PLOT_THEME
  plot_save(p3,paste0(base,"sd_by_celltype"),10.8,6.6)

  p4 <- ggplot(q,aes(x=cell_type,y=100*fraction_zero,fill=cell_type))+
    geom_col(show.legend=FALSE,color="#222222",linewidth=.22,width=.72)+
    scale_fill_manual(values=PLOT_PALETTES$cell)+
    scale_y_continuous(breaks=seq(0,100,25),limits=c(0,100),
                       expand=expansion(mult=c(0,.02)))+
    labs(title=paste("BisqueRNA —",ds,"— estimativas próximas de zero"),
         subtitle="Limiar computacional: fração ≤ 10⁻¹⁰. Não comprova ausência biológica.",
         x="Tipo celular",y="Amostras com fração ≤ 10⁻¹⁰ (%)")+PLOT_THEME
  plot_save(p4,paste0(base,"zero_fraction"),10.8,6.6)
}

p5 <- ggplot(variability,aes(x=cell_type,y=100*fraction_zero,fill=cell_type))+
  geom_col(show.legend=FALSE,color="#222222",linewidth=.15)+
  facet_wrap(~dataset,ncol=2)+scale_fill_manual(values=PLOT_PALETTES$cell)+
  scale_y_continuous(limits=c(0,100),breaks=seq(0,100,25),
                     expand=expansion(mult=c(0,.02)))+
  labs(title="BisqueRNA — estimativas próximas de zero nas quatro coortes",
       subtitle="Limiar computacional: fração ≤ 10⁻¹⁰",
       x="Tipo celular",y="Amostras com fração ≤ 10⁻¹⁰ (%)")+PLOT_THEME
plot_save(p5,"07_all_zero_fraction",13.5,9.0)
p6 <- ggplot(variability,aes(x=cell_type,y=sd_pp,fill=cell_type))+
  geom_col(show.legend=FALSE,color="#222222",linewidth=.15)+
  facet_wrap(~dataset,ncol=2,scales="free_y")+
  geom_hline(yintercept=.20,linetype="dashed",color="#474747")+
  scale_fill_manual(values=PLOT_PALETTES$cell)+
  labs(title="BisqueRNA — variabilidade nas quatro coortes",
       subtitle="Escalas Y livres. Interpretar valores nos eixos",
       x="Tipo celular",y="Desvio-padrão (pontos percentuais)")+PLOT_THEME
plot_save(p6,"07_all_variability",13.5,9.0)

# Optional Bisque calibration plots: use existing 07d experiment outputs,
# NEVER run BisqueRNA::ReferenceBasedDecomposition here.
optional_plot <- function(rel_path, required_columns, basename, create_plot) {
  path <- file.path(AUDIT_ROOT, rel_path)
  if (!file.exists(path)) {
    record(path,"07d","SKIP","Optional historic calibration table not found")
    return(invisible(NULL))
  }
  x <- fread(path)
  absent <- setdiff(required_columns,names(x))
  if (length(absent)) {
    stop("Historic calibration table schema changed (",path,"): ",paste(absent,collapse=", "))
  }
  plot_save(create_plot(x),basename,12,7.5,"07d")
}
optional_plot("A/07d_A_individual_fits.tsv",
  c("cell_type","fraction_reference_pool","mean_bulk_estimate","scenario","replicate"),
  "07d_A_reference_anchor",function(x) {
    x <- x[cell_type %in% c("In","Opc","End","Per")]
    x[,`:=`(x_pp=100*fraction_reference_pool,y_pp=100*mean_bulk_estimate)]
    ggplot(x,aes(x=x_pp,y=y_pp,color=scenario,shape=factor(replicate)))+
      geom_point(size=3,alpha=.8)+facet_wrap(~cell_type,ncol=2,scales="free")+
      scale_colour_discrete(labels=function(z) {
        labels <- c(in_high="In elevado", in_low="In reduzido", opc_high="Opc elevado",
                    opc_low="Opc reduzido", ref_like="Semelhante à referência", vascular_high="Vascular elevado")
        a <- unname(labels[as.character(z)])
        a[is.na(a)] <- as.character(z)[is.na(a)]
        a
      })+
      labs(title="BisqueRNA — sensibilidade à composição nuclear de referência",
           x="Núcleos na referência (%)",y="Estimativa média bulk (%)",
           color="Cenário",shape="Repetição")+PLOT_THEME
  })
optional_plot("B/07d_B_paired_context_differences.tsv",
  c("cell_type","mean_absolute_difference_pp","context_a","context_b"),
  "07d_B_shared_control_context",function(x) {
    x[,comparison:=paste(context_a,"versus",context_b)]
    context_label <- function(z) {
      z <- gsub("controls_plus_both", "Controles + HD e PD", z, fixed=TRUE)
      z <- gsub("controls_plus_HD", "Controles + HD", z, fixed=TRUE)
      z <- gsub("controls_plus_PD", "Controles + PD", z, fixed=TRUE)
      z <- gsub("controls_only", "Só controles", z, fixed=TRUE)
      z <- gsub(" versus ", " × ", z, fixed=TRUE)
      z
    }
    ggplot(x,aes(x=cell_type,y=mean_absolute_difference_pp,fill=comparison))+
      geom_col(position=position_dodge(width=.82),width=.72,color="#222222",linewidth=.2)+
      labs(title="BisqueRNA — controles compartilhados em contextos distintos",
           x="Tipo celular",y="Diferença absoluta média (pontos percentuais)",
           fill="Comparação")+scale_fill_discrete(labels=context_label)+
      guides(fill=guide_legend(ncol=2,byrow=TRUE))+
      PLOT_THEME+theme(legend.position="bottom",legend.text=element_text(size=9))
  })
optional_plot("C/07d_C_metrics_by_type.tsv",
  c("cell_type","mae_nucleus_pp","mae_rna_pp"),
  "07d_C_synthetic_mae",function(x) {
    xl <- melt(x,id.vars="cell_type",measure.vars=c("mae_nucleus_pp","mae_rna_pp"),
               variable.name="estimand",value.name="mae_pp")
    xl[,estimand:=factor(estimand,levels=c("mae_nucleus_pp","mae_rna_pp"),
                          labels=c("Fração nuclear","Contribuição de RNA"))]
    ggplot(xl,aes(x=cell_type,y=mae_pp,fill=estimand))+
      geom_col(position=position_dodge(width=.8),width=.7,color="#222222",linewidth=.2)+
      labs(title="BisqueRNA — MAE da validação sintética por estimando",
           x="Tipo celular",y="Erro absoluto médio (pontos percentuais)",fill="Estimando")+PLOT_THEME
  })
optional_plot("C/07d_C_predictions.tsv",
  c("cell_type","truth_nucleus","estimated","holdout"),
  "07d_C_true_vs_estimated_In_Opc",function(x) {
    x <- x[cell_type %in% c("In","Opc")]
    x[,`:=`(truth_pp=100*truth_nucleus,estimated_pp=100*estimated)]
    ggplot(x,aes(x=truth_pp,y=estimated_pp,color=factor(holdout)))+
      geom_abline(intercept=0,slope=1,linetype="dashed",color="#555555")+
      geom_point(size=2.4,alpha=.75)+facet_wrap(~cell_type,ncol=2,scales="free")+
      labs(title="BisqueRNA — fração nuclear definida versus estimada",
           x="Fração nuclear definida (%)",y="Proporção estimada (%)",
           color="Doador excluído")+PLOT_THEME
  })
manifest_dt <- rbindlist(manifest,fill=TRUE)
if (sum(manifest_dt$status=="PASS" & manifest_dt$section=="07") != 18L)
  stop("Expected exactly 18 mandatory figures from BisqueRNA; got ",
       sum(manifest_dt$status=="PASS" & manifest_dt$section=="07"))
fwrite(manifest_dt,file.path(OUT,"07_figure_manifest.tsv"),sep="\t",na="NA")
cat("PASS: 18 mandatory BisqueRNA PNG/PDF pairs generated; optional 07d plots recorded.\n")
