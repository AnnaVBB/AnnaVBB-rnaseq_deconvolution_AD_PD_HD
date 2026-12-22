# Fase 01: último bloco de visualização. Executar a partir da raiz do projeto.
# Sem flags: 11 pares em staging. --publish: publicar após as verificações.
# --smoke-test: testar SOMENTE a renderização UTF-8 com dados sintéticos.
# --recover-only=HD|PD|GSE125583: recuperar SOMENTE um heatmap, sem repetir as 11 figuras.
# --recover-heatmaps: também recuperar, em memória, os três modelos principais
# sem DDS/VST armazenado. Não escreve resultados DESeq2 nem executa ORA/GSEA.
# Os modelos recuperados são conferidos com as tabelas históricas antes de plotar.
# --allow-visual-tolerance: aceita apenas para recuperação gráfica tolerância
# absoluta 1e-8 + relativa 1e-10, mantendo os critérios científicos intactos.
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(DESeq2); library(pheatmap)
})
source("scripts/visualization/00_plot_style.R", encoding="UTF-8")
source("scripts/visualization/01_export_publication.R", encoding="UTF-8")
args <- commandArgs(trailingOnly = TRUE)
datasets_recoverable <- c("HD","PD","GSE125583")
fixed_args <- c("--publish","--recover-heatmaps","--allow-visual-tolerance","--smoke-test")
select_args <- args[startsWith(args,"--recover-only=")]
stopifnot(!anyDuplicated(args), length(select_args)<=1L,
          all(args %in% c(fixed_args,paste0("--recover-only=",datasets_recoverable))),
          capabilities("cairo"), isTRUE(l10n_info()[["UTF-8"]]))
publish <- "--publish" %in% args
recover_all <- "--recover-heatmaps" %in% args
recover_only <- length(select_args)==1L
stopifnot(!(recover_all && recover_only))
recover_datasets <- if (recover_only) sub("^--recover-only=","",select_args) else
  if (recover_all) datasets_recoverable else character()
recover <- length(recover_datasets)>0L
allow_visual_tolerance <- "--allow-visual-tolerance" %in% args
smoke_only <- "--smoke-test" %in% args
stopifnot(!allow_visual_tolerance || recover, !smoke_only || length(args)==1L)
root <- Sys.getenv("TCC_PHASE01_STAGE_ROOT", unset = "logs/workflow/figure_review")
dir.create(root, recursive=TRUE, showWarnings=FALSE)
stage <- tempfile("phase01_pca_heatmaps_", tmpdir=root)
dir.create(stage)
cat("Área de staging:", stage, "\n")
core <- "results/phase01/core"
gse <- "results/phase01/GSE125583"
ros <- "results/phase01/ROSMAP"
paths <- character()
inputs <- character()
md5_before <- character()
register_input <- function(path) {
  stopifnot(file.exists(path), file.info(path)$size > 0)
  if (!path %in% inputs) {
    inputs <<- c(inputs, path)
    md5_before <<- c(md5_before, unname(tools::md5sum(path)))
  }
  path
}
read_table <- function(path) fread(register_input(path), sep="\t", na.strings=c("NA", ""))
read_object <- function(path) readRDS(register_input(path))
register <- function(path) {
  stopifnot(grepl("[.]png$", path), !path %in% paths)
  paths <<- c(paths, path, sub("[.]png$", ".pdf", path))
  out <- file.path(stage, path)
  dir.create(dirname(out), recursive=TRUE, showWarnings=FALSE)
  out
}
save_gg <- function(path, p, width, height) {
  tcc_export_png_pdf(register(path), p, width=width, height=height, dpi=600)
}
draw_checked <- function(draw) {
  withCallingHandlers(draw(), warning=function(w) {
    if (grepl("conversion failure|mbcsToSbcs|font.*not found", conditionMessage(w),
              ignore.case=TRUE)) {
      stop("Falha de renderização: ", conditionMessage(w), call.=FALSE)
    }
  })
}
# Fechar o dispositivo correto, inclusive quando uma construção de gráfico falha.
draw_on_device <- function(open, draw) {
  open()
  device <- as.integer(grDevices::dev.cur())
  on.exit({
    if (device %in% grDevices::dev.list()) grDevices::dev.off(which=device)
  }, add=TRUE)
  draw_checked(draw)
}
export_base <- function(out, draw, width, height) {
  draw_on_device(function() grDevices::png(out, width=width, height=height,
                 units="in", res=600, bg="white", type="cairo"), draw)
  draw_on_device(function() grDevices::cairo_pdf(sub("[.]png$", ".pdf", out),
                 width=width, height=height, bg="white"), draw)
}
save_base <- function(path, draw, width, height) {
  export_base(register(path), draw, width, height)
}
# pheatmap 1.0.x abre pdf(file=NULL) internamente, mesmo com silent=TRUE.
# Isso pode produzir mbcsToSbcs ao medir textos Unicode em um PDF convencional.
# Substituir apenas a função pdf na cópia local de pheatmap. Não modificar
# namespace, pacote, fontes globais, métodos de agrupamento nem dados.
pheatmap_cairo <- function(...) {
  impl <- pheatmap::pheatmap
  if (!any(vapply(as.list(body(impl)), function(expr)
    identical(expr, quote(pdf(file=NULL))), logical(1)))) {
    stop("Versão de pheatmap não reconhecida para a correção Cairo: ",
         as.character(utils::packageVersion("pheatmap")), call.=FALSE)
  }
  output_device <- as.integer(grDevices::dev.cur())
  stopifnot(output_device > 1L)
  dimensions <- grDevices::dev.size("in")
  tmp <- tempfile("pheatmap_metrics_", fileext=".pdf")
  metrics_device <- NA_integer_
  on.exit({
    if (!is.na(metrics_device) && metrics_device %in% grDevices::dev.list()) {
      grDevices::dev.off(which=metrics_device)
    }
    if (output_device %in% grDevices::dev.list()) grDevices::dev.set(output_device)
    unlink(tmp)
  }, add=TRUE)
  local_env <- new.env(parent=environment(impl))
  local_env$pdf <- function(file=NULL, ...) {
    stopifnot(is.null(file), length(list(...))==0L, is.na(metrics_device))
    grDevices::cairo_pdf(tmp, width=dimensions[1], height=dimensions[2], bg="white")
    metrics_device <<- as.integer(grDevices::dev.cur())
    invisible(NULL)
  }
  environment(impl) <- local_env
  ans <- impl(..., filename=NA, silent=TRUE)
  stopifnot(!is.na(metrics_device), !metrics_device %in% grDevices::dev.list(),
            as.integer(grDevices::dev.cur())==output_device, inherits(ans,"pheatmap"))
  ans
}
draw_heatmap <- function(build) {
  grid::grid.newpage()
  p <- build()
  grid::grid.draw(p$gtable)
}
save_heatmap <- function(path, build, width, height) {
  save_base(path, function() draw_heatmap(build), width, height)
}
# Teste rápido de ambos os dispositivos, com caracteres em título, anotação
# e nomes de linhas. Não usa dados científicos e não publica figuras oficiais.
smoke_path <- file.path(stage,"smoke_utf8.png")
smoke_mat <- matrix(c(1,2,4,3,5,6,7,9,8), nrow=3,
  dimnames=list(c("Expressão","Neurônio","Inflamação"),c("A","B","C")))
smoke_ann <- data.frame("Condição"=factor(c("Controle","Caso","Caso")),
                        check.names=FALSE, row.names=colnames(smoke_mat))
export_base(smoke_path,function() draw_heatmap(function() {
  pheatmap_cairo(smoke_mat, scale="row", annotation_col=smoke_ann,
                  main="ROSMAP — DEGs principais | modelo principal",
                  fontsize=12)
}),7,5)
stopifnot(all(file.info(c(smoke_path,sub("[.]png$", ".pdf",smoke_path)))$size>100))
cat("PASS: heatmap UTF-8 em PNG (600 dpi) e PDF Cairo. pheatmap ",
    as.character(utils::packageVersion("pheatmap")), "\n",sep="")
if (smoke_only) {
  cat("PASS: teste isolado concluído. Nenhum insumo ou figura oficial alterado.\n")
  quit(save="no",status=0L)
}
unlink(c(smoke_path,sub("[.]png$", ".pdf",smoke_path)))
rm(smoke_mat,smoke_ann,smoke_path)
labels_group <- function(disease) setNames(c("Controle", disease), c("Control", disease))
annotation_group <- function(meta, disease) {
  stopifnot(all(meta$group %in% c("Control", disease)))
  data.frame(Grupo=factor(ifelse(meta$group == "Control", "Controle", disease),
                          levels=c("Controle", disease)), row.names=meta$sample_id)
}
annotation_palette <- function(disease) {
  list(Grupo=setNames(unname(tcc_group_colors(disease)[c("Control", disease)]),
                      c("Controle", disease)))
}
# Preserve os identificadores e a ordem usados nas rotinas científicas originais.
read_cohort <- function(dataset, is_gse=FALSE) {
  base <- if (is_gse) gse else core
  m <- read_table(file.path(base,"metadata",paste0("metadata_",dataset,".tsv")))
  dt <- read_table(file.path(base,"qc",paste0("counts_",dataset,"_DE_filtered.tsv")))
  stopifnot(all(c("sample_id","group") %in% names(m)), "GeneID" %in% names(dt),
            !anyNA(m$sample_id), !anyDuplicated(m$sample_id),
            !anyNA(dt$GeneID), !anyDuplicated(dt$GeneID), !anyDuplicated(names(dt)))
  sample_cols <- setdiff(names(dt), "GeneID")
  stopifnot(setequal(sample_cols,m$sample_id))
  if (is_gse) sample_cols <- m$sample_id else m <- m[match(sample_cols,sample_id)]
  x <- as.matrix(dt[, ..sample_cols]); rownames(x) <- as.character(dt$GeneID)
  stopifnot(identical(colnames(x),m$sample_id), all(is.finite(x)),
            all(x >= 0), all(x <= .Machine$integer.max), all(x == round(x)))
  storage.mode(x) <- "integer"
  disease <- if (is_gse) "AD" else dataset
  m[, group := factor(group, levels=c("Control",disease))]
  stopifnot(!anyNA(m$group), all(table(m$group)>0))
  list(x=x, meta=m, disease=disease)
}
make_dds <- function(z, qc_core=FALSE) {
  md <- if (qc_core) data.frame(group=z$meta$group) else as.data.frame(z$meta)
  rownames(md) <- z$meta$sample_id
  DESeqDataSetFromMatrix(countData=z$x,colData=md,design=~group)
}
# Mesmo método VST usado em 04_qc_counts_GSE125583.R e 05_deseq2_GSE125583.R.
vst_gse <- function(dds, blind) tryCatch(vst(dds,blind=blind),error=function(e) {
  message("Fallback VST original: ",conditionMessage(e))
  varianceStabilizingTransformation(dds,blind=blind)
})
# No modo isolado, não recalcular nem republicar as 11 figuras já validadas.
if (!recover_only) {
# PCA do núcleo: plotPCA utiliza os 500 genes de maior variância, por padrão.
for (dataset in c("AD","HD","PD")) {
  z <- read_cohort(dataset)
  vsd <- vst(make_dds(z,qc_core=TRUE),blind=TRUE)
  d <- plotPCA(vsd,intgroup="group",returnData=TRUE)
  v <- round(100*attr(d,"percentVar"))
  stopifnot(nrow(d)==nrow(z$meta), all(is.finite(v)))
  p <- ggplot(d,aes(PC1,PC2,color=group,shape=group)) + geom_point(size=3) +
    scale_color_manual(values=tcc_group_colors(dataset),labels=labels_group(dataset)) +
    scale_shape_discrete(labels=labels_group(dataset)) +
    labs(title=paste0("PCA — ",dataset),x=paste0("PC1: ",v[1],"% da variância"),
         y=paste0("PC2: ",v[2],"% da variância"),color="Grupo",shape="Grupo") + theme_classic()
  save_gg(file.path(core,"figures",dataset,"PCA.png"),p,9,6.5)
  cat("PASS: PCA do núcleo",dataset,"(variância:",v[1],v[2],"%)\n")
  rm(z,vsd,d,p); invisible(gc())
}
# PCA GSE125583: usa TODOS os genes após o pré-filtro, não plotPCA/ntop=500.
# Reexporta as três vistas em conjunto para manter os mesmos eixos e orientação.
format_num <- function(x,digits=1) format(round(x,digits),big.mark=".",decimal.mark=",",scientific=FALSE,trim=TRUE)
qc_theme <- function() theme_bw(base_size=12)+theme(plot.title=element_text(face="bold",size=15),
  plot.subtitle=element_text(size=11),axis.title=element_text(face="bold"),legend.title=element_text(face="bold"))
z <- read_cohort("GSE125583",TRUE)
stopifnot(nrow(z$meta)==289L,all(c("age","sex") %in% names(z$meta)))
vsd <- vst_gse(make_dds(z),TRUE)
fit <- prcomp(t(assay(vsd)),center=TRUE,scale.=FALSE)
v <- 100*fit$sdev^2/sum(fit$sdev^2)
stopifnot(identical(rownames(fit$x),z$meta$sample_id))
d <- copy(z$meta)
d[, `:=`(PC1=fit$x[,1],PC2=fit$x[,2],sex_plot=ifelse(is.na(sex),"Missing",as.character(sex)))]
axis1 <- paste0("PC1 (",format_num(v[1]),"%)")
axis2 <- paste0("PC2 (",format_num(v[2]),"%)")
qdir <- file.path(gse,"figures/qc")
p <- ggplot(d,aes(PC1,PC2,color=group))+geom_point(size=2.4,alpha=.75)+
  scale_color_manual(values=tcc_group_colors("AD"),labels=labels_group("AD"))+
  labs(title="PCA — GSE125583",subtitle=paste0("VST (blind = TRUE). ",format_num(nrow(z$x),0)," genes após pré-filtro"),
       x=axis1,y=axis2,color="Grupo")+qc_theme()
save_gg(file.path(qdir,"PCA_GSE125583_group.png"),p,7.5,6)
p <- ggplot(d,aes(PC1,PC2,color=sex_plot))+geom_point(size=2.4,alpha=.75)+
  scale_color_manual(values=PLOT_PALETTES$sex,labels=c(F="F",M="M",Missing="Não informado"))+
  labs(title="PCA — GSE125583 por sexo",subtitle="Exploração de possível estrutura associada ao sexo",
       x=axis1,y=axis2,color="Sexo")+qc_theme()
save_gg(file.path(qdir,"PCA_GSE125583_sex.png"),p,7.5,6)
p <- ggplot(d,aes(PC1,PC2,color=age))+geom_point(size=2.4,alpha=.8)+
  scale_color_viridis_c(option="viridis",na.value="#9E9E9E")+
  labs(title="PCA — GSE125583 por idade",subtitle="Exploração de possível estrutura associada à idade",
       x=axis1,y=axis2,color="Idade")+qc_theme()
save_gg(file.path(qdir,"PCA_GSE125583_age.png"),p,7.5,6)
cat("PASS: três vistas da PCA GSE125583 (variância:",format_num(v[1]),format_num(v[2]),"%)\n")
rm(z,vsd,fit,d,p); invisible(gc())

# ROSMAP: os dois DDS, a matriz VST e as listas de genes existem no disco.
# plotMA/plotDispEsts não reestimam o modelo; resultados extraídos do DDS salvo.
rfig <- file.path(ros,"figures/deseq2")
rmeta <- read_table(file.path(ros,"metadata/metadata_ROSMAP.tsv"))
rmat <- read_object(file.path(ros,"qc/vst_ROSMAP_filtered.rds"))
stopifnot(is.matrix(rmat), !anyDuplicated(rownames(rmat)),
          !anyDuplicated(rmeta$sample_id), identical(colnames(rmat),rmeta$sample_id),
          all(c("group","sequencingBatch") %in% names(rmeta)))
# Mantém a paleta de grupo e a ordem das anotações originais.
ann <- annotation_group(rmeta,"AD")
ann[["Lote de sequenciamento"]] <- factor(rmeta$sequencingBatch)
for (mode in c("main","adjusted")) {
  model_label <- if (mode=="main") "modelo principal" else "modelo ajustado"
  dds <- read_object(file.path(ros,"deseq2",paste0("ROSMAP_dds_",mode,".rds")))
  stopifnot(inherits(dds,"DESeqDataSet"))
  if (mode=="main") {
    res <- results(dds,contrast=c("group_factor","AD","Control"),alpha=.05)
    save_base(file.path(rfig,"MA_ROSMAP.png"),function() {
      plotMA(res,alpha=.05,ylim=c(-5,5),main="ROSMAP — Gráfico MA (AD versus controle)",
             xlab="Contagens médias normalizadas",ylab="log2FC")
      abline(h=c(-.58,.58),lty=2)
    },9,7)
  }
  save_base(file.path(rfig,paste0("dispersion_ROSMAP_",mode,".png")),function() {
    plotDispEsts(dds,legend=FALSE,xlab="Contagens médias normalizadas",ylab="Dispersão")
    title(main=paste0("ROSMAP — Dispersões DESeq2 | ",model_label))
    legend("bottomright",c("Por gene","Ajustada","Final"),pch=16,
           col=c("black","red","dodgerblue"),bg="white")
  },9,7)
  suffix <- if (mode=="main") "" else "_adjusted"
  genes <- read_table(file.path(ros,"deseq2",paste0("ROSMAP_top_genes_for_heatmap",suffix,".tsv")))
  ids <- as.character(genes$GeneID)
  stopifnot(length(ids)>=2L,length(ids)<=50L,!anyDuplicated(ids),all(ids %in% rownames(rmat)),
            all(genes$DEG), all(!is.na(genes$plot_label)))
  mat <- rmat[ids,,drop=FALSE]
  s <- apply(mat,1,sd); keep <- is.finite(s)&s>0
  mat <- mat[keep,,drop=FALSE]
  stopifnot(nrow(mat)>=2L)
  rownames(mat) <- make.unique(as.character(genes$plot_label[keep]))
  h <- function() pheatmap_cairo(mat,scale="row",annotation_col=ann,cluster_rows=TRUE,cluster_cols=TRUE,
                show_colnames=FALSE,show_rownames=TRUE,border_color=NA,fontsize=12,fontsize_row=11,
                main=paste0("ROSMAP — DEGs principais | ",model_label),
                annotation_colors=annotation_palette("AD"))
  save_heatmap(file.path(rfig,paste0("heatmap_ROSMAP_top50_primary",suffix,".png")),h,12,
               max(8,min(14,4+.32*nrow(mat))))
  cat("PASS: gráficos de dispersão e heatmap ROSMAP",mode,"(objetos armazenados).\n")
  rm(dds,mat,h); if (exists("res",inherits=FALSE)) rm(res); invisible(gc())
}
rm(rmat,ann); invisible(gc())
} # fim do bloco das 11 figuras

# Recuperação OPCIONAL: somente os três DDS principais não armazenados.
# O ajuste se dá exclusivamente em memória. Compara todos os genes, todos os
# campos numéricos padrão de DESeq2, máscaras NA e a classificação principal.
# A auditoria geral de reprodução permanece inalterada. A recuperação de
# insumos gráficos tem um teste próprio, com tolerância estrita por padrão.
# A opção explícita --allow-visual-tolerance amplia SOMENTE o termo absoluto.
# Os DDS/VST históricos não estão disponíveis: este teste não prova igualdade
# das matrizes VST nem do agrupamento original.
fit_audit <- data.table()
fit_audit_path <- file.path(stage,"fit_recovery_audit.tsv")
if (recover) writeLines(capture.output(sessionInfo()),file.path(stage,"fit_recovery_sessionInfo.txt"))
check_fit <- function(res, hist, id_field, class_field, dataset) {
  keys <- as.character(hist[[id_field]])
  stopifnot(length(keys)==nrow(res), !anyNA(keys), !anyDuplicated(keys),
            !anyDuplicated(rownames(res)), setequal(keys,rownames(res)))
  a <- as.data.frame(res)[keys,,drop=FALSE]
  records <- list()
  for (f in c("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")) {
    stopifnot(f %in% names(hist), is.numeric(hist[[f]]), is.numeric(a[[f]]))
    x <- hist[[f]]; y <- a[[f]]
    na_mismatch <- sum(xor(is.na(x),is.na(y)))
    common <- !is.na(x)&!is.na(y)
    nonfinite <- sum(common & (!is.finite(x)|!is.finite(y)))
    keep <- common & is.finite(x)&is.finite(y)
    delta <- abs(x[keep]-y[keep])
    scale <- pmax(abs(x[keep]),abs(y[keep]))
    strict <- 1e-10+1e-10*scale
    visual <- 1e-8+1e-10*scale
    sign_changes <- if (f=="log2FoldChange") sum(sign(x[keep])!=sign(y[keep])) else 0L
    threshold_changes <- if (f %in% c("pvalue","padj")) {
      sum((x[keep]<.05)!=(y[keep]<.05) | (x[keep]<=.05)!=(y[keep]<=.05))
    } else if (f=="log2FoldChange") {
      sum((abs(x[keep])>.58)!=(abs(y[keep])>.58) |
          (abs(x[keep])>1)!=(abs(y[keep])>1))
    } else 0L
    strict_n <- sum(delta>strict)
    visual_n <- sum(delta>visual)
    structural_ok <- na_mismatch==0L && nonfinite==0L && any(keep)
    decisions_ok <- sign_changes==0L && threshold_changes==0L
    status <- if (!structural_ok || !decisions_ok || visual_n>0L) "FAIL" else
      if (strict_n==0L) "PASS_STRICT" else
        if (allow_visual_tolerance) "PASS_VISUAL_TOLERANCE" else "FAIL_STRICT"
    records[[f]] <- data.table(dataset=dataset,field=f,genes=length(keys),
      compared=sum(keep),max_abs_difference=if(length(delta)) max(delta) else NA_real_,
      strict_exceeded=strict_n,visual_exceeded=visual_n,na_mismatch=na_mismatch,
      nonfinite=nonfinite,sign_changes=sign_changes,threshold_changes=threshold_changes,
      classification_changes=0L,stored_classification_mismatch=0L,status=status)
  }
  # Revalidar as três classificações a partir dos resultados históricos e recuperados.
  classify <- function(d,p_field,lfc) {
    !is.na(d[[p_field]]) & d[[p_field]]<.05 &
      !is.na(d$log2FoldChange) & abs(d$log2FoldChange)>lfc
  }
  classification_checks <- list(
    primary=list(p="padj",lfc=.58,stored=class_field),
    sensitivity=list(p="padj",lfc=1,stored=if(dataset=="GSE125583") "is_sensitivity" else "DEG_sensitivity"),
    nominal=list(p="pvalue",lfc=1,stored=if(dataset=="GSE125583") "is_article_like" else NA_character_)
  )
  for (nm in names(classification_checks)) {
    rule <- classification_checks[[nm]]
    old <- classify(hist,rule$p,rule$lfc)
    new <- classify(a,rule$p,rule$lfc)
    changed <- sum(old!=new)
    stored_ok <- TRUE
    if (!is.na(rule$stored)) {
      stopifnot(rule$stored %in% names(hist))
      stored_ok <- identical(as.logical(hist[[rule$stored]]),old)
    }
    records[[nm]] <- data.table(dataset=dataset,field=paste0("classification_",nm),
      genes=length(keys),compared=length(keys),max_abs_difference=NA_real_,
      strict_exceeded=0L,visual_exceeded=0L,na_mismatch=0L,nonfinite=0L,
      sign_changes=0L,threshold_changes=0L,classification_changes=changed,
      stored_classification_mismatch=as.integer(!stored_ok),status=if(changed==0L && stored_ok) "PASS_STRICT" else "FAIL")
  }
  diagnostic <- rbindlist(records)
  diagnostic[, `:=`(strict_abs_tolerance=1e-10, relative_tolerance=1e-10,
                    visual_abs_tolerance=1e-8,
                    applied_abs_tolerance=if (allow_visual_tolerance) 1e-8 else 1e-10)]
  fit_audit <<- rbindlist(list(fit_audit,diagnostic),use.names=TRUE,fill=TRUE)
  fwrite(fit_audit,fit_audit_path,sep="\t",na="NA")
  print(diagnostic[,.(dataset,field,max_abs_difference,strict_exceeded,visual_exceeded,
                      classification_changes,status)])
  if (any(!diagnostic$status %in% c("PASS_STRICT","PASS_VISUAL_TOLERANCE"))) {
    stop(dataset,": recuperação não aprovada. Consulte ",fit_audit_path,
         ". Nenhuma figura oficial será publicada.")
  }
  cat("PASS: modelo principal recuperado e conferido com todos os genes de",dataset,"\n")
}
if (recover) for (dataset in recover_datasets) {
  is_gse <- dataset=="GSE125583"
  base <- if (is_gse) gse else core
  z <- read_cohort(dataset,is_gse)
  hist <- read_table(file.path(base,"deseq2",paste0(dataset,"_deseq2_results.tsv")))
  id_field <- if (is_gse) "GeneID" else "gene_id"
  class_field <- if (is_gse) "is_primary" else "DEG"
  dds <- DESeq(make_dds(z),quiet=TRUE)
  res <- results(dds,contrast=c("group",z$disease,"Control"),alpha=.05,independentFiltering=TRUE)
  check_fit(res,hist,id_field,class_field,dataset)
  if (is_gse) {
    top <- read_table(file.path(gse,"deseq2/GSE125583_DEG_primary.tsv"))
    top <- head(top,50L)
    stopifnot(nrow(top)>=2L,all(top$is_primary))
    ids <- as.character(top$GeneID)
    v <- assay(vst_gse(dds,FALSE))
    stopifnot(all(ids %in% rownames(v)),!anyDuplicated(ids))
    mat <- v[ids,,drop=FALSE]
    syms <- as.character(top$Symbol)
    syms[is.na(syms)|trimws(syms)==""] <- ids[is.na(syms)|trimws(syms)==""]
    rownames(mat) <- make.unique(syms)
    a <- annotation_group(z$meta,"AD")[colnames(mat),,drop=FALSE]
    h <- function() pheatmap_cairo(mat,scale="row",annotation_col=a,annotation_colors=annotation_palette("AD"),
                  cluster_rows=TRUE,cluster_cols=TRUE,show_colnames=FALSE,show_rownames=TRUE,
                  border_color=NA,fontsize=11,fontsize_row=10,
                  main=paste0(nrow(mat)," principais DEGs — AD"))
    save_heatmap(file.path(gse,"figures/deseq2/heatmap_GSE125583_top50_primary.png"),h,11,12)
  } else {
    top <- read_table(file.path(core,"deseq2",paste0(dataset,"_DEGs.tsv")))
    setorder(top,padj,-abs_log2FoldChange,na.last=TRUE); top <- head(top,50L)
    ids <- as.character(top$gene_id)
    v <- assay(varianceStabilizingTransformation(dds,blind=FALSE))
    stopifnot(length(ids)>=2L,all(ids %in% rownames(v)),!anyDuplicated(ids),all(top$DEG))
    mat <- t(scale(t(v[ids,,drop=FALSE])))
    keep <- apply(mat,1,function(x) all(is.finite(x)))
    mat <- mat[keep,,drop=FALSE]; stopifnot(nrow(mat)>=2L)
    labels <- as.character(top$plot_label[keep]); ids <- ids[keep]
    dup <- duplicated(labels)|duplicated(labels,fromLast=TRUE)
    labels[dup] <- paste0(labels[dup]," [",ids[dup],"]")
    rownames(mat) <- labels
    h <- function() pheatmap_cairo(mat,annotation_col=annotation_group(z$meta,dataset),
                  annotation_colors=annotation_palette(dataset),cluster_rows=TRUE,cluster_cols=TRUE,
                  show_rownames=TRUE,show_colnames=FALSE,fontsize=11,
                  fontsize_row=if(nrow(mat)>35) 9.5 else 11,fontsize_col=10,
                  main=paste0(nrow(mat)," principais DEGs — ",dataset),border_color=NA)
    save_heatmap(file.path(core,"figures",dataset,"heatmap_top50_DEGs.png"),h,
                 max(10.5,min(13,8.5+.055*ncol(mat))),max(8,min(14.5,4.5+.22*nrow(mat))))
  }
  rm(z,hist,dds,res,top,v,mat,h); invisible(gc())
}

expected <- (if (recover_only) 0L else 11L) + length(recover_datasets)
stopifnot(length(paths)==2L*expected,!anyDuplicated(paths),all(file.exists(file.path(stage,paths))),
          all(file.info(file.path(stage,paths))$size>100),
          identical(md5_before,unname(tools::md5sum(inputs))))
fwrite(data.table(path=paths),file.path(stage,"manifest.tsv"),sep="\t")
fwrite(data.table(path=inputs,md5=md5_before),file.path(stage,"input_md5.tsv"),sep="\t")
cat("PASS: insumos científicos preservados (MD5).\n")
cat("PASS:",expected,"pares PNG/PDF produzidos em",stage,"\n")
if (publish) {
  stopifnot(all(file.exists(paths)),all(file.info(paths)$size>100))
  dir.create("backups",showWarnings=FALSE)
  backup <- tempfile("phase01_pca_heatmaps_",tmpdir="backups")
  dir.create(backup)
  for (path in paths) {
    dest <- file.path(backup,path)
    dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
    if (!file.copy(path,dest,overwrite=FALSE,copy.date=TRUE)) stop("Falha no backup de ",path)
  }
  stopifnot(identical(unname(tools::md5sum(paths)),unname(tools::md5sum(file.path(backup,paths)))))
  ok <- tryCatch(all(file.copy(file.path(stage,paths),paths,overwrite=TRUE)) &&
    identical(unname(tools::md5sum(file.path(stage,paths))),unname(tools::md5sum(paths))),error=function(e) FALSE)
  if (!ok) {
    restored <- file.copy(file.path(backup,paths),paths,overwrite=TRUE,copy.date=TRUE)
    stop("Falha de publicação. Restauração: ",all(restored),". Backup: ",backup)
  }
  cat("PASS: somente os",length(paths),"arquivos publicados. Backup:",backup,"\n")
} else cat("Nenhuma figura oficial alterada (modo staging).\n")
if (!recover) cat("Três heatmaps históricos preservados. Use --recover-heatmaps para recuperar os modelos em memória.\n")
if (recover_only) cat("Modo isolado: somente ",recover_datasets,
  "; nenhuma outra figura oficial foi modificada.\n",sep="")
