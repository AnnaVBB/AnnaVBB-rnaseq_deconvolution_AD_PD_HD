#!/usr/bin/env Rscript
# Renderizacao read-only. Nao executa DESeq2, deconvolucao ou MCMC.
args <- commandArgs(trailingOnly=TRUE)
get_arg <- function(k,default=NULL){
  at<-which(args==k)
  if(length(at)!=1L || at==length(args))return(default)
  args[at+1L]
}
root<-normalizePath(get_arg('--root','.'),mustWork=TRUE)
one<-get_arg('--one','all')
out_arg<-get_arg('--out',NULL)
out_dir<-get_arg('--out-dir',NULL)
if(!is.null(out_arg)&&!is.null(out_dir))stop('Use somente --out ou --out-dir')
reports<-list(
 phase01=list(rmd='scripts/reports/01_phase01_complete.Rmd',out='results/reports/01_phase01_complete.html'),
 cohort_ad=list(rmd='scripts/reports/02_ad_cohort_evaluation.Rmd',out='results/reports/02_ad_cohort_evaluation.html'),
 phase02=list(rmd='scripts/reports/03_cellular_deconvolution.Rmd',out='results/reports/03_cellular_deconvolution.html')
)
if(!requireNamespace('rmarkdown',quietly=TRUE) || !requireNamespace('knitr',quietly=TRUE))
 stop('Para renderizar: instalar rmarkdown e knitr; sugerido auditar no renv.')
if(!rmarkdown::pandoc_available()) stop('Pandoc não encontrado. Verifique Rscript e o ambiente ativo.')
if(!one%in%c('all',names(reports)))stop('Alvo invalido: ',one)
if(!is.null(out_arg) && one=='all')stop('--out somente com --one')
setwd(root)
for(key in if(one=='all')names(reports) else one){
  meta<-reports[[key]]
  input<-normalizePath(file.path(root,meta$rmd),mustWork=TRUE)
  dest<-if(!is.null(out_arg))out_arg else if(!is.null(out_dir))file.path(out_dir,basename(meta$out)) else meta$out
  dest<-if(grepl('^/',dest))dest else file.path(root,dest)
  dest<-file.path(normalizePath(dirname(dest),mustWork=FALSE),basename(dest))
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  message('REPORT START: ',key,' -> ',dest)
  render_args<-list(input=input,
    output_format='html_document',output_file=basename(dest),
    output_dir=dirname(dest),params=list(project_root=root),
    knit_root_dir=root,envir=new.env(parent=globalenv()),quiet=TRUE,clean=TRUE)
  do.call(rmarkdown::render,render_args)
  if(!file.exists(dest) || file.info(dest)$size < 2000L)stop('Relatorio ausente/vazio: ',dest)
  message('REPORT PASS: ',key,' | ',round(file.info(dest)$size/1024/1024,2),' MiB')
}
