#!/usr/bin/env Rscript
# bMIND: read-only exploratory displays of historical 12–12f outputs.
# Does not load MIND, does not run MCMC and never rewrite historical results.
suppressPackageStartupMessages({
  if (!requireNamespace('data.table', quietly=TRUE) || !requireNamespace('ggplot2', quietly=TRUE))
    stop('Install data.table and ggplot2 before rendering')
  library(data.table); library(ggplot2)
})
old_root <- 'results/deconvolution/bMIND_pilot'
out <- 'results/phase02/bMIND_pilot/figures'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
manifest <- list()
add <- function(stage, label, source, png='', pdf='', state, reason='') {
  manifest[[length(manifest)+1L]] <<- data.table(stage=stage, figure=label, source=source,
    png=png, pdf=pdf, status=state, reason=reason)
}
find_latest <- function(stage, fname) {
  d <- file.path(old_root, stage)
  if (!dir.exists(d)) return(NULL)
  p <- list.files(d,pattern=paste0('^',fname,'$'),recursive=TRUE,full.names=TRUE)
  if (!length(p)) return(NULL)
  p <- p[file.info(p)$size > 0]
  if (!length(p)) return(NULL)
  # Prefer explicit run directories; stable latest by modification time, then lexical path.
  p <- p[order(file.info(p)$mtime, p, decreasing=TRUE)]
  p[[1L]]
}
load_file <- function(stage, fname, required) {
  p <- find_latest(stage,fname)
  if (is.null(p)) return(list(df=NULL,path='',reason='Historical TSV not available'))
  d <- tryCatch(fread(p),error=function(e)e)
  if (inherits(d,'error')) return(list(df=NULL,path=p,reason=conditionMessage(d)))
  if (!all(required %in% names(d))) return(list(df=NULL,path=p,
    reason=paste('Missing columns:',paste(setdiff(required,names(d)),collapse=', '))))
  list(df=d,path=p,reason='')
}
cell_palette <- c(Ex='#0072B2',In='#D55E00',Ast='#009E73',Oli='#CC79A7',
                  Opc='#E69F00',Mic='#56B4E9',End='#7F3C8D',Per='#8C564B')
base_theme <- function() theme_bw(base_size=15)+theme(
  plot.title=element_text(face='bold',size=16),panel.grid.minor=element_blank(),
  legend.position='bottom',plot.margin=margin(12,18,12,12))
export <- function(stage, name, p, src, width=11, height=7) {
  png <- file.path(out,paste0(name,'.png'))
  pdf <- file.path(out,paste0(name,'.pdf'))
  ggplot2::ggsave(png,p,width=width,height=height,units='in',dpi=600,
    limitsize=FALSE,bg='white')
  ggplot2::ggsave(pdf,p,width=width,height=height,units='in',device='pdf',
    limitsize=FALSE,bg='white',useDingbats=FALSE)
  add(stage,name,src,png,pdf,'GENERATED','')
}
# 12: input-fraction readiness is a diagnostic, NOT a claim of MCMC convergence.
x <- load_file('12','12_fraction_readiness.tsv',c('cell_type','mean_fraction','fraction_exact_zero'))
if (is.null(x$df)) add('12','12_fraction_readiness',x$path,state='SKIP',reason=x$reason) else {
  d <- copy(x$df); d[,mean_pct:=100*as.numeric(mean_fraction)]
  d <- d[cell_type %in% names(cell_palette) & is.finite(mean_pct)]
  if (!nrow(d)) add('12','12_fraction_readiness',x$path,state='SKIP',reason='No eligible cell types') else {
    d[,cell_type:=factor(cell_type,levels=names(cell_palette))]
    p <- ggplot(d,aes(cell_type,mean_pct,fill=cell_type))+geom_col(width=.72,color='#262626')+
      geom_hline(yintercept=5,linetype='dashed',color='#555555')+
      scale_fill_manual(values=cell_palette,drop=FALSE)+guides(fill='none')+
      labs(title='bMIND pilot: fractions supplied to the model',
           subtitle='Historical inputs; dashed line marks 5% mean RNA fraction',
           x='Cell type',y='Mean estimated RNA fraction (%)')+base_theme()
    export('12','12_fraction_readiness',p,x$path,11,7)
  }
}
# 12b/12c diagnostics: classic Rhat, ESS; no cutoff-based convergence claim.
for (st in c('12b','12c')) {
  x <- load_file(st,paste0(st,'_diagnostics.tsv'),c('gene','component','rhat_classic','ess_combined'))
  name <- paste0(st,'_mcmc_diagnostics')
  if (is.null(x$df)) {add(st,name,x$path,state='SKIP',reason=x$reason);next}
  d <- copy(x$df);d[,rhat_classic:=as.numeric(rhat_classic)]
  d[,ess_combined:=as.numeric(ess_combined)]
  d <- d[is.finite(rhat_classic) & is.finite(ess_combined) & ess_combined>0]
  if (!nrow(d)) {add(st,name,x$path,state='SKIP',reason='No finite diagnostics');next}
  p <- ggplot(d,aes(rhat_classic,ess_combined,color=component))+geom_point(alpha=.42,size=1.7)+
       geom_vline(xintercept=1.01,linetype='dashed')+scale_y_log10()+
       labs(title=paste('bMIND',st,'— MCMC diagnostics'),subtitle='Classic Rhat and combined ESS; diagnostic only',
            x='Classic potential scale-reduction factor (Rhat)',y='Combined effective sample size (log scale)',color='Component')+base_theme()
  export(st,name,p,x$path,12,7)
}
# 12d: exploratory residual-prior configurations; display available chain residual summaries.
for (st in c('12d','12e','12f')) {
  x <- load_file(st,paste0(st,'_residual.tsv'),c('gene','model','median'))
  name <- paste0(st,'_residual_median')
  if (is.null(x$df)) {add(st,name,x$path,state='SKIP',reason=x$reason);next}
  d <- copy(x$df);d[,median:=suppressWarnings(as.numeric(median))];d<-d[is.finite(median)]
  if (!nrow(d)) {add(st,name,x$path,state='SKIP',reason='No finite residual summaries');next}
  p <- ggplot(d,aes(model,median,group=interaction(gene,model)))+
    geom_boxplot(outlier.shape=NA,fill='#D8D8D8',color='#3B3B3B',width=.56)+
    geom_point(position=position_jitter(width=.12,height=0),alpha=.7,size=2,color='#525252')+
    labs(title=paste('bMIND',st,'— residual variance sensitivity'),
         subtitle='Experimental priors; each point is one gene/chain summary',
         x='Prior configuration',y='Median posterior residual variance')+base_theme()
  export(st,name,p,x$path,12,7)
}
# 12e/12f: rank-normalized Rhat, ESS and MCSE summaries from stored diagnostics.
for (st in c('12e','12f')) {
  x <- load_file(st,paste0(st,'_diagnostics.tsv'),c('gene','component','rhat','ess_bulk'))
  name <- paste0(st,'_convergence_screen')
  if (is.null(x$df)) {add(st,name,x$path,state='SKIP',reason=x$reason);next}
  d<-copy(x$df);d[,rhat:=suppressWarnings(as.numeric(rhat))];d[,ess_bulk:=suppressWarnings(as.numeric(ess_bulk))]
  d<-d[is.finite(rhat)&is.finite(ess_bulk)&ess_bulk>0]
  if (!nrow(d)) {add(st,name,x$path,state='SKIP',reason='No finite diagnostics');next}
  p<-ggplot(d,aes(rhat,ess_bulk,color=component))+geom_point(alpha=.45,size=1.6)+
      geom_vline(xintercept=1.01,linetype='dashed')+
      geom_hline(yintercept=400,linetype='dotted')+scale_y_log10()+
      labs(title=paste('bMIND',st,'— posterior diagnostic screen'),
           subtitle='Descriptive thresholds only; not a biological validation',
           x='Rank-normalized Rhat',y='Bulk ESS (log scale)',color='Component')+base_theme()
  export(st,name,p,x$path,12,7)
}
# 12f: stratified gene panel - discrete bins used during technical selection.
x<-load_file('12f','12f_stratified_panel.tsv',c('expression_bin','variability_bin'))
if (is.null(x$df)) add('12f','12f_stratified_panel',x$path,state='SKIP',reason=x$reason) else {
  d<-copy(x$df);d[,expression_bin:=factor(expression_bin,levels=1:3)];d[,variability_bin:=factor(variability_bin,levels=1:3)]
  if (!nrow(d)) add('12f','12f_stratified_panel',x$path,state='SKIP',reason='Empty panel') else {
    z<-d[,.(n=.N),by=.(expression_bin,variability_bin)]
    p<-ggplot(z,aes(expression_bin,variability_bin,fill=n))+
      geom_tile(color='white',linewidth=1)+geom_text(aes(label=n),size=7)+
      scale_fill_gradient(low='#E7E7E7',high='#656565')+
      coord_equal()+labs(title='bMIND 12f: technical panel stratification',
        subtitle='Expression tertile × variability tertile; counts are selected genes',
        x='Expression tertile',y='Variability tertile',fill='Genes')+base_theme()
    export('12f','12f_stratified_panel',p,x$path,9,7)
  }
}
# Always publish a manifest with explicit missing/skip provenance.
report<-rbindlist(manifest,fill=TRUE)
fwrite(report,file.path(out,'12_figure_manifest.tsv'),sep='\t',quote=FALSE,na='')
cat('bMIND exploratory figures:',sum(report$status=='GENERATED'),'generated,',sum(report$status=='SKIP'),'SKIP\n')
cat('No MCMC was executed. SKIP does not imply failure of the historical study.\n')
