#!/usr/bin/env Rscript
# bMIND: read-only exploratory displays of historical 12–12f outputs.
# v2: explicit gene/chain-level residual summaries; complete 12f subtitle.
# Does not load MIND, does not run MCMC and never rewrite historical results.
suppressPackageStartupMessages({
  if (!requireNamespace('data.table', quietly=TRUE) || !requireNamespace('ggplot2', quietly=TRUE))
    stop('Install data.table and ggplot2 before rendering')
  library(data.table); library(ggplot2)
})
# Os rótulos científicos são UTF-8; não aceitar uma sessão com codificação incompatível.
if (!isTRUE(l10n_info()[["UTF-8"]]) || !capabilities("cairo")) {
  stop("As figuras em português exigem uma sessão UTF-8 e suporte a Cairo.")
}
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
  plot.title=element_text(face='bold',size=16),
  plot.subtitle=element_text(size=12,lineheight=1.1),panel.grid.minor=element_blank(),
  legend.position='bottom',plot.margin=margin(12,18,12,12))
export <- function(stage, name, p, src, width=11, height=7) {
  png <- file.path(out,paste0(name,'.png'))
  pdf <- file.path(out,paste0(name,'.pdf'))
  ggplot2::ggsave(png,p,width=width,height=height,units='in',dpi=600,
    limitsize=FALSE,bg='white',device='png',type='cairo')
  ggplot2::ggsave(pdf,p,width=width,height=height,units='in',device=grDevices::cairo_pdf,
    limitsize=FALSE,bg='white')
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
      labs(title='Piloto do bMIND: frações de entrada do modelo',
           subtitle='Entradas históricas. Linha tracejada indica 5% da fração média de RNA',
           x='Tipo celular',y='Fração média estimada de RNA (%)')+base_theme()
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
       labs(title=paste('bMIND',st,'— diagnósticos de MCMC'),subtitle='R-hat clássico e ESS combinado para fins diagnósticos',
            x='Fator potencial de redução de escala (R-hat clássico)',y='Tamanho efetivo combinado da amostra (escala logarítmica)',color='Componente')+base_theme()
  export(st,name,p,x$path,12,7)
}
# 12d-12f: residual summaries are ONE ROW PER GENE x PRIOR x MCMC CHAIN.
# The old aes(group=interaction(gene,model)) drew several unlabeled boxplots at
# the same x position, which was misleading. Show gene identity explicitly.
for (st in c('12d','12e','12f')) {
  x <- load_file(st,paste0(st,'_residual.tsv'),c('gene','model','chain','median'))
  name <- paste0(st,'_residual_median')
  if (is.null(x$df)) {add(st,name,x$path,state='SKIP',reason=x$reason);next}
  d <- copy(x$df)
  d[, median := suppressWarnings(as.numeric(median))]
  d <- d[is.finite(median) & !is.na(gene) & !is.na(model) & !is.na(chain)]
  if (!nrow(d)) {add(st,name,x$path,state='SKIP',reason='No finite residual summaries');next}
  if (anyDuplicated(d[,.(gene,model,chain)])) {
    stop('Duplicate gene x prior x chain rows in: ', x$path)
  }
  d[,gene:=as.character(gene)]
  d[,model:=as.character(model)]
  if (st == '12d') {
    # Across genes, prior comparisons should not superimpose gene-specific boxes.
    d[,model:=factor(model,levels=unique(c('original','R_nu0002','R_nu002',model)))]
    p <- ggplot(d,aes(x=model,y=median,group=model))+
      geom_boxplot(outlier.shape=NA,fill='#D8D8D8',color='#3B3B3B',width=.52)+
      geom_point(position=position_jitter(width=.09,height=0,seed=1204),
                 alpha=.70,size=2,color='#525252')+
      facet_wrap(~gene,nrow=1,scales='fixed')+
      scale_x_discrete(labels=function(x) ifelse(x=='original','Original',x))+
      labs(title='bMIND 12d — sensibilidade à distribuição a priori da variância residual',
           subtitle='Cada painel representa um gene. Pontos indicam medianas a posteriori por cadeia',
           x='Configuração a priori da variância residual',
           y='Mediana a posteriori da variância residual')+
      base_theme()+theme(axis.text.x=element_text(angle=25,hjust=1))
    export(st,name,p,x$path,14,7)
  } else {
    # Only R_nu002 is present in 12e and 12f: the boxes are GENE-specific,
    # not comparisons of priors. Each dot corresponds to one chain.
    d[,gene:=factor(gene,levels=unique(gene))]
    n_prior <- uniqueN(d$model)
    if (n_prior != 1L) {
      stop('Expected one prior configuration in ',st,'; found ',n_prior)
    }
    prior_name <- unique(d$model)[[1L]]
    p <- ggplot(d,aes(x=gene,y=median,group=gene))+
      geom_boxplot(outlier.shape=NA,fill='#D8D8D8',color='#3B3B3B',width=.52)+
      geom_point(position=position_jitter(width=.12,height=0,seed=1205),
                 alpha=.78,size=2,color='#525252')+
      labs(title=paste('bMIND',st,'— variância residual por gene'),
           subtitle=paste0('Distribuição a priori: ',prior_name,
             '. Cada ponto representa uma cadeia de MCMC\nCaixas resumem as cadeias por gene'),
           x='Gene (piloto técnico)',y='Mediana a posteriori da variância residual')+
      base_theme()+theme(axis.text.x=element_text(angle=45,hjust=1))
    export(st,name,p,x$path,if(st=='12f') 15 else 12,7.5)
  }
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
      labs(title=paste('bMIND',st,'— avaliação diagnóstica a posteriori'),
           subtitle='Limiares descritivos. Não constituem validação biológica',
           x='R-hat normalizado por postos',y='ESS da parte central da distribuição (escala logarítmica)',color='Componente')+base_theme()
  export(st,name,p,x$path,12,7)
}
# 12f: stratified gene panel - discrete bins used during technical selection.
x<-load_file('12f','12f_stratified_panel.tsv',c('expression_bin','variability_bin'))
if (is.null(x$df)) add('12f','12f_stratified_panel',x$path,state='SKIP',reason=x$reason) else {
  d<-copy(x$df);d[,expression_bin:=factor(expression_bin,levels=1:3)];d[,variability_bin:=factor(variability_bin,levels=1:3)]
  if (!nrow(d)) add('12f','12f_stratified_panel',x$path,state='SKIP',reason='Empty panel') else {
    z<-d[,.(n=.N),by=.(expression_bin,variability_bin)]
    # Make subtitle a two-line sentence, widen the canvas, and remove the
    # redundant legend (all cells can show their selected-gene counts directly).
    p<-ggplot(z,aes(expression_bin,variability_bin))+
      geom_tile(fill='#BAC0C6',color='white',linewidth=1.1)+
      geom_text(aes(label=n),size=7,color='#111111')+
      scale_x_discrete(drop=FALSE)+scale_y_discrete(drop=FALSE)+
      coord_equal()+
      labs(title='bMIND 12f — estratificação do painel técnico',
        subtitle=paste0('Tercis de expressão × tercis de variabilidade dentro de cada tercil de expressão\n',
                        'Contagens indicam genes selecionados (total n = ',nrow(d),')'),
        x='Tercil de expressão',y='Tercil de variabilidade')+
      base_theme()+theme(plot.subtitle=element_text(size=13,lineheight=1.1),
                         plot.margin=margin(18,22,18,22))
    export('12f','12f_stratified_panel',p,x$path,12,8)
  }
}
# Always publish a manifest with explicit missing/skip provenance.
report<-rbindlist(manifest,fill=TRUE)
fwrite(report,file.path(out,'12_figure_manifest.tsv'),sep='\t',quote=FALSE,na='')
cat('bMIND exploratory figures:',sum(report$status=='GENERATED'),'generated,',sum(report$status=='SKIP'),'SKIP\n')
cat('No MCMC was executed. SKIP does not imply failure of the historical study.\n')
