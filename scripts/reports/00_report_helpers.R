# Funcoes comuns dos tres relatorios analiticos (sem alterar resultados).
# Executar sempre a partir da raiz do repositório, via render_tcc_reports.R.
options(stringsAsFactors=FALSE)
TCC_REPORT_ROOT <- normalizePath(getwd(),winslash='/',mustWork=TRUE)
TCC_REPORT_COLORS <- list(disease=c(AD='#7B2CBF',PD='#E75480',HD='#277DA1'),
  methods=c(dtangle='#264653',BisqueRNA='#B5179E',MuSiC2='#F77F00'))

rpt_path <- function(p) file.path(TCC_REPORT_ROOT,p)
rpt_exists <- function(p) file.exists(rpt_path(p)) && !is.na(file.info(rpt_path(p))$size) && file.info(rpt_path(p))$size > 0
rpt_required <- function(paths) {
  absent <- paths[!vapply(paths,rpt_exists,logical(1))]
  if (length(absent)) stop('Arquivos essenciais nao encontrados/vazios:\n',paste(' - ',absent,collapse='\n'),
    '\nCorrija os resultados de origem; nao substitua dados faltantes por numeros ilustrativos.')
  invisible(TRUE)
}
rpt_read <- function(path) {
  if (!rpt_exists(path)) return(NULL)
  p<-rpt_path(path)
  z<-tryCatch({
    if(requireNamespace('data.table',quietly=TRUE)) as.data.frame(data.table::fread(p,sep='\t',na.strings=c('NA','NaN','','NULL'),showProgress=FALSE))
    else read.delim(p,sep='\t',check.names=FALSE,quote='',comment.char='',na.strings=c('NA','','NaN','NULL'))
  },error=function(e){warning('Falha ao ler ',path,': ',conditionMessage(e));NULL})
  z
}
rpt_num <- function(x,digits=3) ifelse(is.na(x),'NA',format(round(as.numeric(x),digits),nsmall=0,decimal.mark=',',big.mark='.',trim=TRUE))
rpt_escape <- function(x) {
  x<-gsub('&','&amp;',as.character(x),fixed=TRUE)
  x<-gsub('<','&lt;',x,fixed=TRUE)
  x<-gsub('>','&gt;',x,fixed=TRUE)
  x
}
rpt_missing <- function(p) {
  cat(sprintf('\n<div class="tcc-warning"><strong>Dados não disponíveis nesta execução.</strong> O arquivo <code>%s</code> não foi encontrado. Esta seção não é interpretada sem a tabela correspondente.</div>\n\n',rpt_escape(p)))
}
rpt_table <- function(p,heading=NULL,columns=NULL,n=15L,filter=NULL) {
  if (!is.null(heading)) cat('\n#### ',heading,'\n\n',sep='')
  x<-rpt_read(p)
  if(is.null(x)){rpt_missing(p);return(invisible(NULL))}
  if(!is.null(filter)) x<-filter(x)
  if(!is.null(columns)) {
    found<-intersect(columns,names(x))
    if(length(found)) x<-x[,found,drop=FALSE]
  }
  if(nrow(x)==0L){cat('\n*Tabela sem registros no subconjunto apresentado.*\n\n');return(invisible(NULL))}
  for(j in names(x)){
    if(is.numeric(x[[j]])) x[[j]]<-ifelse(is.na(x[[j]]),'—',format(round(x[[j]],4),trim=TRUE,scientific=FALSE,decimal.mark=','))
    else {x[[j]]<-as.character(x[[j]]);x[[j]][is.na(x[[j]])]<-'—'}
  }
  shown<-head(x,n)
  cat(knitr::kable(shown,format='html',escape=TRUE,table.attr='class="table table-striped table-condensed"'),sep='\n')
  if(nrow(x)>n) cat(sprintf('\n\n*Exibindo %s de %s registros; consulte o TSV para a tabela integral.*\n',n,nrow(x)))
  cat(sprintf('\n<div class="tcc-source">Fonte: <code>%s</code> · %s registros no subconjunto.</div>\n\n',rpt_escape(p),nrow(x)))
  invisible(x)
}
rpt_figure <- function(p,caption=NULL){
  if(!rpt_exists(p)){rpt_missing(p);return(invisible(FALSE))}
  abs<-normalizePath(rpt_path(p),winslash='/',mustWork=TRUE)
  title<-if(is.null(caption)) tools::file_path_sans_ext(basename(p)) else caption
  cat(sprintf('\n<div class="tcc-figure-title">%s</div>\n\n',rpt_escape(title)))
  # A imagem sai como Markdown fora de HTML container, garantindo incorporacao
  # pelo Pandoc em relatorios self_contained gerados fora da pasta do Rmd.
  cat(sprintf('\n![%s](%s){width=96%%}\n\n',gsub('[^[:alnum:] _-]','',title),abs))
  cat(sprintf('\n<div class="tcc-figure-caption">Fonte: <code>%s</code>. Figura existente, sem recalcular valores.</div>\n\n',rpt_escape(p)))
  invisible(TRUE)
}
rpt_gallery <- function(dir,regex=NULL,n=5L,exclude=NULL){
  folder<-rpt_path(dir)
  if(!dir.exists(folder)){rpt_missing(paste0(dir,'/'));return(invisible(NULL))}
  p<-list.files(folder,pattern='\\.png$',full.names=FALSE,recursive=TRUE,ignore.case=TRUE)
  if(!is.null(regex))p<-p[grepl(regex,p,ignore.case=TRUE)]
  if(!is.null(exclude))p<-p[!grepl(exclude,p,ignore.case=TRUE)]
  p<-sort(unique(p))
  if(!length(p)){cat(sprintf('\n<div class="tcc-warning">Não foram encontrados PNGs na seleção <code>%s</code>.</div>\n\n',rpt_escape(dir)));return(invisible(NULL))}
  for(file in head(p,n))rpt_figure(file.path(dir,file))
  if(length(p)>n) cat(sprintf('\n*Seleção de %s/%s figuras; o conjunto integral permanece nos resultados.*\n\n',n,length(p)))
  invisible(p)
}
rpt_de_summary <- function(paths){
  stats<-lapply(names(paths),function(d){
    x<-rpt_read(paths[[d]])
    if(is.null(x))return(data.frame(coorte=d,n_testados=NA_integer_,n_nominal=NA_integer_,n_FDR=NA_integer_,n_FDR_efeito=NA_integer_))
    padj<-if('padj'%in%names(x)) suppressWarnings(as.numeric(x$padj)) else rep(NA_real_,nrow(x))
    pval<-if('pvalue'%in%names(x)) suppressWarnings(as.numeric(x$pvalue)) else rep(NA_real_,nrow(x))
    fc<-if('log2FoldChange'%in%names(x)) suppressWarnings(as.numeric(x$log2FoldChange)) else rep(NA_real_,nrow(x))
    data.frame(coorte=d,n_testados=sum(is.finite(pval)),n_nominal=sum(is.finite(pval)&pval<.05),
      n_FDR=sum(is.finite(padj)&padj<.05),n_FDR_efeito=sum(is.finite(padj)&padj<.05&is.finite(fc)&abs(fc)>0.58))
  })
  z<-do.call(rbind,stats)
  cat(knitr::kable(z,format='html',escape=TRUE,table.attr='class="table table-striped"'), '\n\n',sep='')
  cat('<div class="tcc-source">Cálculo descritivo direto dos TSVs de DESeq2; nominal = p &lt; 0,05; FDR = padj &lt; 0,05; efeito = |log2FC| &gt; 0,58. Os universos testados e o ajuste podem diferir entre coortes.</div>\n\n')
  invisible(z)
}
rpt_conjunction <- function(p,scenario='principal',method='dtangle') {
  z<-rpt_read(p)
  needed<-c('scenario','method','family','endpoint','status','gls_effect_pp','gls_ci_low_pp','gls_ci_high_pp','fdr_conjunction','fdr_by_conjunction')
  if(is.null(z)){rpt_missing(p);return(invisible(NULL))}
  if(!all(needed%in%names(z))){cat('\n*Não há colunas suficientes para o resumo de conjunção.*\n');return(invisible(NULL))}
  z<-z[z$scenario==scenario & z$method==method & z$status=='PASS_GLS_AND_CONJUNCTION',,drop=FALSE]
  z<-z[order(z$family,z$endpoint),,drop=FALSE]
  if(!nrow(z)){cat('\n*Não há parâmetros válidos para esta combinação.*\n');return(invisible(NULL))}
  z$q_BH<-suppressWarnings(as.numeric(z$fdr_conjunction));z$q_BY<-suppressWarnings(as.numeric(z$fdr_by_conjunction))
  z$efeito_pp<-suppressWarnings(as.numeric(z$gls_effect_pp))
  cat(sprintf('\n**Resumo do teste de conjunção:** %s de %s parâmetros com FDR-BH &lt; 0,05; %s com FDR-BY &lt; 0,05. Esse teste é diferente do teste do efeito médio GLS.\n\n',
    sum(is.finite(z$q_BH)&z$q_BH<.05),nrow(z),sum(is.finite(z$q_BY)&z$q_BY<.05)))
  s<-data.frame(familia=z$family,tipo=z$endpoint,efeito_GLS_pp=rpt_num(z$efeito_pp,2),
    IC95_inferior=rpt_num(z$gls_ci_low_pp,2),IC95_superior=rpt_num(z$gls_ci_high_pp,2),
    FDR_BH=rpt_num(z$q_BH,4),FDR_BY=rpt_num(z$q_BY,4))
  cat(knitr::kable(s,format='html',escape=TRUE,table.attr='class="table table-striped table-condensed"'),'\n\n',sep='')
  cat(sprintf('<div class="tcc-source">Fonte: <code>%s</code>; cenário = %s; método = %s.</div>\n\n',rpt_escape(p),scenario,method))
  invisible(z)
}
rpt_audit_summary <- function(p){
 x<-rpt_read(p)
 if(is.null(x)){rpt_missing(p);return(invisible(NULL))}
 if(!all(c('component','status')%in%names(x))){rpt_table(p);return(invisible(NULL))}
 cat(sprintf('\n**Auditoria de integridade:** %d componentes verificados; %d com status PASS; %d com outro status.\n\n',nrow(x),sum(x$status=='PASS',na.rm=TRUE),sum(is.na(x$status)|x$status!='PASS')))
 rpt_table(p,columns=c('component','records','passes','failures','status','detail'),n=40)
 invisible(x)
}
rpt_bmind_audit <- function(p){
 z<-rpt_read(p)
 if(is.null(z)){rpt_missing(p);return(invisible(NULL))}
 rpt_table(p,columns=c('stage','run_schedule','model','component','n_parameters','n_flagged','n_incomplete','max_rhat','min_ess_bulk','min_ess_tail'),n=25)
 invisible(z)
}
