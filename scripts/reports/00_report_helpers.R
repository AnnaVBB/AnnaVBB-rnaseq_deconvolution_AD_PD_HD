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
    '\nCorrija os resultados de origem. Nao substitua dados faltantes por numeros ilustrativos.')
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
# Evitar p-valores apresentados falsamente como zero por arredondamento.
rpt_num <- function(x,digits=3) {
  x <- suppressWarnings(as.numeric(x))
  vapply(x,function(y) {
    if(is.na(y)) return("—")
    if(!is.finite(y)) return(as.character(y))
    if(y!=0 && abs(y)<10^(-digits)) return(formatC(y,format="e",digits=2,decimal.mark=","))
    format(round(y,digits),scientific=FALSE,decimal.mark=",",big.mark=".",trim=TRUE)
  },character(1),USE.NAMES=FALSE)
}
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
  # Impedir divulgação acidental de identificadores individuais em tabelas HTML.
  sensitive <- grepl("^(sample_id|sample_name|individual_id|subject_id|participant_id|donor_id|canonical_id|internal_id|specimen_id|patient_id|gsm|synapse_id)$",
                    names(x),ignore.case=TRUE)
  if(any(sensitive)) x<-x[,!sensitive,drop=FALSE]
  if(!is.null(columns)) {
    found<-intersect(columns,names(x))
    if(!length(found)) stop("Nenhuma coluna solicitada em: ",p)
    if(length(found)!=length(columns)) cat(sprintf("\n<div class=\"tcc-warning\">Colunas solicitadas não disponíveis: %s.</div>\n\n",rpt_escape(paste(setdiff(columns,found),collapse=", "))))
    x<-x[,found,drop=FALSE]
  }
  if(nrow(x)==0L){cat('\n*Tabela sem registros no subconjunto apresentado.*\n\n');return(invisible(NULL))}
  for(j in names(x)){
    if(is.numeric(x[[j]])) x[[j]]<-rpt_num(x[[j]],4)
    else {
      x[[j]] <- as.character(x[[j]])
      # Apenas apresentação no HTML. Os TSVs de origem permanecem inalterados.
      if(j %in% c('covariates','methods_increase','methods_decrease')) {
        x[[j]] <- gsub('[[:space:]]*;[[:space:]]*', ', ', x[[j]])
      } else if(j %in% c('definition','detail','method_context','conclusion',
                       'interpretation_warning','existing_evidence','reason',
                       'justification','notes','provenance','interpretation')) {
        x[[j]] <- gsub('[[:space:]]*;[[:space:]]*', ' · ', x[[j]])
      }
      # Omitir somente o acesso amostral GEO que aparece em uma nota do plano.
      if(p == 'data/processed/deconvolution/10_approved_model_plan.tsv' && j == 'notes') {
        x[[j]] <- gsub('GSM[0-9]+', '[acesso GEO omitido]', x[[j]])
      }
      x[[j]][is.na(x[[j]])] <- '—'
    }
  }
  shown<-head(x,n)
  cat(knitr::kable(shown,format='html',escape=TRUE,table.attr='class="table table-striped table-condensed"'),sep='\n')
  if(nrow(x)>n) cat(sprintf('\n\n*Exibindo %s de %s registros. Consulte o TSV para a tabela integral.*\n',n,nrow(x)))
  cat(sprintf('\n<div class="tcc-source">Fonte: <code>%s</code> · %s registros no subconjunto.</div>\n\n',rpt_escape(p),nrow(x)))
  invisible(x)
}
TCC_REPORT_SEEN <- new.env(parent=emptyenv())
TCC_REPORT_PREVIEW_ROOT <- Sys.getenv("TCC_REPORT_PREVIEW_ROOT","")
TCC_REPORT_PREVIEW_MANIFEST <- NULL
if(nzchar(TCC_REPORT_PREVIEW_ROOT)) {
  TCC_REPORT_PREVIEW_ROOT<-normalizePath(TCC_REPORT_PREVIEW_ROOT,mustWork=TRUE)
  TCC_REPORT_PREVIEW_MANIFEST<-read.delim(file.path(TCC_REPORT_PREVIEW_ROOT,"manifest.tsv"),
    sep="\t",check.names=FALSE,stringsAsFactors=FALSE)
  stopifnot(all(c("source","source_md5")%in%names(TCC_REPORT_PREVIEW_MANIFEST)),
            !anyDuplicated(TCC_REPORT_PREVIEW_MANIFEST$source))
}
rpt_figure <- function(p,caption=NULL){
  if(!rpt_exists(p)){rpt_missing(p);return(invisible(FALSE))}
  abs<-normalizePath(rpt_path(p),winslash='/',mustWork=TRUE)
  if(exists(p,envir=TCC_REPORT_SEEN,inherits=FALSE)) return(invisible(TRUE))
  assign(p,TRUE,envir=TCC_REPORT_SEEN)
  title<-if(is.null(caption)) 'Figura de resultados' else caption
  if(!is.null(caption)) cat(sprintf('\n<div class="tcc-figure-title">%s</div>\n\n',rpt_escape(title)))
  # Derivadas de visualização HTML, se preparadas. Nunca modificar os PNG oficiais.
  preview_root<-TCC_REPORT_PREVIEW_ROOT
  if(nzchar(preview_root)){
    preview<-file.path(preview_root,p)
    idx<-match(p,TCC_REPORT_PREVIEW_MANIFEST$source)
    if(is.na(idx)||!file.exists(preview)) stop("Prévia HTML ausente: ",p)
    if(!identical(as.character(TCC_REPORT_PREVIEW_MANIFEST$source_md5[idx]),
                  unname(tools::md5sum(abs))))stop("Prévia HTML desatualizada: ",p)
    abs<-normalizePath(preview,winslash="/",mustWork=TRUE)
  }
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
  p<-p[!vapply(file.path(dir,p),exists,logical(1),envir=TCC_REPORT_SEEN,inherits=FALSE)]
  for(file in if(is.infinite(n)) p else head(p,n)) rpt_figure(file.path(dir,file))
  if(length(p)>n) cat(sprintf('\n*Seleção de %s/%s figuras. As demais constam na galeria complementar.*\n\n',n,length(p)))
  invisible(p)
}
rpt_de_summary <- function(paths){
  stats<-lapply(names(paths),function(d){
    x<-rpt_read(paths[[d]])
    if(is.null(x))stop('Tabela DESeq2 essencial ausente: ',paths[[d]])
    if(!all(c("padj","pvalue","log2FoldChange")%in%names(x)))stop("Colunas DESeq2 ausentes: ",paths[[d]])
    padj<-if('padj'%in%names(x)) suppressWarnings(as.numeric(x$padj)) else rep(NA_real_,nrow(x))
    pval<-if('pvalue'%in%names(x)) suppressWarnings(as.numeric(x$pvalue)) else rep(NA_real_,nrow(x))
    fc<-if('log2FoldChange'%in%names(x)) suppressWarnings(as.numeric(x$log2FoldChange)) else rep(NA_real_,nrow(x))
    data.frame(coorte=d,n_testados=sum(is.finite(pval)),n_nominal=sum(is.finite(pval)&pval<.05),
      n_FDR=sum(is.finite(padj)&padj<.05),n_FDR_efeito=sum(is.finite(padj)&padj<.05&is.finite(fc)&abs(fc)>0.58))
  })
  z<-do.call(rbind,stats)
  cat(knitr::kable(z,format='html',escape=TRUE,table.attr='class="table table-striped"'), '\n\n',sep='')
  cat('<div class="tcc-source">Cálculo descritivo direto dos TSVs de DESeq2. Critérios: nominal = p &lt; 0,05, FDR = padj &lt; 0,05 e efeito = |log2FC| &gt; 0,58. Os universos testados e o ajuste podem diferir entre coortes.</div>\n\n')
  invisible(z)
}
rpt_conjunction <- function(p,scenario='principal',method='dtangle') {
  z<-rpt_read(p)
  needed<-c('scenario','method','family','endpoint','status','gls_effect_pp','gls_ci_low_pp','gls_ci_high_pp','fdr_conjunction','fdr_by_conjunction')
  if(is.null(z))stop('Tabela de inferência essencial ausente: ',p)
  if(!all(needed%in%names(z)))stop('Colunas de inferência ausentes em ',p,': ',paste(setdiff(needed,names(z)),collapse=', '))
  z<-z[z$scenario==scenario & z$method==method & z$status=='PASS_GLS_AND_CONJUNCTION',,drop=FALSE]
  z<-z[order(z$family,z$endpoint),,drop=FALSE]
  if(!nrow(z)){cat('\n*Não há parâmetros válidos para esta combinação.*\n');return(invisible(NULL))}
  z$q_BH<-suppressWarnings(as.numeric(z$fdr_conjunction));z$q_BY<-suppressWarnings(as.numeric(z$fdr_by_conjunction))
  z$efeito_pp<-suppressWarnings(as.numeric(z$gls_effect_pp))
  cat(sprintf('\n**Resumo do teste de conjunção:** %s de %s parâmetros com FDR-BH &lt; 0,05 e %s com FDR-BY &lt; 0,05. Esse teste é diferente do teste do efeito médio GLS.\n\n',
    sum(is.finite(z$q_BH)&z$q_BH<.05),nrow(z),sum(is.finite(z$q_BY)&z$q_BY<.05)))
  s<-data.frame(familia=z$family,tipo=z$endpoint,efeito_GLS_pp=rpt_num(z$efeito_pp,2),
    IC95_inferior=rpt_num(z$gls_ci_low_pp,2),IC95_superior=rpt_num(z$gls_ci_high_pp,2),
    FDR_BH=rpt_num(z$q_BH,4),FDR_BY=rpt_num(z$q_BY,4))
  cat(knitr::kable(s,format='html',escape=TRUE,table.attr='class="table table-striped table-condensed"'),'\n\n',sep='')
  cat(sprintf('<div class="tcc-source">Fonte: <code>%s</code> · cenário = %s · método = %s.</div>\n\n',rpt_escape(p),scenario,method))
  invisible(z)
}
rpt_audit_summary <- function(p){
 x<-rpt_read(p)
 if(is.null(x)){rpt_missing(p);return(invisible(NULL))}
 if(!all(c('component','status')%in%names(x))){rpt_table(p);return(invisible(NULL))}
 cat(sprintf('\n**Auditoria de integridade:** %d componentes verificados, dos quais %d com status PASS e %d com outro status.\n\n',nrow(x),sum(x$status=='PASS',na.rm=TRUE),sum(is.na(x$status)|x$status!='PASS')))
 rpt_table(p,columns=c('component','records','passes','failures','status','detail'),n=40)
 invisible(x)
}
rpt_bmind_audit <- function(p){
 z<-rpt_read(p)
 if(is.null(z)){rpt_missing(p);return(invisible(NULL))}
 rpt_table(p,columns=c('stage','run_schedule','model','component','n_parameters','n_flagged','n_incomplete','max_rhat','min_ess_bulk','min_ess_tail'),n=25)
 invisible(z)
}

# Distribuição agregada, sem expor linhas individuais ou metadados identificáveis.
rpt_group_counts <- function(p,heading=NULL) {
  if(!is.null(heading))cat("\n#### ",heading,"\n\n",sep="")
  x<-rpt_read(p)
  if(is.null(x)){rpt_missing(p);return(invisible(NULL))}
  if(!"group"%in%names(x))stop("Coluna group ausente em ",p)
  g<-as.character(x$group)
  g[is.na(g)]<-"Não informado"
  g[g=="Control"]<-"Controle"
  tab<-as.data.frame(table(Grupo=g),stringsAsFactors=FALSE)
  names(tab)[2]<-"Amostras"
  cat(knitr::kable(tab,format="html",escape=TRUE),"\n\n",sep="")
  cat(sprintf('<div class="tcc-source">Contagem agregada a partir de <code>%s</code>.</div>\n\n',rpt_escape(p)))
  invisible(tab)
}
rpt_qc_summary <- function(p,metrics) {
  x<-rpt_read(p)
  if(is.null(x)){rpt_missing(p);return(invisible(NULL))}
  present<-intersect(metrics,names(x))
  if(!length(present))stop("Nenhuma métrica QC solicitada em ",p)
  tab<-do.call(rbind,lapply(present,function(nm){
    v<-suppressWarnings(as.numeric(x[[nm]]));v<-v[is.finite(v)]
    data.frame(metrica=nm,n=length(v),
      mediana=if(length(v))rpt_num(median(v),3)else "—",
      Q1=if(length(v))rpt_num(quantile(v,.25),3)else "—",
      Q3=if(length(v))rpt_num(quantile(v,.75),3)else "—")
  }))
  cat(knitr::kable(tab,format="html",escape=TRUE),"\n\n",sep="")
  cat(sprintf('<div class="tcc-source">Resumo agregado de QC de <code>%s</code>.</div>\n\n',rpt_escape(p)))
  invisible(tab)
}
rpt_reproduction <- function(p="results/reproduction_phase02/comparison_with_historical.tsv") {
  rpt_required(p)
  z<-rpt_read(p)
  stopifnot(!is.null(z),all(c("artifact","field","status","absolute_tolerance")%in%names(z)),nrow(z)>0)
  exact<-sum(z$status=="EXACT_MATCH",na.rm=TRUE)
  equiv<-sum(z$status=="NUMERIC_EQUIVALENCE",na.rm=TRUE)
  failed<-nrow(z)-exact-equiv
  tol<-unique(z$absolute_tolerance[!is.na(z$absolute_tolerance)])
  fmt_tol<-if(length(tol))paste(format(tol,scientific=TRUE,trim=TRUE),collapse=", ") else "não registrada"
  cat(sprintf("\n**Reprodução científica isolada:** %d campos em %d tabelas: %d coincidências exatas, %d equivalências numéricas, %d campos que exigem revisão. Tolerância absoluta registrada: %s.\n\n",nrow(z),length(unique(z$artifact)),exact,equiv,failed,fmt_tol))
  rpt_table(p,columns=c("artifact","field","different_values","max_abs_difference","status"),n=nrow(z))
  if(failed>0)stop("A comparação de reprodução exige revisão. Não publicar relatório.")
  invisible(z)
}
