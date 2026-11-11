#!/usr/bin/env Rscript
# Fase 02: auditoria NAO destrutiva das identidades das amostras HD/PD.
# Compara entradas legacy e review via aliases explícitos dos metadados Fase 01.
# Não renomeia, não promove objetos e não refaz qualquer inferência.

old_root <- file.path('data', 'processed', 'deconvolution')
new_root <- file.path('data', 'processed', 'deconvolution_phase02_review')
out_root <- file.path('results', 'phase02', 'input_comparison')
dir.create(out_root, showWarnings = FALSE, recursive = TRUE)

cohorts <- list(
  GSE64810 = file.path('results','phase01','core','metadata','metadata_HD.tsv'),
  GSE68719 = file.path('results','phase01','core','metadata','metadata_PD.tsv')
)

read_tab <- function(p) {
  if (!file.exists(p)) stop('Arquivo obrigatório ausente: ', p)
  read.delim(p, check.names=FALSE, stringsAsFactors=FALSE, na.strings=c('', 'NA'),
             quote='"', fileEncoding='UTF-8')
}

norm <- function(x) {
  out <- trimws(as.character(x))
  out[is.na(out) | out == '' | out == 'NA'] <- NA_character_
  out
}

read_prepared_meta <- function(root, ds) {
  p <- file.path(root,ds,'metadata_deconvolution.tsv')
  d <- read_tab(p)
  if (!'sample_id' %in% names(d)) stop('sample_id ausente em ',p)
  d$sample_id <- norm(d$sample_id)
  if (anyNA(d$sample_id) || anyDuplicated(d$sample_id))
    stop('IDs inválidos ou duplicados em ',p)
  if (!'group' %in% names(d)) d$group <- NA_character_
  d$group <- norm(d$group)
  d
}

read_source_meta <- function(p, ds) {
  d <- read_tab(p)
  if (!all(c('sample_id','study_sample_id','group') %in% names(d)))
    stop('Metadados Fase 01 incompletos para ',ds,': campos sample_id, study_sample_id, group obrigatórios')
  for (k in intersect(c('sample_id','study_sample_id','geo_accession','original_gsm','specimenID','group'),names(d)))
    d[[k]] <- norm(d[[k]])
  if (anyNA(d$study_sample_id) || anyDuplicated(d$study_sample_id))
    stop(ds, ': study_sample_id ausente ou duplicado na fonte; não é seguro mapear')
  d
}

# Somente aliases documentados: sem normalização heurística ou pareamento por posição.
match_aliases <- function(prepared, source, ds, version) {
  alias_columns <- intersect(c('sample_id','geo_accession','study_sample_id',
                               'original_gsm','specimenID','specimen_id'), names(source))
  if (!length(alias_columns)) stop('Nenhum alias em ',ds)
  src_alias <- lapply(alias_columns, function(k) norm(source[[k]]))
  names(src_alias) <- alias_columns
  rows <- lapply(seq_len(nrow(prepared)), function(i) {
    target <- prepared$sample_id[i]
    candidates <- unique(unlist(lapply(src_alias, function(x) which(!is.na(x) & x==target)), use.names=FALSE))
    matched_via <- names(src_alias)[vapply(src_alias,
                            function(x) any(!is.na(x) & x==target), logical(1))]
    status <- if (length(candidates)==1L) 'MAPPED_UNIQUE' else
              if (!length(candidates)) 'UNRESOLVED' else 'AMBIGUOUS'
    j <- if (length(candidates)==1L) candidates else NA_integer_
    data.frame(dataset=ds,version=version,prepared_sample_id=target,
      group_prepared=prepared$group[i],
      source_sample_id=if (!is.na(j)) source$sample_id[j] else NA_character_,
      study_sample_id=if (!is.na(j)) source$study_sample_id[j] else NA_character_,
      group_source=if (!is.na(j)) source$group[j] else NA_character_,
      original_gsm=if (!is.na(j) && 'original_gsm' %in% names(source)) source$original_gsm[j] else NA_character_,
      match_columns=paste(matched_via,collapse=';'),status=status,
      group_equal=if (!is.na(j) && !is.na(prepared$group[i]) && !is.na(source$group[j]))
                  identical(prepared$group[i], source$group[j]) else NA,
      stringsAsFactors=FALSE)
  })
  do.call(rbind,rows)
}

source <- list(); id_maps <- list(); within_map <- list()
for (ds in names(cohorts)) {
  src <- read_source_meta(cohorts[[ds]], ds)
  source[[ds]] <- src
  old <- read_prepared_meta(old_root,ds)
  new <- read_prepared_meta(new_root,ds)
  mapped_old <- match_aliases(old,src,ds,'legacy')
  mapped_new <- match_aliases(new,src,ds,'review')
  id_maps[[ds]] <- rbind(mapped_old,mapped_new)
  a <- mapped_old[mapped_old$status=='MAPPED_UNIQUE',]
  b <- mapped_new[mapped_new$status=='MAPPED_UNIQUE',]
  if (anyDuplicated(a$study_sample_id) || anyDuplicated(b$study_sample_id))
    stop(ds, ': alias produziu chave de estudo duplicada; não compare por posição')
  ab <- merge(a,b,by='study_sample_id',all=TRUE,suffixes=c('_legacy','_review'),sort=FALSE)
  within_map[[ds]] <- ab
  cat(ds, ': aliases legacy ', nrow(a),'/',nrow(old),
      '; review ',nrow(b),'/',nrow(new),
      '; pareados pela chave do estudo ',sum(!is.na(ab$prepared_sample_id_legacy) & !is.na(ab$prepared_sample_id_review)), '\n',sep='')
}

all_maps <- do.call(rbind,id_maps)
write.table(all_maps,file.path(out_root,'06_hd_pd_identity_aliases.tsv'),
            sep='\t',row.names=FALSE,quote=TRUE,na='NA')

# Tabela: controles compartilhados com evidências da origem GSM e do mesmo ID do estudo.
h <- source$GSE64810; p <- source$GSE68719
h$source_gsm <- h$sample_id; p$source_gsm <- p$sample_id
h_sub <- h[which(!is.na(h$group) & h$group == 'Control'),c('study_sample_id','source_gsm','group')]
p_sub <- p[which(!is.na(p$group) & p$group == 'Control'),c('study_sample_id','source_gsm','group',
                                 intersect('original_gsm',names(p)))]
names(h_sub) <- sub('^source_gsm$','HD_GSM',names(h_sub))
names(h_sub) <- sub('^group$','HD_group',names(h_sub))
names(p_sub) <- sub('^source_gsm$','PD_GSM',names(p_sub))
names(p_sub) <- sub('^group$','PD_group',names(p_sub))
shared <- merge(h_sub,p_sub,by='study_sample_id',sort=TRUE)
shared$PD_original_GSM_matches_HD <- if ('original_gsm' %in% names(shared))
  !is.na(shared$original_gsm) & shared$original_gsm == shared$HD_GSM else NA
write.table(shared,file.path(out_root,'06_hd_pd_shared_control_identity_evidence.tsv'),
            sep='\t',row.names=FALSE,quote=TRUE,na='NA')

matrix_files <- c('bulk_counts_reference_intersection.rds',
  paste0('bulk_counts_',c('top100','top300','top500'),'.rds'),
  'bulk_cpm_reference_intersection.rds',
  paste0('bulk_cpm_',c('top100','top300','top500'),'.rds'),
  'bulk_log2cpm_reference_intersection.rds',
  paste0('bulk_log2cpm_',c('top100','top300','top500'),'.rds'))

compare_one <- function(ds,f) {
  oldp <- file.path(old_root,ds,f); newp <- file.path(new_root,ds,f)
  out <- data.frame(dataset=ds,file=f,n_gene_old=NA_integer_,n_gene_review=NA_integer_,
    n_samples_old=NA_integer_,n_samples_review=NA_integer_,
    same_gene_set=NA,n_matched_samples=0L,
    max_absolute_difference=NA_real_,exact_values_after_alias_mapping=NA,
    status='NOT_COMPARED',stringsAsFactors=FALSE)
  if (!file.exists(oldp) || !file.exists(newp)) {
    out$status <- 'FILE_MISSING'; return(out)
  }
  o <- readRDS(oldp); n <- readRDS(newp)
  out$n_gene_old <- nrow(o); out$n_gene_review <- nrow(n)
  out$n_samples_old <- ncol(o); out$n_samples_review <- ncol(n)
  if (is.null(rownames(o)) || is.null(rownames(n)) ||
      is.null(colnames(o)) || is.null(colnames(n)) ||
      anyDuplicated(rownames(o)) || anyDuplicated(rownames(n)) ||
      anyDuplicated(colnames(o)) || anyDuplicated(colnames(n))) {
    out$status <- 'MISSING_OR_DUPLICATE_DIMNAMES'; return(out)
  }
  out$same_gene_set <- setequal(rownames(o),rownames(n))
  if (!out$same_gene_set) {out$status <- 'DIFFERENT_GENE_SET'; return(out)}
  mp <- within_map[[ds]]
  mp <- mp[!is.na(mp$prepared_sample_id_legacy) &
           !is.na(mp$prepared_sample_id_review),]
  mp <- mp[mp$prepared_sample_id_legacy %in% colnames(o) &
           mp$prepared_sample_id_review %in% colnames(n),]
  out$n_matched_samples <- nrow(mp)
  if (nrow(mp) != ncol(o) || nrow(mp) != ncol(n)) {
    out$status <- 'INCOMPLETE_SAMPLE_MAPPING'; return(out)
  }
  o_al <- o[,match(mp$prepared_sample_id_legacy,colnames(o)),drop=FALSE]
  n_al <- n[match(rownames(o),rownames(n)),match(mp$prepared_sample_id_review,colnames(n)),drop=FALSE]
  # A comparação ocorre após alinhamento por identificador de estudo e GeneID.
  oldval <- as.numeric(o_al); newval <- as.numeric(n_al)
  if (length(oldval) != length(newval) || anyNA(oldval) || anyNA(newval)) {
    out$status <- 'INVALID_NUMERIC_VALUES';return(out)
  }
  out$max_absolute_difference <- if (length(oldval)) max(abs(oldval-newval)) else 0
  out$exact_values_after_alias_mapping <- identical(oldval,newval)
  out$status <- if (isTRUE(out$exact_values_after_alias_mapping))
    'EXACT_VALUES_AFTER_ID_MAPPING' else 'VALUES_DIFFER_AFTER_ID_MAPPING'
  out
}

parity <- do.call(rbind,lapply(names(cohorts),function(ds) {
  do.call(rbind,lapply(matrix_files,function(f) compare_one(ds,f)))
}))
write.table(parity,file.path(out_root,'06_hd_pd_matrix_parity_after_id_mapping.tsv'),
            sep='\t',row.names=FALSE,quote=TRUE,na='NA')

summarize_ds <- function(ds) {
  m <- all_maps[all_maps$dataset==ds,]
  c(paste0(ds, ' legacy mapped: ',sum(m$version=='legacy' & m$status=='MAPPED_UNIQUE'),
           '/',sum(m$version=='legacy')),
    paste0(ds, ' review mapped: ',sum(m$version=='review' & m$status=='MAPPED_UNIQUE'),
           '/',sum(m$version=='review')),
    paste0(ds, ' groups matching source where verified: ',
           sum(m$group_equal %in% TRUE),'/',sum(!is.na(m$group_equal))))
}
lines <- c('Auditoria NAO destrutiva HD/PD — amostras legacy vs review',
           summarize_ds('GSE64810'), summarize_ds('GSE68719'),
           paste0('Controles com study_sample_id compartilhado HD/PD: ',nrow(shared),
                  ' (esperado: 44)'),
           paste0('PD original GSM coincide com HD GSM (entre correspondencias informadas): ',
             sum(shared$PD_original_GSM_matches_HD, na.rm=TRUE), '/',
             sum(!is.na(shared$PD_original_GSM_matches_HD))),
           paste0('Matrizes com valores idênticos após mapeamento: ',
                  sum(parity$status=='EXACT_VALUES_AFTER_ID_MAPPING'),'/',nrow(parity)),
           'AVISO: nenhuma matriz ou metadata foi modificado.',
           'NÃO promover objetos para produção enquanto houver divergências.')
writeLines(lines,file.path(out_root,'06_hd_pd_identity_audit_summary.txt'))
cat(paste(lines,collapse='\n'),'\n')
