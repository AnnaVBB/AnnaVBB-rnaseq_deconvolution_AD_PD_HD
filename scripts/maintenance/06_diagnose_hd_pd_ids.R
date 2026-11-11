#!/usr/bin/env Rscript
# Diagnostic, non-destructive comparison of historical and revised inputs.
# No automatic ID conversion, reordering, data promotion, or statistical rerun.
# Run at the repository root.

old_root <- file.path('data','processed','deconvolution')
new_root <- file.path('data','processed','deconvolution_phase02_review')
out_root <- file.path('results','phase02','input_comparison')
dir.create(out_root, recursive=TRUE, showWarnings=FALSE)

matrix_files <- c(
  'bulk_counts_reference_intersection.rds',
  paste0('bulk_counts_', c('top100','top300','top500'), '.rds'),
  'bulk_cpm_reference_intersection.rds',
  paste0('bulk_cpm_', c('top100','top300','top500'), '.rds'),
  'bulk_log2cpm_reference_intersection.rds',
  paste0('bulk_log2cpm_', c('top100','top300','top500'), '.rds')
)

require_files <- c(
  file.path(old_root, 'GSE68719', matrix_files),
  file.path(new_root, 'GSE68719', matrix_files),
  file.path(old_root, c('GSE64810', 'GSE68719'), 'metadata_deconvolution.tsv'),
  file.path(new_root, c('GSE64810', 'GSE68719'), 'metadata_deconvolution.tsv')
)
missing <- require_files[!file.exists(require_files)]
if (length(missing)) stop('Arquivos exigidos ausentes:\n',paste(missing,collapse='\n'))

safe_same_values <- function(a,b) {
  tryCatch(isTRUE(all.equal(a,b,tolerance=0,check.attributes=FALSE)),
           error=function(e) FALSE)
}
summary_rows <- list()
for (f in matrix_files) {
  old <- readRDS(file.path(old_root,'GSE68719',f))
  new <- readRDS(file.path(new_root,'GSE68719',f))
  rn_old <- rownames(old); rn_new <- rownames(new)
  cn_old <- colnames(old); cn_new <- colnames(new)
  has_ids <- !is.null(rn_old) && !is.null(rn_new) &&
             !is.null(cn_old) && !is.null(cn_new)
  unique_ids <- has_ids && !anyDuplicated(rn_old) && !anyDuplicated(rn_new) &&
                !anyDuplicated(cn_old) && !anyDuplicated(cn_new)
  same_genes <- unique_ids && setequal(rn_old,rn_new)
  same_samples <- unique_ids && setequal(cn_old,cn_new)
  order_genes <- identical(rn_old,rn_new)
  order_samples <- identical(cn_old,cn_new)
  same_values_after_match <- NA
  exact_same <- NA
  if (has_ids && unique_ids && same_genes && same_samples) {
    new_aligned <- new[match(rn_old,rn_new),match(cn_old,cn_new),drop=FALSE]
    same_values_after_match <- safe_same_values(old,new_aligned)
    exact_same <- order_genes && order_samples && same_values_after_match
    rm(new_aligned)
  }
  status <- if (!has_ids) 'MISSING_DIMNAMES' else
    if (!unique_ids) 'DUPLICATE_DIMNAMES' else
    if (!same_genes && !same_samples) 'DIFFERENT_GENES_AND_SAMPLES' else
    if (!same_genes) 'DIFFERENT_GENE_IDS' else
    if (!same_samples) 'DIFFERENT_SAMPLE_IDS' else
    if (!same_values_after_match) 'VALUES_DIFFER_AFTER_ID_ALIGNMENT' else
    if (order_genes && order_samples) 'MATCH_EXACT' else 'ORDER_ONLY_VALUES_MATCH'
  summary_rows[[length(summary_rows)+1L]] <- data.frame(
    dataset='GSE68719', file=f, old_rows=nrow(old), new_rows=nrow(new),
    old_cols=ncol(old), new_cols=ncol(new), same_gene_set=same_genes,
    same_sample_set=same_samples, identical_gene_order=order_genes,
    identical_sample_order=order_samples,
    same_values_after_id_alignment=same_values_after_match,
    old_only_genes=if (has_ids) length(setdiff(rn_old,rn_new)) else NA_integer_,
    new_only_genes=if (has_ids) length(setdiff(rn_new,rn_old)) else NA_integer_,
    old_only_samples=if (has_ids) length(setdiff(cn_old,cn_new)) else NA_integer_,
    new_only_samples=if (has_ids) length(setdiff(cn_new,cn_old)) else NA_integer_,
    status=status, stringsAsFactors=FALSE)
  cat('PD',f,'=>',status,'\n')
  rm(old,new); invisible(gc(FALSE))
}
mat_summary <- do.call(rbind,summary_rows)
write.table(mat_summary,file.path(out_root,'06_pd_matrix_diagnosis.tsv'),sep='\t',
            row.names=FALSE,quote=TRUE,na='NA')

read_metadata <- function(root,ds) {
  path <- file.path(root,ds,'metadata_deconvolution.tsv')
  x <- read.delim(path,stringsAsFactors=FALSE,check.names=FALSE)
  id_col <- intersect(c('sample_id','Sample_ID','sample','gsm'),names(x))
  if (!length(id_col)) stop('Nenhum identificador de amostra em ',path)
  id <- as.character(x[[id_col[1]]])
  if (anyNA(id)||anyDuplicated(id)||any(!nzchar(trimws(id))))
    stop('IDs inválidos ou repetidos em ',path)
  grp_col <- intersect(c('group','Group','condition'),names(x))
  group <- if (length(grp_col)) as.character(x[[grp_col[1]]]) else rep(NA_character_,nrow(x))
  data.frame(sample_id=id,group=group,stringsAsFactors=FALSE)
}

olds <- list(); news <- list(); meta_rows <- list(); diff_rows <- list()
for (ds in c('GSE64810','GSE68719')) {
  a <- read_metadata(old_root,ds)
  b <- read_metadata(new_root,ds)
  olds[[ds]] <- a; news[[ds]] <- b
  common <- intersect(a$sample_id,b$sample_id)
  old_only <- setdiff(a$sample_id,b$sample_id)
  new_only <- setdiff(b$sample_id,a$sample_id)
  matching_group <- if(length(common)) {
    old_group <- a$group[match(common,a$sample_id)]
    new_group <- b$group[match(common,b$sample_id)]
    sum(!is.na(old_group) & !is.na(new_group) & old_group == new_group)
  } else 0L
  meta_rows[[length(meta_rows)+1L]] <- data.frame(
    dataset=ds,n_old=nrow(a),n_new=nrow(b),n_common=length(common),
    n_old_only=length(old_only),n_new_only=length(new_only),
    n_matching_groups_among_common=matching_group,
    group_comparison_available=all(!is.na(a$group)) && all(!is.na(b$group)),
    identical_sample_sets=setequal(a$sample_id,b$sample_id),
    stringsAsFactors=FALSE)
  if(length(old_only)) diff_rows[[length(diff_rows)+1L]] <-
    data.frame(dataset=ds,source='legacy_only',sample_id=old_only)
  if(length(new_only)) diff_rows[[length(diff_rows)+1L]] <-
    data.frame(dataset=ds,source='review_only',sample_id=new_only)
  cat('Metadata',ds,': ',length(old_only),'IDs somente antigos; ',
      length(new_only),'IDs somente novos\n',sep='')
}
write.table(do.call(rbind,meta_rows),file.path(out_root,'06_hd_pd_metadata_diagnosis.tsv'),
            sep='\t',row.names=FALSE,quote=TRUE,na='NA')
id_df <- if (length(diff_rows)) do.call(rbind,diff_rows) else
  data.frame(dataset=character(),source=character(),sample_id=character())
write.table(id_df,file.path(out_root,'06_hd_pd_id_differences.tsv'),
            sep='\t',row.names=FALSE,quote=TRUE,na='NA')

shared_rows <- list()
for (label in c('legacy','review')) {
  data <- if(label=='legacy') olds else news
  h <- data[['GSE64810']]; p <- data[['GSE68719']]
  common <- intersect(h$sample_id,p$sample_id)
  grp_h <- h$group[match(common,h$sample_id)]
  grp_p <- p$group[match(common,p$sample_id)]
  both_controls <- common[!is.na(grp_h) & !is.na(grp_p) &
                          grp_h=='Control' & grp_p=='Control']
  shared_rows[[length(shared_rows)+1L]] <- data.frame(
    version=label,n_any_shared_ids=length(common),
    n_shared_control_ids=length(both_controls),
    expected_controls=44L,
    exactly_44_shared_controls=length(both_controls)==44L,
    stringsAsFactors=FALSE)
}
shared <- do.call(rbind,shared_rows)
write.table(shared,file.path(out_root,'06_shared_control_overlap.tsv'),
            sep='\t',row.names=FALSE,quote=TRUE,na='NA')
print(shared,row.names=FALSE)
cat('\nArquivos de diagnostico em:',out_root,'\n')
cat('AVISO: divergencias nao impedem a criacao deste relatorio, mas BLOQUEIAM a\n',
    'substituicao automatica das matrizes originais de deconvolucao.\n')
