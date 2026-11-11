#!/usr/bin/env Rscript
# Audita os artefatos produzidos pelo novo 05 versus os artefatos legados
# que alimentaram a deconvolucao. Nao move/sobrescreve dados.
# Requer R e Matrix; nao requer MuSiC/MuSiC2.

old_root <- file.path('data','processed','deconvolution')
new_root <- file.path('data','processed','deconvolution_phase02_review')
out_dir <- file.path('results','phase02','input_comparison')
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
if (!requireNamespace('Matrix', quietly=TRUE)) stop('Pacote Matrix ausente')

datasets <- c('ROSMAP','GSE125583','GSE64810','GSE68719')
objects <- c('bulk_counts_reference_intersection.rds',
             'bulk_counts_top100.rds','bulk_counts_top300.rds','bulk_counts_top500.rds',
             'bulk_cpm_reference_intersection.rds',
             'bulk_cpm_top100.rds','bulk_cpm_top300.rds','bulk_cpm_top500.rds',
             'bulk_log2cpm_reference_intersection.rds',
             'bulk_log2cpm_top100.rds','bulk_log2cpm_top300.rds','bulk_log2cpm_top500.rds')

results <- list()
for (ds in datasets) {
  for (f in objects) {
    prev <- file.path(old_root, ds, f)
    fresh <- file.path(new_root, ds, f)
    status <- 'MATCH_EXACT'
    shape_old <- shape_new <- NA_character_
    col_same <- row_same <- NA
    detail <- ''
    if (!file.exists(prev)) status <- 'MISSING_LEGACY'
    if (!file.exists(fresh)) status <- if(status=='MISSING_LEGACY') 'MISSING_BOTH' else 'MISSING_REVIEW'
    if (file.exists(prev) && file.exists(fresh)) {
      a <- tryCatch(readRDS(prev), error=function(e)e)
      b <- tryCatch(readRDS(fresh), error=function(e)e)
      if (inherits(a,'error') || inherits(b,'error')) {
        status <- 'READ_ERROR'
        detail <- paste(if(inherits(a,'error')) conditionMessage(a) else '',
                        if(inherits(b,'error')) conditionMessage(b) else '')
      } else {
        shape_old <- paste(dim(a), collapse='x')
        shape_new <- paste(dim(b), collapse='x')
        row_same <- identical(rownames(a),rownames(b))
        col_same <- identical(colnames(a),colnames(b))
        if (!identical(dim(a),dim(b))) {
          status <- 'DIFFERENT_DIMENSIONS'
        } else if (!isTRUE(row_same) || !isTRUE(col_same)) {
          status <- 'DIFFERENT_DIMNAMES_OR_ORDER'
        } else {
          eq <- tryCatch(isTRUE(all.equal(a,b,tolerance=0,
                              check.attributes=FALSE)), error=function(e)FALSE)
          if (!eq) status <- 'DIFFERENT_VALUES'
        }
      }
      rm(a,b)
      invisible(gc(FALSE))
    }
    results[[length(results)+1L]] <- data.frame(dataset=ds,file=f,
      legacy_file=prev,review_file=fresh,old_dimensions=shape_old,
      new_dimensions=shape_new,identical_geneids=row_same,
      identical_sampleids=col_same,status=status,detail=detail,
      stringsAsFactors=FALSE)
    cat(ds, f, '=>', status, '\n')
  }
}
report <- do.call(rbind, results)
report_path <- file.path(out_dir,'06_bulk_matrix_parity.tsv')
write.table(report,report_path,sep='\t',quote=TRUE,row.names=FALSE,na='NA')

# Metadados: IDs e grupos precisam coincidir; colunas de covariaveis
# adicionais podem diferir. Nao declarar equivalencia numerica por isso.
meta_rows <- list()
for(ds in datasets) {
  a <- file.path(old_root,ds,'metadata_deconvolution.tsv')
  b <- file.path(new_root,ds,'metadata_deconvolution.tsv')
  status <- 'MATCH_IDS_AND_GROUP'
  note <- ''
  if(!file.exists(a) || !file.exists(b)) {
    status <- 'MISSING_METADATA'
  } else {
    x <- tryCatch(read.delim(a,check.names=FALSE,stringsAsFactors=FALSE),error=function(e)e)
    y <- tryCatch(read.delim(b,check.names=FALSE,stringsAsFactors=FALSE),error=function(e)e)
    if(inherits(x,'error') || inherits(y,'error')) {
      status <- 'READ_ERROR'
    } else {
      idcol <- intersect(c('sample_id','Sample_ID','sample','gsm'),intersect(names(x),names(y)))
      if(!length(idcol)) {
        status <- 'NO_COMMON_SAMPLE_ID_COLUMN'
      } else {
        idcol <- idcol[[1]]
        xids <- as.character(x[[idcol]]); yids <- as.character(y[[idcol]])
        if(anyNA(xids)||anyNA(yids)||anyDuplicated(xids)||anyDuplicated(yids)) {
          status <- 'INVALID_SAMPLE_IDS'
        } else if(!setequal(xids,yids)) {
          status <- 'DIFFERENT_SAMPLE_IDS'
        } else {
          groupcol <- intersect(c('group','Group','condition'),intersect(names(x),names(y)))
          if(length(groupcol)) {
            groupcol <- groupcol[[1]]
            paired <- identical(as.character(x[[groupcol]][match(sort(xids),xids)]),
                               as.character(y[[groupcol]][match(sort(yids),yids)]))
            if(!paired) status <- 'DIFFERENT_GROUPS'
          } else {
            status <- 'MATCH_IDS_ONLY_REVIEW_GROUP'
            note <- 'Group column missing in one/both; IDs only.'
          }
        }
      }
    }
  }
  meta_rows[[length(meta_rows)+1L]] <- data.frame(dataset=ds,status=status,note=note)
  cat('metadata',ds,'=>',status,note,'\n')
}
meta <- do.call(rbind,meta_rows)
write.table(meta,file.path(out_dir,'06_metadata_parity.tsv'),sep='\t',quote=TRUE,row.names=FALSE)
cat('\nAuditoria salva em:',out_dir,'\n')
if(any(report$status!='MATCH_EXACT') || any(meta$status!='MATCH_IDS_AND_GROUP')) {
  cat('ATENCAO: nao promover os objetos da pasta de revisao sem investigar as diferencas.\n')
  quit(status=2L)
}
cat('PASS: conteudos das 48 matrizes equivalentes e metadados alinhados por amostra/grupo.\n')
