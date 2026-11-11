#!/usr/bin/env Rscript
# Read-only bMIND pilot diagnostic audit, stages 12b-12f.
# Reads historical TSVs; DOES NOT run MCMC, recompute posterior estimates or edit inputs.
suppressPackageStartupMessages({
  if (!requireNamespace('data.table', quietly=TRUE))
    stop('Package data.table is required')
  library(data.table)
})

root <- 'results/deconvolution/bMIND_pilot'
out <- 'results/phase02/bMIND_pilot/diagnostics'
dir.create(out, recursive=TRUE, showWarnings=FALSE)

select_latest <- function(stage, filename) {
  folder <- file.path(root, stage)
  if (!dir.exists(folder)) return('')
  paths <- list.files(folder, pattern=paste0('^',filename,'$'),
                      recursive=TRUE, full.names=TRUE)
  if (!length(paths)) return('')
  paths <- paths[!is.na(file.info(paths)$size) & file.info(paths)$size>0]
  if (!length(paths)) return('')
  paths <- paths[order(file.info(paths)$mtime, paths, decreasing=TRUE)]
  paths[[1L]]
}

manifest <- list()
register <- function(stage, kind, filename, path, status, n=NA_integer_, note='') {
  manifest[[length(manifest)+1L]] <<- data.table(
    stage=stage, kind=kind, filename=filename, selected_path=path,
    run_directory=if(nzchar(path)) dirname(path) else '',
    status=status, n_rows=n, note=note)
}
read_input <- function(stage, kind, filename, required) {
  path <- select_latest(stage,filename)
  if (!nzchar(path)) {
    register(stage,kind,filename,'','MISSING',note='Not available in restored historical results')
    return(NULL)
  }
  df <- tryCatch(fread(path, na.strings=c('', 'NA', 'NaN', 'Inf', '-Inf')),
                 error=function(e)e)
  if (inherits(df,'error')) {
    register(stage,kind,filename,path,'READ_ERROR',note=conditionMessage(df))
    return(NULL)
  }
  missing <- setdiff(required,names(df))
  if (length(missing)) {
    register(stage,kind,filename,path,'MISSING_COLUMNS',n=nrow(df),
             note=paste(missing,collapse=', '))
    return(NULL)
  }
  register(stage,kind,filename,path,'READ_OK',n=nrow(df))
  attr(df,'source_path') <- path
  df
}

safe_min <- function(x) {
  x <- x[is.finite(x)]
  if(length(x)) min(x) else NA_real_
}
safe_max <- function(x) {
  x <- x[is.finite(x)]
  if(length(x)) max(x) else NA_real_
}
safe_median <- function(x) {
  x <- x[is.finite(x)]
  if(length(x)) median(x) else NA_real_
}

detail <- list()
for (st in c('12b','12c','12d','12e','12f')) {
  modern <- st %in% c('12e','12f')
  fn <- paste0(st,'_diagnostics.tsv')
  need <- if(modern) c('gene','component','parameter','rhat','ess_bulk','ess_tail','mcse_over_sd')
          else c('gene','component','parameter','rhat_classic','ess_combined')
  d <- read_input(st,'diagnostics',fn,need)
  if (is.null(d)) next
  if(!nrow(d)) next
  source_path <- attr(d,'source_path')
  if (!'model' %in% names(d)) d[,model:='not_recorded']
  # Historical 12b/12c diagnostics contain an internal 'stage' column with
  # the MCMC schedule (e.g., short and long). Preserve it BEFORE assigning
  # the outer analysis identifier ('12b', '12c', etc.). Otherwise distinct
  # runs collapse onto the same key and are wrongly reported as duplicates.
  if (!modern && 'stage' %in% names(d)) {
    d[, run_schedule := as.character(stage)]
  } else {
    d[, run_schedule := 'not_recorded']
  }
  d[is.na(run_schedule) | !nzchar(trimws(run_schedule)),
    run_schedule := 'not_recorded']
  if(modern) {
    d[,`:=`(rhat_value=suppressWarnings(as.numeric(rhat)),
            ess_bulk_value=suppressWarnings(as.numeric(ess_bulk)),
            ess_tail_value=suppressWarnings(as.numeric(ess_tail)),
            ess_combined_value=NA_real_,
            mcse_over_sd_value=suppressWarnings(as.numeric(mcse_over_sd)))]
    d[,complete:=is.finite(rhat_value) & is.finite(ess_bulk_value) &
                   is.finite(ess_tail_value) & is.finite(mcse_over_sd_value)]
    d[,`:=`(bad_rhat=is.finite(rhat_value) & rhat_value>=1.01,
            bad_bulk=is.finite(ess_bulk_value) & ess_bulk_value<400,
            bad_tail=is.finite(ess_tail_value) & ess_tail_value<400,
            bad_mcse=is.finite(mcse_over_sd_value) & mcse_over_sd_value>0.05)]
  } else {
    d[,`:=`(rhat_value=suppressWarnings(as.numeric(rhat_classic)),
            ess_bulk_value=NA_real_, ess_tail_value=NA_real_,
            ess_combined_value=suppressWarnings(as.numeric(ess_combined)),
            mcse_over_sd_value=NA_real_)]
    d[,complete:=is.finite(rhat_value) & is.finite(ess_combined_value)]
    # Exploratory flags only; classic Rhat is not the same rank-normalized statistic.
    d[,`:=`(bad_rhat=is.finite(rhat_value) & rhat_value>=1.01,
            bad_bulk=FALSE, bad_tail=FALSE, bad_mcse=FALSE)]
  }
  d[,`:=`(stage=st,
          diagnostic_family=if(modern) 'rank_normalized' else 'classic',
          flagged=(!complete | bad_rhat | bad_bulk | bad_tail | bad_mcse),
          source_path=source_path)]
  flag_reasons <- vapply(seq_len(nrow(d)),function(i) {
    reasons <- character()
    if(!d$complete[[i]]) reasons<-c(reasons,'NON_FINITE_OR_MISSING')
    if(d$bad_rhat[[i]]) reasons<-c(reasons,if(modern) 'RHAT_GE_1.01' else 'CLASSIC_RHAT_GE_1.01')
    if(d$bad_bulk[[i]]) reasons<-c(reasons,'BULK_ESS_LT_400')
    if(d$bad_tail[[i]]) reasons<-c(reasons,'TAIL_ESS_LT_400')
    if(d$bad_mcse[[i]]) reasons<-c(reasons,'MCSE_OVER_SD_GT_0.05')
    paste(reasons,collapse=';')
  },character(1))
  d[,flag_reason:=flag_reasons]
  detail[[length(detail)+1L]] <- d[,.(stage,run_schedule,diagnostic_family,model,gene,
    component,parameter,rhat_value,ess_bulk_value,ess_tail_value,
    ess_combined_value,mcse_over_sd_value,complete,bad_rhat,bad_bulk,
    bad_tail,bad_mcse,flagged,flag_reason,source_path)]
}

if (length(detail)) {
  full <- rbindlist(detail,fill=TRUE)
  key_columns <- c('stage','run_schedule','model','gene','component','parameter')
  duplicates <- duplicated(full, by=key_columns) |
                duplicated(full, by=key_columns, fromLast=TRUE)
  if (any(duplicates)) {
    example <- full[which(duplicates)[1L], ..key_columns]
    stop('Repeated diagnostic parameter WITHIN the same run schedule: ',
         paste(names(example), unlist(example), sep='=', collapse='; '),
         '. Check the source TSV for duplicated records.')
  }
  by_stage_component <- full[,.(
    n_parameters=.N,
    n_complete=sum(complete),
    n_incomplete=sum(!complete),
    n_flagged=sum(flagged),
    n_rhat_ge_1_01=sum(bad_rhat),
    n_bulk_ess_lt_400=if(diagnostic_family[[1L]]=='rank_normalized') sum(bad_bulk) else NA_integer_,
    n_tail_ess_lt_400=if(diagnostic_family[[1L]]=='rank_normalized') sum(bad_tail) else NA_integer_,
    n_mcse_over_sd_gt_0_05=if(diagnostic_family[[1L]]=='rank_normalized') sum(bad_mcse) else NA_integer_,
    min_rhat=safe_min(rhat_value),
    median_rhat=safe_median(rhat_value),
    max_rhat=safe_max(rhat_value),
    min_ess_combined=safe_min(ess_combined_value),
    min_ess_bulk=safe_min(ess_bulk_value),
    min_ess_tail=safe_min(ess_tail_value)),
    by=.(stage,run_schedule,diagnostic_family,model,component)]
  setorder(by_stage_component,stage,run_schedule,model,component)
  by_gene <- full[,.(
    n_parameters=.N,
    n_flagged=sum(flagged),
    n_incomplete=sum(!complete),
    max_rhat=safe_max(rhat_value),
    min_ess_combined=safe_min(ess_combined_value),
    min_ess_bulk=safe_min(ess_bulk_value),
    min_ess_tail=safe_min(ess_tail_value)),
    by=.(stage,run_schedule,diagnostic_family,model,gene,component)]
  setorder(by_gene,stage,run_schedule,model,gene,component)
  fwrite(full,file.path(out,'12_mcmc_parameter_flags.tsv'),sep='\t',na='NA')
  fwrite(by_stage_component,file.path(out,'12_mcmc_by_stage_component.tsv'),sep='\t',na='NA')
  fwrite(by_gene,file.path(out,'12_mcmc_by_gene.tsv'),sep='\t',na='NA')
} else {
  by_stage_component <- data.table()
  warning('No diagnostic tables were available for audit')
}

residuals <- list()
for (st in c('12d','12e','12f')) {
  d <- read_input(st,'residual',paste0(st,'_residual.tsv'),
                  c('gene','model','chain','median'))
  if (!is.null(d) && nrow(d)) {
    d[,median:=suppressWarnings(as.numeric(median))]
    if(anyDuplicated(d[,.(gene,model,chain)]))
      stop('Duplicate gene/model/chain residual summaries at stage ',st)
    d[,stage:=st]
    residuals[[length(residuals)+1L]] <- d[is.finite(median),
       .(stage,gene,model,chain,median)]
  }
  # Record original experimental parameter configurations, when available.
  read_input(st,'configuration',paste0(st,'_configs.tsv'),c('model','nu_R'))
}
if(length(residuals)) {
  res <- rbindlist(residuals)
  res_summary <- res[,.(n_chains=uniqueN(chain),
    n_gene_chain_rows=.N,
    median_of_chain_medians=median(median),
    minimum_chain_median=min(median),
    maximum_chain_median=max(median)),by=.(stage,gene,model)]
  setorder(res_summary,stage,gene,model)
  fwrite(res_summary,file.path(out,'12_residual_by_gene_prior.tsv'),sep='\t',na='NA')
}

panel <- read_input('12f','panel','12f_stratified_panel.tsv',
                    c('expression_bin','variability_bin'))
if(!is.null(panel)) {
  bins <- panel[,.(n_genes=.N),by=.(expression_bin,variability_bin)]
  setorder(bins,expression_bin,variability_bin)
  fwrite(bins,file.path(out,'12f_stratified_cell_counts.tsv'),sep='\t',na='NA')
}

sources <- rbindlist(manifest,fill=TRUE)
for(st in c('12d','12e','12f')) {
  dr <- sources[stage==st & kind=='diagnostics' & status=='READ_OK']$run_directory
  rr <- sources[stage==st & kind=='residual' & status=='READ_OK']$run_directory
  if(length(dr) && length(rr) && !identical(dr[[1L]],rr[[1L]]))
    warning(st,': diagnostics and residual files were selected from different run directories')
}
fwrite(sources,file.path(out,'12_source_provenance.tsv'),sep='\t',na='NA')

lines <- c(
  'bMIND exploratory diagnostic audit (historical files only)',
  'No MCMC was executed; no scientific table was overwritten.',
  '12b/12c/12d: CLASSIC Rhat and combined ESS only; Tail ESS not recorded.',
  '12b/12c historical short/long schedules are preserved and audited separately.',
  '12e/12f: rank-normalized Rhat, Bulk ESS, Tail ESS and MCSE/SD.',
  'Original 12e/12f screening thresholds: Rhat < 1.01; Bulk/Tail ESS >= 400; MCSE/SD <= 0.05.',
  'Flags are diagnostic screening, NOT proof of biological validity.',
  '', 'Selected files:')
for (i in seq_len(nrow(sources)))
  lines <- c(lines,paste(sources$stage[[i]],sources$kind[[i]],sources$status[[i]],
                          sources$selected_path[[i]]))
if(nrow(by_stage_component)) {
  lines <- c(lines,'','Diagnostic counts by stage/component:')
  for(i in seq_len(nrow(by_stage_component))) {
    z<-by_stage_component[i]
    lines<-c(lines,sprintf('%s [%s] %s %s: n=%s; flagged=%s; incomplete=%s; max Rhat=%.5f; min Bulk ESS=%s; min Tail ESS=%s',
      z$stage,z$run_schedule,z$model,z$component,z$n_parameters,z$n_flagged,z$n_incomplete,z$max_rhat,
      ifelse(is.na(z$min_ess_bulk),'not measured',format(z$min_ess_bulk,digits=7)),
      ifelse(is.na(z$min_ess_tail),'not measured',format(z$min_ess_tail,digits=7))))
  }
}
writeLines(lines,file.path(out,'12_diagnostic_review.txt'))
cat('bMIND diagnostics audit written to:', out, '\n')
if(nrow(by_stage_component)) print(by_stage_component[,.(stage,run_schedule,model,component,n_parameters,n_flagged,n_incomplete,max_rhat,min_ess_bulk,min_ess_tail)])
cat('IMPORTANT: classic vs rank-normalized diagnostics are not directly equivalent.\n')
