#!/usr/bin/env Rscript
# Strict non-destructive numerical parity test for HD and PD after canonical ID fix.
# Compares all 12 saved matrix scales/panels per cohort using full GeneID and
# sample_id alignment; fails if identities or numerical values disagree.
suppressPackageStartupMessages(library(data.table))
LEGACY <- "data/processed/deconvolution"
REVIEW <- "data/processed/deconvolution_phase02_id_review"
OUT <- "results/phase02/bulk_preparation_id_review/05_matrix_parity.tsv"
datasets <- c("GSE125583", "ROSMAP", "GSE64810", "GSE68719")
scales <- c("counts", "cpm", "log2cpm")
panels <- c("reference_intersection", "top100", "top300", "top500")
rows <- list()
for (ds in datasets) for (scale in scales) for (panel in panels) {
  fn <- sprintf("bulk_%s_%s.rds",scale,panel)
  old_file <- file.path(LEGACY,ds,fn)
  new_file <- file.path(REVIEW,ds,fn)
  if (!file.exists(old_file) || !file.exists(new_file)) {
    stop("Missing old/new matrix for ",ds,"/",fn)
  }
  old <- readRDS(old_file)
  new <- readRDS(new_file)
  if (is.null(rownames(old)) || is.null(rownames(new)) ||
      is.null(colnames(old)) || is.null(colnames(new))) {
    stop("Missing dimnames for ",ds,"/",fn)
  }
  if (anyDuplicated(rownames(old)) || anyDuplicated(rownames(new)) ||
      anyDuplicated(colnames(old)) || anyDuplicated(colnames(new))) {
    stop("Duplicated IDs for ",ds,"/",fn)
  }
  genes_match <- setequal(rownames(old),rownames(new))
  samples_match <- setequal(colnames(old),colnames(new))
  if (!genes_match || !samples_match) {
    stop(ds,"/",fn,": gene/sample sets differ after canonical mapping")
  }
  # Only compare identically keyed cells, never position alone.
  new_aligned <- new[rownames(old),colnames(old),drop=FALSE]
  delta <- as.numeric(old - new_aligned)
  if (any(!is.finite(delta))) stop("Nonfinite matrix difference in ",ds,"/",fn)
  maxdiff <- if (length(delta)) max(abs(delta)) else 0
  same <- isTRUE(all.equal(unname(as.matrix(old)),
                           unname(as.matrix(new_aligned)),
                           tolerance=0, check.attributes=FALSE))
  rows[[length(rows)+1L]] <- data.table(
    dataset=ds,file=fn,n_genes=nrow(old),n_samples=ncol(old),
    identical_gene_sets=genes_match, identical_sample_sets=samples_match,
    exact_values=same,max_absolute_difference=maxdiff,
    status=if (same) "PASS" else "FAIL"
  )
  if (!same) stop(ds,"/",fn,": numerical values differ; maxdiff=",maxdiff)
  cat("PASS ",ds,"/",fn," (",nrow(old)," genes × ",ncol(old)," samples)\n",sep="")
  rm(old,new,new_aligned,delta)
  invisible(gc(FALSE))
}
result <- rbindlist(rows)
if (nrow(result)!=48L || any(result$status!="PASS"))
  stop("Expected exactly 48 successful parity tests")
dir.create(dirname(OUT),recursive=TRUE,showWarnings=FALSE)
fwrite(result,OUT,sep="\t")
cat("PASS: 48/48 canonical four-cohort matrices identical to historical matrices.\n")
