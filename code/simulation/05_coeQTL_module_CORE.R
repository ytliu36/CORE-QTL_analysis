suppressPackageStartupMessages({
  library(Rcpp)
  library(dplyr)
  library(optparse)
  library(Matrix)
  library(CSCORE)
})
option_list <- list(
  make_option('--input', type='character', default=NULL, help='Simulation input directory'),
  make_option('--base', type='character', default=NULL, help='Simulation filename stem, without _Exp.txt'),
  make_option('--out', type='character', default=NULL, help='Results directory'),
  make_option('--barcodes', type='character', default=here("data","simulation","Barcodes.txt")),
  make_option('--algorithm', type='character', default=here("code","source","CORE_QTL.R"))
)
opt <- parse_args(OptionParser(option_list=option_list))
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call.=FALSE)
check(all(vapply(opt[c('input','base','out')], function(x) !is.null(x) && nzchar(x), logical(1))),
      'Arguments --input, --base, and --out are required.')
read_sim <- function(suffix, header=TRUE) {
  read.table(file.path(opt$input,paste0(opt$base,suffix)), header=header,
             row.names=1, check.names=FALSE, stringsAsFactors=FALSE)
}
# Simulation output is CELLS x GENES. Each call below receives cells x 2 genes,
# preserving the orientation of the user's original function call.
X <- read_sim('_Exp.txt')
Geno <- read_sim('_Geno.txt')
seq_depth <- read_sim('_Seq.txt', header=FALSE)
Bar <- read.table(opt$barcodes, header=TRUE, stringsAsFactors=FALSE,
                  colClasses='character', check.names=FALSE)
check(nrow(X)>0 && ncol(X)>=2, 'Expression must have cells and at least two genes.')
check(all(vapply(X,is.numeric,logical(1))), 'Expression columns must be numeric.')
check(!anyDuplicated(names(X)) && all(nzchar(names(X))), 'Gene names must be unique and nonempty.')
check(all(c('ind_ID','cell_ID') %in% names(Bar)), 'Barcodes require ind_ID and cell_ID.')
check(!anyNA(Bar[,c('ind_ID','cell_ID')]) && !anyDuplicated(Bar$cell_ID), 'Missing barcode IDs or duplicate cells.')
# Match by ID, not just membership: %in% alone does not ensure row alignment.
idx <- match(rownames(X),Bar$cell_ID)
check(!anyNA(idx), 'Some expression cells have no barcode record.')
Bar <- Bar[idx,,drop=FALSE]
idx <- match(rownames(X),rownames(seq_depth))
check(!anyNA(idx), 'Some expression cells have no sequencing depth.')
seq_depth <- seq_depth[idx,,drop=FALSE]
check(ncol(seq_depth)==1 && is.numeric(seq_depth[[1]]) &&
        all(is.finite(seq_depth[[1]])) && all(seq_depth[[1]]>0),
      'Sequencing depth must be one finite positive numeric column.')
subjects <- unique(Bar$ind_ID)
idx <- match(subjects,rownames(Geno))
check(!anyNA(idx), 'Some subjects have no genotype record.')
Geno <- Geno[idx,,drop=FALSE]
check(ncol(Geno)==1 && is.numeric(Geno[[1]]) && all(is.finite(Geno[[1]])),
      'This script expects one numeric SNP column without missing values.')
stopifnot(identical(rownames(X),Bar$cell_ID),
          identical(rownames(X),rownames(seq_depth)),
          identical(rownames(Geno),subjects))
# _paras.txt was unused in the original test and is not required here.
source(opt$algorithm)
dir.create(opt$out, recursive=TRUE, showWarnings=FALSE)
check(dir.exists(opt$out), 'Cannot create output directory.')
pairs <- combn(seq_len(ncol(X)),2L)
n_pairs <- ncol(pairs)
results <- vector('list',n_pairs)
message('Testing ', n_pairs, ' unique gene pairs from ',ncol(X),' genes.')

attempt <- function(pair_X, adjust) {
  tryCatch({
    fit <- CORE_QTL_wls_R(pair_X,Geno,Bar,seq_depth,
                          Covar=NULL,Cell_covar=NULL,quantile_adj=adjust)
    check(length(fit$conv)==1L && !is.na(fit$conv) && as.logical(fit$conv),
          'Algorithm did not converge.')
    fit <- as.data.frame(fit,check.names=FALSE,stringsAsFactors=FALSE)
    check(nrow(fit)==1L && !any(vapply(fit,is.list,logical(1))),
          'Expected one flat result row for one gene pair and one SNP.')
    list(ok=TRUE,fit=fit,error=NA_character_)
  },error=function(e) list(ok=FALSE,fit=NULL,error=conditionMessage(e)))
}
total_start<-proc.time()[["elapsed"]]
for (k in seq_len(n_pairs)) {
  cols <- pairs[,k]
  pair_X <- as.matrix(X[,cols,drop=FALSE])
  started <- proc.time()[['elapsed']]
  a <- attempt(pair_X,FALSE)
  b <- NULL
  method <- 'unadjusted'
  if (!a$ok) {
    b <- attempt(pair_X,TRUE)
    method <- 'quantile_adjusted'
  }
  chosen <- if(a$ok) a else b
  metadata <- data.frame(
    simulation=opt$base, gene1=colnames(pair_X)[1],gene2=colnames(pair_X)[2],
    status=if(chosen$ok) 'success' else 'failed',
    method=if(chosen$ok) method else NA_character_,
    time_seconds=proc.time()[['elapsed']]-started,
    error_unadjusted=a$error,
    error_quantile=if(is.null(b)) NA_character_ else b$error,
    stringsAsFactors=FALSE,check.names=FALSE)
  if(chosen$ok) {
    fit <- chosen$fit
    # Keep algorithm column names unless they conflict with pair metadata.
    names(fit)[names(fit) %in% names(metadata)] <- paste0('fit_',names(fit)[names(fit) %in% names(metadata)])
    names(fit) <- make.unique(names(fit))
    rownames(fit) <- NULL
    results[[k]] <- cbind(metadata,fit)
  } else {
    # Failed pairs remain in the combined table, with missing fitted statistics.
    metadata$conv <- FALSE
    results[[k]] <- metadata
  }
  if(k %% 25L == 0L || k == n_pairs) message('Finished ',k,' / ',n_pairs,' pairs.')
}
total_end<-proc.time()[["elapsed"]]
combined <- dplyr::bind_rows(results)
combined$total_time<-total_end-total_start
output <- file.path(opt$out,paste0(opt$base,'_Res.txt'))
write.table(combined,output,sep='\t',row.names=FALSE,col.names=TRUE,quote=TRUE,na='NA')