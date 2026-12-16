suppressPackageStartupMessages({
  library(dplyr)
  library(optparse)
})
option_list <- list(
  make_option('--input', type='character', default=NULL, help='Simulation input directory'),
  make_option('--base', type='character', default=NULL, help='Simulation filename stem, without _Exp.txt'),
  make_option('--out', type='character', default=NULL, help='Results directory'),
  make_option('--barcodes', type='character', default=here("data","simulation","Barcodes.txt"))
)
opt <- parse_args(OptionParser(option_list=option_list))
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call.=FALSE)
check(all(vapply(opt[c('input','base','out')], function(x) !is.null(x) && nzchar(x), logical(1))),
      'Arguments --input, --base, and --out are required.')
read_sim <- function(suffix, header=TRUE) {
  read.table(file.path(opt$input,paste0(opt$base,suffix)), header=header,
             row.names=1, check.names=FALSE, stringsAsFactors=FALSE)
}
# Simulation expression output is CELLS x GENES.
total_start <- proc.time()[['elapsed']]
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

# CHANGED: Only read the shared two-column file in the simulation directory.
# Simulation --out is this testing script's --input.
parameter_source <- file.path(opt$input, 'sim_params.txt')
check(file.exists(parameter_source),
      paste('Missing shared simulation parameter file:', parameter_source))
pars <- read.table(parameter_source, header=TRUE, check.names=FALSE,
                   stringsAsFactors=FALSE)
check(identical(names(pars), c('mu', 'theta')),
      'sim_params.txt must contain exactly two columns named mu and theta, in that order.')
check(nrow(pars)==ncol(X),
      'sim_params.txt must have exactly one row per expression gene.')
# Row j corresponds to column j in the expression file.
pars$gene <- colnames(X)
pars <- pars[,c('gene','mu','theta'),drop=FALSE]
# END CHANGED PARAMETER-LOADING BLOCK
check(is.numeric(pars$mu) && is.numeric(pars$theta) &&
        all(is.finite(pars$mu) & pars$mu>0) && all(is.finite(pars$theta) & pars$theta>0),
      'Gene mu and theta must be positive finite numbers.')
message('Normalization parameters: ',parameter_source)

# Same Pearson-residual correction and truncation as the original function.
# trunc() preserves integer-valued counts without 32-bit integer overflow.
#total_start <- proc.time()[['elapsed']]
s <- seq_depth[[1]]
s_bar <- mean(s)
for (j in seq_len(ncol(X))) {
  x <- X[[j]]
  check(all(is.finite(x) & x>=0),'Counts must be finite and nonnegative.')
  mu <- pars$mu[j]
  theta <- pars$theta[j]
  residual <- (x-s*mu)/sqrt(s*mu+(s*mu)^2/theta)
  corrected <- pmax(0,trunc(sqrt(s_bar*mu+(s_bar*mu)^2/theta)*residual+s_bar*mu))
  check(all(is.finite(corrected)),'Nonfinite normalized counts.')
  X[[j]] <- log1p(corrected)
}


# This is the original t approximation for Spearman correlations, evaluated
# in log probability space to avoid numerical underflow for tiny p-values.
# Perfect +/-1 correlations legitimately produce +/-Inf scores; retain them
# because the second-stage Spearman test uses ranks, as in the original code.
z_from_r <- function(r,n) {
  out <- rep(NA_real_,length(r))
  ok <- is.finite(r) & n>2
  rr <- pmin(1,pmax(-1,r[ok]))
  tt <- rr*sqrt((n-2)/pmax(0,1-rr^2))
  out[ok] <- qnorm(pt(abs(tt),df=n-2,lower.tail=FALSE,log.p=TRUE),
                   log.p=TRUE)*sign(-tt)
  out
}
pairs <- combn(seq_len(ncol(X)),2L)
n_pairs <- ncol(pairs)
n_ind <- length(subjects)
# Index by explicit subject order so scores align exactly with Geno.
groups <- split(seq_len(nrow(X)),factor(Bar$ind_ID,levels=subjects))
z_subject <- matrix(NA_real_,n_ind,n_pairs)

message('Computing within-subject correlations for ',n_pairs,' unique gene pairs.')
for (i in seq_len(n_ind)) {
  rows <- groups[[i]]
  if(length(rows)<3L) next
  xx <- as.matrix(X[rows,,drop=FALSE])
  variable <- apply(xx,2L,function(v) length(unique(v))>1L)
  if(sum(variable)<2L) next
  # Compute all correlations once per subject rather than once per pair.
  R <- matrix(NA_real_,ncol(X),ncol(X))
  R[variable,variable] <- cor(xx[,variable,drop=FALSE],method='spearman')
  r <- R[cbind(pairs[1,],pairs[2,])]
  z_subject[i,] <- z_from_r(r,length(rows))
}

results <- vector('list',n_pairs)
for (k in seq_len(n_pairs)) {
  pair_started <- proc.time()[['elapsed']]
  z <- z_subject[,k]
  valid <- !is.na(z)
  n_valid <- sum(valid)
  # Preserve the original denominator: ALL subjects, including undefined ones.
  sig_prop <- sum(abs(z)>qnorm(0.975),na.rm=TRUE)/n_ind
  fit <- tryCatch({
    check(n_valid>=3L,'Fewer than three subjects with defined correlation scores.')
    gg <- Geno[[1]][valid]
    zz <- z[valid]
    check(length(unique(gg))>1L,'Genotype is constant among valid subjects.')
    check(length(unique(zz))>1L,'Correlation scores are constant among valid subjects.')
    r <- cor(zz,gg,method='spearman')
    check(is.finite(r),'Undefined genotype-score correlation.')
    zq <- z_from_r(r,n_valid)
    list(Corr=r,z_stat=zq,p_value=2*pnorm(-abs(zq)),status='success',error=NA_character_)
  },error=function(e) list(Corr=NA_real_,z_stat=NA_real_,p_value=NA_real_,
                           status='failed',error=conditionMessage(e)))
  results[[k]] <- data.frame(simulation=opt$base,
                             gene1=names(X)[pairs[1,k]],gene2=names(X)[pairs[2,k]],
                             Corr=fit$Corr,z_stat=fit$z_stat,p_value=fit$p_value,sig_prop=sig_prop,
                             sprase=n_valid!=n_ind, # Retained original spelling for compatibility.
                             n_subjects=n_ind,n_valid=n_valid,status=fit$status,error=fit$error,
                             time_seconds=proc.time()[['elapsed']]-pair_started,
                             stringsAsFactors=FALSE)
}
total_end<-proc.time()[['elapsed']]
combined <- dplyr::bind_rows(results)
combined$total_time<-total_end-total_start
# Adjust across the full planned family, including pairs with missing p-values.
combined$p_adj_BH <- p.adjust(combined$p_value,method='BH',n=n_pairs)
dir.create(opt$out,recursive=TRUE,showWarnings=FALSE)
check(dir.exists(opt$out),'Cannot create output directory.')
prefix <- file.path(opt$out,paste0(opt$base,'_Li'))
write.table(combined,paste0(prefix,'.txt'),sep='\t',row.names=FALSE,quote=TRUE,na='NA')