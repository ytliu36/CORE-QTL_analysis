start <- proc.time()
suppressPackageStartupMessages(library(optparse))
option_list <- list(
  make_option('--sim', type='integer', default=1L, help='Positive replicate/array task ID'),
  make_option('--n_gene', type='integer', default=2L, help='Number of jointly simulated genes'),
  make_option('--mu', type='double', default=0, help='Expression rank: 0,100,200,400,800,1600,3200'),
  # ===== CHANGE 1 START: NEW COMMAND-LINE OPTIONS =====
  # ADDED: Proportion of unordered pairs with zero baseline AND genotype effect.
  make_option('--zero_prop', type='double', default=0, help='Proportion of pairs set to zero, between 0 and 1'),
  make_option('--mask_seed', type='integer', default=2026L, help='Seed for the shared zero pattern'),
  # ===== CHANGE 1 END =====
  make_option('--rho', type='double', default=0.3, help='Baseline latent correlation'),
  make_option('--prop_var', type='double', default=0.5),
  make_option('--prop_cov1', type='double', default=0.5),
  make_option('--prop_cov2', type='double', default=0.5),
  make_option('--prop_gene', type='double', default=0.2, help='Additive latent correlation slope per allele; independent of rho'),
  make_option('--seed', type='integer', default=42L, help='Seed for fixed genotypes; expression seed = seed + sim'),
  make_option('--theta_mode', type='character', default='fixed', help='fixed: original override; rank: rank-specific theta'),
  make_option('--barcodes', type='character', default=here("data","simulation","Barcodes.txt")),
  make_option('--depth', type='character', default=here("data","simulation","Seq_depth.txt")),
  make_option('--out', type='character', default='.')
)
opt <- parse_args(OptionParser(option_list=option_list))
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call.=FALSE)
check(!is.na(opt$sim) && opt$sim >= 1, '--sim must be a positive integer.')
check(!is.na(opt$n_gene) && opt$n_gene >= 2, '--n_gene must be at least 2.')
check(!is.na(opt$seed) && opt$seed >= 0 &&
        as.double(opt$seed) + opt$sim <= .Machine$integer.max, 'Invalid seed or seed + sim.')
check(is.finite(opt$prop_var) && opt$prop_var > 0 && opt$prop_var < 1, '--prop_var must be between 0 and 1.')
check(all(is.finite(c(opt$rho, opt$prop_gene, opt$prop_cov1, opt$prop_cov2))), 'Nonfinite correlation parameters.')
check(all(c(opt$prop_cov1, opt$prop_cov2) >= 0 & c(opt$prop_cov1, opt$prop_cov2) <= 1), 'Covariance proportions must lie in [0,1].')
check(opt$theta_mode %in% c('fixed','rank'), '--theta_mode must be fixed or rank.')
p <- opt$n_gene

# Each pair uses beta0 = rho * cov_max[j,k], beta1 = prop_gene * cov_max[j,k].
# Dividing by the level-specific SD products cancels cov_max[j,k].
r_ind <- (opt$prop_cov1 * opt$rho + opt$prop_cov2 * opt$prop_gene * (0:2)) / opt$prop_var
r_cell <- ((1-opt$prop_cov1) * opt$rho + (1-opt$prop_cov2) * opt$prop_gene * (0:2)) / (1-opt$prop_var)
# ===== CHANGE 2 START: REPLACES ORIGINAL make_chol / C_ind / C_cell BLOCK =====
# 2A. Select pairs to zero; mirror the mask to keep it symmetric.
# CHANGED: Random symmetric zero pattern, shared by all six matrices/tasks.
check(is.finite(opt$zero_prop) && opt$zero_prop >= 0 && opt$zero_prop <= 1,
      '--zero_prop must be between 0 and 1.')
check(!is.na(opt$mask_seed) && opt$mask_seed >= 0, 'Invalid --mask_seed.')
set.seed(opt$mask_seed)
pair_idx <- which(upper.tri(matrix(0, p, p)), arr.ind=TRUE)
n_pairs <- nrow(pair_idx)
n_zero <- as.integer(round(opt$zero_prop * n_pairs))
zero_pair <- rep(FALSE, n_pairs)
if (n_zero > 0L) zero_pair[sample.int(n_pairs, n_zero)] <- TRUE
mask <- matrix(0, p, p)
mask[pair_idx] <- as.numeric(!zero_pair)
mask <- mask + t(mask)

# 2B. Build all six matrices and find their smallest eigenvalue.
# A_k is the requested sparse off-diagonal correlation structure.
# R_k = I + A_k; a common alpha preserves zero entries and linearity in g.
raw_R <- lapply(c(r_ind, r_cell), function(r) diag(p) + r * mask)
min_eigen_before <- min(vapply(raw_R, function(R)
  min(eigen(R, symmetric=TRUE, only.values=TRUE)$values), numeric(1)))
# 2C. Shrink ALL off-diagonals by one common factor if necessary.
# This preserves exact zeros but can reduce the retained correlations.
pd_margin <- 1e-6
shrinkage_factor <- if (min_eigen_before < pd_margin) {
  (1 - pd_margin) / (1 - min_eigen_before)
} else 1
R_all <- lapply(raw_R, function(R)
  diag(p) + shrinkage_factor * (R - diag(p)))
min_eigen_after <- min(vapply(R_all, function(R)
  min(eigen(R, symmetric=TRUE, only.values=TRUE)$values), numeric(1)))
check(min_eigen_after > 0, 'Numerical failure: correlation matrix is not positive definite.')
# 2D. Extract the matrices and their Cholesky factors for simulation.
R_ind <- R_all[1:3]
R_cell <- R_all[4:6]
C_ind <- lapply(R_ind, chol)
C_cell <- lapply(R_cell, chol)
message(sprintf('Masked pairs: %d/%d (%.4f); common shrinkage factor: %.8g; minimum eigenvalue: %.8g',
                n_zero, n_pairs, n_zero/n_pairs, shrinkage_factor, min_eigen_after))
# ===== CHANGE 2 END =====

set.seed(opt$seed)
# Preserve the original pair exactly for n_gene=2. For larger simulations,
# repeat that pair unless a gene-specific parameter file is supplied.
rank_values <- list(
  '0'=list(mu=c(0.008078490,0.007963918), theta=c(7.24,6.81)),
  '100'=list(mu=c(5.480522e-04,5.473022e-04), theta=c(2.79,2.79)),
  '200'=list(mu=c(4.274750e-04,4.270815e-04), theta=c(2.68,2.68)),
  '400'=list(mu=c(3.100802e-04,3.098071e-04), theta=c(2.45,2.45)),
  '800'=list(mu=c(1.983893e-04,1.979841e-04), theta=c(2.21,2.20)),
  '1600'=list(mu=c(1.279871e-04,1.279304e-04), theta=c(1.89,1.89)),
  '3200'=list(mu=c(8.375906e-05,8.373963e-05), theta=c(1.46,1.46))
)
check(as.character(opt$mu) %in% names(rank_values), 'Unsupported --mu rank.')
pair <- rank_values[[as.character(opt$mu)]]
mu <- exp(runif(p,min = log(min(pair$mu)),max = log(max(pair$mu))))
theta <-if (opt$theta_mode == "fixed") {
  runif(p, min = 6.81, max = 7.24)
} else {
  rep(pair$theta, length.out = p)
}
genes <- paste0('gene', seq_len(p))

check(is.numeric(mu) && is.numeric(theta) && all(is.finite(mu)) && all(mu > 0) &&
        all(is.finite(theta)) && all(theta > 0), 'mu and theta must be finite and positive.')
check(!anyNA(genes) && all(nzchar(genes)) && !anyDuplicated(genes), 'Gene names must be nonempty and unique.')

bar <- read.table(opt$barcodes, header=TRUE, stringsAsFactors=FALSE,
                  colClasses='character', check.names=FALSE)
check(all(c('ind_ID','cell_ID') %in% names(bar)) && nrow(bar)>0, 'Barcodes require ind_ID and cell_ID columns.')
check(!anyNA(bar[,c('ind_ID','cell_ID')]) && all(nzchar(bar$ind_ID)) &&
        all(nzchar(bar$cell_ID)) && !anyDuplicated(bar$cell_ID), 'Missing IDs or duplicate cell IDs.')
subjects <- unique(bar$ind_ID)
n_sub <- length(subjects)

# Preserve the original design: same genotypes across array tasks.
set.seed(opt$seed)
g <- rbinom(n_sub, 2, 0.5)
ord <- order(g, seq_along(g))
subjects <- subjects[ord]
g <- g[ord]
bar <- bar[order(match(bar$ind_ID, subjects)), , drop=FALSE]
subject_index <- match(bar$ind_ID, subjects)
n_cell_ind <- tabulate(subject_index, nbins=n_sub)
n_cell <- nrow(bar)
Geno <- matrix(g, ncol=1, dimnames=list(subjects,'SNP'))
depth <- read.table(opt$depth, header=FALSE, row.names=1, check.names=FALSE)
check(ncol(depth)==1L, 'Seq_depth.txt must contain a cell ID and one numeric depth column.')
m <- match(bar$cell_ID, rownames(depth))
check(!anyNA(m), 'Some barcode cell IDs are absent from Seq_depth.txt.')
s <- depth[m,1]
check(is.numeric(s) && all(is.finite(s)) && all(s>=0), 'Sequencing depths must be finite and nonnegative.')


var_total <- mu^2/theta
var_ind <- opt$prop_var * var_total
var_cell <- (1-opt$prop_var) * var_total

seeds <- sample(1:1000000,opt$sim, replace = F)
set.seed(seeds[opt$sim])
normal_draw <- function(n, C) matrix(rnorm(n*p), nrow=n, ncol=p) %*% C
prob <- function(u) pmin(pmax(pnorm(u), .Machine$double.eps), 1-.Machine$double.eps)
z_ind <- matrix(NA_real_, n_sub, p)
for (k in 1:3) {
  idx <- which(g == k-1L)
  if (!length(idx)) next
  u <- normal_draw(length(idx), C_ind[[k]])
  for (j in seq_len(p)) {
    z_ind[idx,j] <- qgamma(prob(u[,j]), shape=mu[j]^2/var_ind[j], scale=var_ind[j]/mu[j])
  }
}
check(all(is.finite(z_ind)) && all(z_ind>0), 'Invalid subject effects; check parameter magnitudes.')
# Keep only counts for all cells. Latent cell matrices are subject-sized.
X <- matrix(0L, n_cell, p, dimnames=list(bar$cell_ID, genes))
last <- cumsum(n_cell_ind)
first <- last - n_cell_ind + 1L
for (i in seq_len(n_sub)) {
  rows <- seq.int(first[i], last[i])
  u <- normal_draw(length(rows), C_cell[[g[i]+1L]])
  for (j in seq_len(p)) {
    z <- qgamma(prob(u[,j]), shape=z_ind[i,j]^2/var_cell[j], scale=var_cell[j]/z_ind[i,j])
    lambda <- s[rows] * z
    check(all(is.finite(lambda)), 'Nonfinite Poisson means; check parameter magnitudes.')
    X[rows,j] <- rpois(length(rows), lambda)
  }
}
fmt <- function(x) gsub('\\.', '_', as.character(x))
# Preserve the old name exactly at n_gene=2; add gene count otherwise.
output_filename <- sprintf('sim%d_ind%d_cell%d_mu%s_rho%s_var%s_gene%s_cov_%s_%s',
                           opt$sim,n_sub,n_cell,as.character(opt$mu),fmt(opt$rho),fmt(opt$prop_var),
                           fmt(opt$prop_gene),fmt(opt$prop_cov1),fmt(opt$prop_cov2))
if (p != 2L) output_filename <- paste0(output_filename, '_ngene', p)
dir.create(opt$out, recursive=TRUE, showWarnings=FALSE)
check(dir.exists(opt$out), 'Cannot create output directory.')
# ===== CHANGE 3 START: ADD SPARSITY SETTINGS TO FILENAMES =====
# ADDED: Distinguish sparse scenarios in output filenames.
output_filename <- paste0(output_filename, '_zero', fmt(opt$zero_prop), '_mask', opt$mask_seed)
# ===== CHANGE 3 END =====
prefix <- file.path(opt$out, output_filename)
# Same whitespace/quoting/header conventions as the original output files.
write.table(X, paste0(prefix,'_Exp.txt'), row.names=TRUE, col.names=TRUE)
write.table(Geno, paste0(prefix,'_Geno.txt'), row.names=TRUE, col.names=TRUE)
# Preserve original depth update, generalized to all simulated genes.
Seq <- matrix(s + rowSums(X), ncol=1, dimnames=list(bar$cell_ID,NULL))
write.table(Seq, paste0(prefix,'_Seq.txt'), row.names=TRUE, col.names=FALSE)
if (opt$sim == 1) {
  write.table(data.frame(mu = mu, theta = theta),file = file.path(opt$out, "sim_params.txt"),sep = "\t",row.names = FALSE,col.names = TRUE,quote = FALSE)
}
print(proc.time()-start)