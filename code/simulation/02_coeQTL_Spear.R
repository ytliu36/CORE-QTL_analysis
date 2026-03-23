library(dplyr)
library(optparse)
library(Matrix)
# Define command-line arguments
option_list <- list(
  make_option(c("--input"), type = "character", default = "/simulation_dir/",
              help = "Input direction"),
  make_option(c("--base"), type = "character", default = "base_name",
              help = "Simulation parameters"),
  make_option(c("--out"), type = "character", default = "/simulation_dir/",
              help = "Output name")
)
opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);
print(opt)

# Validate input arguments
if (is.null(opt$base) || is.null(opt$out) || is.null(opt$input)) {
  stop("Arguments --input --base --out are required.")
}

mu_value <- as.numeric(sub(".*_mu([0-9]+)_.*", "\\1", opt$base))
if (mu_value ==100){
  mu<-c(5.480522e-04,5.473022e-04)
} else if (mu_value ==200){
  mu<-c(4.274750e-04,4.270815e-04)
} else if (mu_value ==400){
  mu<-c(3.100802e-04,3.098071e-04)
} else if (mu_value ==800){
  mu<-c(1.983893e-04,1.979841e-04)
} else if (mu_value ==1600){
  mu<-c(1.279871e-04,1.279304e-04)
} else if (mu_value ==3200){
  mu<-c(8.375906e-05,8.373963e-05)
} else {
  mu<-c(0.008078490, 0.007963918)
}
# Simulated Data Loading
X<-read.table(paste0(opt$input, opt$base , "_Exp.txt"), header = T, row.names = 1)
# X as the sc count matrix is inputted as n_genes*n_cells
Bar<-read.table("/real_data_dir/ROSMAP_Microglia/Barcodes.txt", header = TRUE)
# barcode as the ind vs cell matrix is inputted as ind_ID:cell_ID
Geno<-read.table(paste0(opt$input, opt$base , "_Geno.txt"), header = T, row.names = 1)
# geno as the genotype matrix is inputted as n_ind*n_SNPs HERE I only have 1
seq_depth <-read.table(paste0(opt$input, opt$base , "_Seq.txt"), row.names = 1)
# seq_depth is a vector with all n_cells sequencing depth, could also be generated afterwards

print(nrow(Geno))
length(unique(Bar$ind_ID))

if(nrow(X) != nrow(seq_depth)){
  stop('The length of the sequencing depth must match the number of cells.')
}
if(!identical(rownames(X), Bar$cell_ID)){
  X <- X[rownames(X) %in% Bar$cell_ID, , drop = FALSE]
  Bar <- Bar[Bar$cell_ID %in% rownames(X), , drop = FALSE]
} # match the cells in barcode and X if they are not matched
if(length(unique(Bar$ind_ID))!=nrow(Geno)){
  stop('# of subject of genotype need to numch # of subject in scRNA-seq.')
}


compute_SCT <- function(X, seq_depth, mu, theta) {
  stopifnot(
    length(X) == length(seq_depth),
    is.numeric(X),
    is.numeric(seq_depth),
    length(mu) == 1,
    length(theta) == 1
  )
  # mean sequencing depth
  s_bar <- mean(seq_depth)
  # Pearson residual r
  r <- (X - seq_depth * mu) /
    sqrt(seq_depth * mu + (seq_depth^2) * mu^2 / theta)
  # corrected / normalized counts X_tilde
  X_tilde <- as.integer(
    sqrt(s_bar * mu + (s_bar^2) * mu^2 / theta) * (r) +
      s_bar * mu
  )
  X_tilde <- pmax(0L, X_tilde)
  return(list(
    r = r,
    X_tilde = X_tilde
  ))
}

coeQTL_li_test<-function(X, Geno, Bar, seq_depth, mu){
  # Subset for the two genes
  n_cell = nrow(Bar) # total number of cells
  n_gene = ncol(X)
  n_ind = length(unique(Bar[,1]))
  # match Geno with Bar$ind_ID
  ind_match <- match(unique(Bar$ind_ID), rownames(Geno))
  Geno <- Geno[ind_match, ]
  # group X from the same individual together and reorder seq_depth
  cell_match <- match(Bar$cell_ID, rownames(X))
  X <- X[cell_match, ]
  seq_depth<-as.vector(seq_depth[,1])
  seq_depth <- seq_depth[cell_match]
  
  # get a matching list of indexes and order it by indexes
  ind_cell<- split(seq_along(cell_match), Bar$ind_ID)
  ind_cell <- ind_cell[order(sapply(ind_cell, min))]
  n_ind_cell <- sapply(ind_cell, length)
  
  # dimension check
  if(nrow(X) != length(seq_depth)){
    stop('The length of the sequencing depth must match the number of cells.')
  }
  if(!identical(rownames(X), Bar$cell_ID)){
    X <- X[rownames(X) %in% Bar$cell_ID, , drop = FALSE]
    Bar <- Bar[Bar$cell_ID %in% rownames(X), , drop = FALSE]
  } # match the cells in barcode and X if they are not matched
  if(length(unique(Bar$ind_ID))!=length(Geno)){
    stop('# of subject of genotype need to numch # of subject in scRNA-seq.')
  }
  # normalization
  theta<-c(7.24, 6.81) 
  X_sct<-X
  for (i in 1:ncol(X)){
    X_sct[,i]<-compute_SCT(X[,i], seq_depth, mu[i], theta[i])[["X_tilde"]]
  }
  X<-log1p(X_sct)
  # co-eQTL filtering
  z_stat<-c()
  for (i in 1:n_ind){
    spearman_corr <- cor(X[ind_cell[[i]],1], X[ind_cell[[i]],2], method = "spearman")
    t<-spearman_corr * sqrt((n_ind_cell[i] - 2) / (1 - spearman_corr^2))
    z<-qnorm(pt(abs(t), df = (n_ind_cell[i] - 2), lower.tail = FALSE)) * sign(-t)
    z_stat<-c(z_stat, z)
  }
  
  alpha<-0.05
  sig_prop<-sum(abs(z_stat) > qnorm(1-(alpha/2)), na.rm = T)/ length(z_stat)
  
  # Remove NA values from z_stat and corresponding values in Geno
  valid_idx <- !is.na(z_stat)  # Identify non-NA indices
  
  # Compute Spearman correlation on filtered values
  cor_QTL <- cor(z_stat[valid_idx], Geno[valid_idx], method = "spearman")
  t_QTL<-cor_QTL * sqrt((sum(valid_idx) - 2) / (1 - cor_QTL^2))
  z_QTL<-qnorm(pt(abs(t_QTL), df = (sum(valid_idx) - 2), lower.tail = FALSE)) * sign(-t_QTL)
  
  result <- data.frame(
    Corr = cor_QTL,
    z_stat = z_QTL,
    sig_prop = sig_prop,
    sprase = sum(valid_idx)!=n_ind
  )
  return(result)
}

print("functions loaded")

## run Li
start_li<-Sys.time()
co_eqtli<-coeQTL_li_test(as.matrix(X), Geno, Bar, seq_depth, mu)
end_li<-Sys.time()

co_eqtli$time<-end_li-start_li
row.names(co_eqtli) = sub("_.*", "", opt$base)
write.table(co_eqtli, file = paste0(opt$out, opt$base, "_Li.txt"), row.names = T, col.names = T)

print("Finish co-eQTL mapping")


