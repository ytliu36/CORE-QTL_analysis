library(Rcpp)
library(dplyr)
library(optparse)
library(Matrix)
library(CSCORE)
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

# Simulated Data Loading
X<-read.table(paste0(opt$input, opt$base , "_Exp.txt"), header = T, row.names = 1)
# X as the sc count matrix is inputted as n_genes*n_cells
Bar<-read.table("/real_data_dir/ROSMAP_Microglia/Barcodes.txt", header = T)
# barcode as the ind vs cell matrix is inputted as ind_ID:cell_ID
Geno<-read.table(paste0(opt$input, opt$base , "_Geno.txt"), header = T, row.names = 1)
# geno as the genotype matrix is inputted as n_ind*n_SNPs HERE I only have 1
seq_depth <-read.table(paste0(opt$input, opt$base , "_Seq.txt"), row.names = 1)
# seq_depth is a vector with all n_cells sequencing depth, could also be generated afterwards
paras <-read.table(paste0(opt$input, opt$base , "_paras.txt"), header = T)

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

source(here("code","source","CORE_QTL.R"))
#sourceCpp(here("code","source","CORE_QTL_helper.cpp")) # use this if use CORE_QTL_wls_cpp()

print("functions loaded")

## run gee
start_gee<-Sys.time()
co_eqtl <- tryCatch({
  res <- CORE_QTL_wls_R(as.matrix(X), Geno, Bar, seq_depth, Covar = NULL, Cell_covar = NULL, quantile_adj = FALSE)
  if (!res$conv) stop("Algorithm did not converge")
  res
}, error = function(e) {
  # Try coeQTL_quan if coeQTL_test fails
  message(paste("Algorithm failed - trying quantile adjustment."))
  tryCatch({
    res2 <- CORE_QTL_wls_R(as.matrix(X), Geno, Bar, seq_depth, Covar = NULL, Cell_covar = NULL, quantile_adj = TRUE)
    if (!res2$conv) stop("Quantile adjustment did not converge")
    res2
  }, error = function(e2) {
    message(paste("Both methods failed"))
    return(res2)
  })
})
end_gee<-Sys.time()

co_eqtl$time<-end_gee-start_gee
row.names(co_eqtl) = sub("_.*", "", opt$base)
write.table(co_eqtl, file = paste0(opt$out, opt$base, "_Res.txt"), row.names = T, col.names = T)
print("Finish co-eQTL mapping")


