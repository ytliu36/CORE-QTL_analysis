library(Rcpp)
library(dplyr)
library(Seurat)
library(plink2R)
library(CSCORE)
library(optparse)
library(here)

# Define command-line arguments
option_list = list(
  make_option(c("--npara"), type="integer", default=1,
              help="Order of SNP to test"),
  make_option(c("--nmod"), type="integer", default=1,
              help="Order of gene module to test"),
  make_option(c("--perm"), type="logical", default=TRUE,
              help="Whether to run permutation test (TRUE/FALSE)"),
  make_option(c("--out"), type="character", default="/permutation_res_dir/",
              help="saving dictionary")
)
opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);
print(opt)

source(here("code","source","CORE_QTL.R"))
#sourceCpp(here("code","source","CORE_QTL_helper.cpp")) # use this if use CORE_QTL_wls_cpp()

## This data is a ROSMAP scRNA-seq for Fujita et al. 2024, and has been clean to contain only Microglia cells.
microglia <- readRDS("/real_data_dir/microglia_ROSMAP_slim.rds")
eQTL<-read.csv(here("data","real_data","AD_eQTL_37.csv"), header = T)[37,]
genes<-readRDS(here("data","real_data","module_5000_clean.rds"))[[opt$nmod]]

start<-proc.time()
set.seed(3618)
snp<-eQTL$refsnp_id
chr<-eQTL$chr_name
pos<-eQTL$chrom_start
print("Hand picked the SNP rs1582763, MAF 0.40")

# Data Preparation
counts <- GetAssayData(microglia,layer = "counts")
seq_depth <- as.data.frame(Matrix::colSums(counts))

# Extract metadata and create barcode dataframe
barcode_df <- data.frame(
  ind_ID = microglia@meta.data$individualID, ## different rna_seq data may have different individual variable name
  cell_ID = rownames(microglia@meta.data)
)
# Reorder rows by individual_id
barcode_df <- barcode_df %>% arrange(ind_ID)
Bar<-barcode_df[barcode_df$ind_ID != 'NA',]
## This data is a ROSMAP WGS for Fujita et al. 2024, and has been cleaned.
genos = read_plink(paste0("/real_data_dir/WGS/plink_files/chr",chr),impute="avg")
snp_idx <- which(genos$bim$V1 == chr
                 & genos$bim$V4 == pos)
if (length(snp_idx) == 0) {
  message("[ERROR] No matching SNP found for", snp, "at  chr=", chr, " pos=", pos, ". Terminating job.")
  quit(save = "no", status = 0)  # exit the Rscript with nonzero status
}
genotype_values <- genos$bed[, snp_idx]
Geno <- data.frame(
  SNP = genotype_values
)
rownames(Geno)<- genos$fam$V2
## This data is a ROSMAP individual ID matching between WGS and scRNA-seq for Fujita et al. 2024, and has been cleaned.
indID_match <- read.table("/real_data_dir/WGS_snRNAseq_sample_matching.txt")
id_map <- setNames(indID_match$individualID, indID_match$geno_ID)
rownames(Geno) <- id_map[rownames(Geno)]
Bar<- Bar[Bar$ind_ID %in% rownames(Geno), ]
if(snp == "rs199515"){
  Geno$SNP <- ifelse(
    Geno$SNP == 0, 2,
    ifelse(Geno$SNP == 2, 0,
           Geno$SNP)  # keep 1 as is
  )
}

if (opt$perm){
  seeds <- sample(1:1000000,opt$npara, replace = F)
  set.seed(seeds[opt$npara])
  Geno_perm <- Geno
  Geno_perm$SNP <- sample(Geno$SNP)  
  
  print(head(Geno))
  print(head(Geno_perm))
  table(Geno_perm)
}

sig_coeQTL<-data.frame(
  SNP = character(),
  Gene1 = character(),
  Gene2 = character(),
  Beta0 = numeric(),
  Beta1 = numeric(),
  Var0 = numeric(),
  Var1 = numeric(),
  z_stat = numeric(),
  stringsAsFactors = FALSE
)
for (i in 1:(length(genes)-1)){
  for (j in (i+1):length(genes)) {
    selected_counts <- counts[c(genes[i], genes[j]), ]
    X <- t(as.matrix(selected_counts))
    co_eqtl <- tryCatch({
      res <- CORE_QTL_wls_R(as.matrix(X), Geno_perm, Bar, seq_depth,1e-5, 15, Covar=NULL, Cell_covar = NULL, quantile_adj = FALSE)
      if (!res$conv) stop("Algorithm did not converge")
      res
    }, error = function(e) {
      # Try coeQTL_quan if coeQTL_test fails
      message(paste("Algorithm failed for",genes[i],"and", genes[j], "- trying quantile adjustment."))
      tryCatch({
        res2 <- CORE_QTL_wls_R(as.matrix(X), Geno_perm, Bar, seq_depth,1e-5, 15, Covar=NULL, Cell_covar = NULL, quantile_adj = TRUE)
        if (!res2$conv) stop("Quantile adjustment did not converge")
        res2
      }, error = function(e2) {
        message(paste("Both methods failed for", genes[i], "and",genes[j]))
        return(res2)
      })
    })
    
    if (!is.null(co_eqtl)) {
      new_row <- data.frame(
        SNP = snp,
        Gene1 = genes[i],
        Gene2 = genes[j],
        Beta0 = co_eqtl$Beta0,
        Beta1 = co_eqtl$Beta1,
        Var0 = co_eqtl$Var0,
        Var1 = co_eqtl$Var1,
        z_stat = co_eqtl$z_stat,
        conv = co_eqtl$conv,
        stringsAsFactors = FALSE
      )
      sig_coeQTL <- rbind(sig_coeQTL, new_row)
    }
    
    if (i %% 100 == 0) {
      print(i)
    }
  }
}
sig_coeQTL<-sig_coeQTL %>% filter(Gene1 != Gene2)
sig_coeQTL$p_values <- 2 * (1 - pnorm(abs(sig_coeQTL$z_stat)))

write.table(sig_coeQTL,paste0(opt$out, "sig_perm_", opt$npara ,"_module", opt$nmod,".txt"), col.names = TRUE, row.names = FALSE)
print("Finish co-eQTL mapping")
