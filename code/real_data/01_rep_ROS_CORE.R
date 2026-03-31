library(Rcpp)
library(Seurat)
library(dplyr)
library(plink2R)
library(optparse)
library(CSCORE)
library(here)

# Define command-line arguments
option_list = list(
  make_option(c("--npara"), type="integer", default=1,
              help="order of eQTL to test"),
  make_option(c("--input"), type="character", default="/candidate_coeQTL_dir/",
              help="input dictionary"),
  make_option(c("--out"), type="character", default="/output_dir/",
              help="saving dictionary")
)
opt_parser = OptionParser(option_list=option_list);
opt = parse_args(opt_parser);
print(opt)

source(here("code","source","CORE_QTL.R"))
#sourceCpp(here("code","source","CORE_QTL_helper.cpp")) # use this if use CORE_QTL_wls_cpp()

## This data is a ROSMAP scRNA-seq for Fujita et al. 2024, and has been clean to contain only Microglia cells.
microglia <- readRDS("/real_data_dir/microglia_ROSMAP_slim.rds")
## This data include the 20 significant microglia-specific eQTL of Fujita et al. 2024.
eQTL<-read.csv("real_data_dir/AD_eQTL.csv", header = T)[opt$npara,]

start<-proc.time()
snp<-eQTL$snps
chr<-eQTL$chr37
pos<-eQTL$pos37
gene1<-eQTL$gene_symbol
triple<-read.table(paste0(here("data","real_data","triplets_for_repilcation","ROS/"),"sig_triple_",snp,"_",gene1,".txt"), header = T, row.names = NULL)
gene2<-triple$Gene2

# Data Preparation
counts <- GetAssayData(microglia, layer = "counts")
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
genos = read_plink(paste0("/real_data_dir/WGS/plink_files/",chr),impute="avg")
snp_idx <- which(genos$bim$V1 == as.numeric(gsub("chr", "", chr))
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
## This data is a ROSMAP covariates for Fujita et al. 2024, and has been cleaned.
covariates<-read.table("/real_data_dir/ROSMAP_Columbia/covariates_with_hidden_batch.txt", header = T)
rownames(covariates) <- id_map[covariates$sampleid]
Covar<-covariates[,3:9]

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
for (i in 1:length(gene2)) {
  selected_counts <- counts[c(gene1, gene2[i]), ]
  X <- t(as.matrix(selected_counts))
  co_eqtl <- tryCatch({
    res <- CORE_QTL_wls_R(as.matrix(X), Geno, Bar, seq_depth,1e-5, 15, Covar=Covar, Cell_covar = NULL, quantile_adj = FALSE)
    if (!res$conv) stop("coeQTL_test did not converge")
    res
  }, error = function(e) {
    # Try coeQTL_quan if coeQTL_test fails
    message(paste("coeQTL_test failed for", gene2[i], "- trying coeQTL_quan"))
    tryCatch({
      res2 <- CORE_QTL_wls_R(as.matrix(X), Geno, Bar, seq_depth,1e-5, 15, Covar=Covar, Cell_covar = NULL, quantile_adj = TRUE)
      if (!res2$conv) stop("coeQTL_quan did not converge")
      res2
    }, error = function(e2) {
      message(paste("Both methods failed for", gene2[i]))
      return(res2)
    })
  })
  
  if (!is.null(co_eqtl)) {
    new_row <- data.frame(
      SNP = snp,
      Gene1 = gene1,
      Gene2 = gene2[i],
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

sig_coeQTL<-sig_coeQTL %>% filter(Gene1 != Gene2)
sig_coeQTL$p_values <- 2 * (1 - pnorm(abs(sig_coeQTL$z_stat)))

# Apply p-value adjustments
sig_coeQTL$bonferroni_pvalues <- p.adjust(sig_coeQTL$p_values, method = "bonferroni")
sig_coeQTL$FDR <- p.adjust(sig_coeQTL$p_values, method = "fdr")

write.table(sig_coeQTL,paste0(opt$out, "sig_coeQTL_adj_", snp,"_", gene1,".txt"), col.names = TRUE, row.names = FALSE)
print("Finish co-eQTL mapping")
