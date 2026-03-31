library(SeuratDisk)
library(Seurat)
library(dplyr)
library(plink2R)
library(optparse)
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

source(here("code","source","Spearman_Li.R"))

## This data is a ROSMAP scRNA-seq for Mathys et al.2023, and has been clean to contain only Microglia cells.
microglia<-readRDS("/real_data_dir/microglia_MIT_sct.rds")
## This data include the 20 significant microglia-specific eQTL of Fujita et al. 2024.
eQTL<-read.csv("real_data_dir/AD_eQTL.csv", header = T)[opt$npara,]

start<-proc.time()
snp<-eQTL$snps

chr<-eQTL$chr37
pos<-eQTL$pos37
gene1<-eQTL$gene_symbol
triple<-read.table(paste0(here("data","real_data","triplets_for_repilcation","MIT/"),"sig_triple_",snp,"_",gene1,".txt"), header = T, row.names = NULL)
gene2<-triple$Gene2
# Data Preparation
counts <- GetAssayData(microglia, assay = "SCT", layer = "data")

# Extract metadata and create barcode dataframe
barcode_df <- data.frame(
  ind_ID = microglia@meta.data$projid, ## different rna_seq data may have different individual variable name
  cell_ID = rownames(microglia@meta.data)
)
# Reorder rows by individual_id
barcode_df <- barcode_df %>% arrange(ind_ID)
Bar<-barcode_df[barcode_df$ind_ID != 'NA',]
## This data is a ROSMAP WGS for Mathys et al.2023, and has been cleaned.
genos = read_plink(paste0("/real_data_dir/WGS/plink_files_MIT/",chr),impute="avg")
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

## This data is a ROSMAP individual ID matching between WGS and scRNA-seq for Mathys et al.2023, and has been cleaned.
indID_match <- read.table("/real_data_dir/WGS_snRNAseq_sample_matching.txt")
id_map <- setNames(indID_match$projid, indID_match$geno_ID)
rownames(Geno) <- id_map[rownames(Geno)]
Bar<- Bar[Bar$ind_ID %in% rownames(Geno), ]


sig_coeQTL<-data.frame(
  SNP = character(),
  Gene1 = character(),
  Gene2 = character(),
  Corr = numeric(),
  z_stat = numeric(),
  sig_prop = numeric(),
  sprase = logical(), 
  stringsAsFactors = FALSE
)

for (i in 1:length(gene2)){
  selected_counts <- counts[c(gene1, gene2[i]), ]
  X <- t(as.matrix(selected_counts))
  co_eqtl<-coeQTL_li_test(as.matrix(X), Geno, Bar)
  new_row <- data.frame(
    SNP = snp,
    Gene1 = gene1,
    Gene2 = gene2[i],
    Corr = co_eqtl$Corr,
    z_stat = co_eqtl$z_stat,
    sig_prop = co_eqtl$sig_prop,
    sprase = co_eqtl$sprase,
    stringsAsFactors = FALSE
  )
  sig_coeQTL <- rbind(sig_coeQTL, new_row)
}
sig_coeQTL<-sig_coeQTL %>% filter(Gene1 != Gene2)
sig_coeQTL$p_values <- 2 * (1 - pnorm(abs(sig_coeQTL$z_stat)))

# Apply p-value adjustments
sig_coeQTL$bonferroni_pvalues <- p.adjust(sig_coeQTL$p_values, method = "bonferroni")
sig_coeQTL$FDR <- p.adjust(sig_coeQTL$p_values, method = "fdr")

print(paste0(opt$out, "sig_coeQTL_Li_", snp,"_", gene1,".txt"))
write.table(sig_coeQTL,paste0(opt$out, "sig_coeQTL_Li_", snp,"_", gene1,".txt"), col.names = TRUE, row.names = FALSE)
print("Finish co-eQTL mapping")