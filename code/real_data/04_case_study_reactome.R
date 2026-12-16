suppressPackageStartupMessages(library(optparse))
options(stringsAsFactors = FALSE)

# nmod is the position in the 889-element Reactome list.
# Audit mode prints gene counts to the console without writing files.
opt <- parse_args(
  OptionParser(
    option_list = list(
      make_option(
        "--npara",
        type = "integer",
        default = 1L,
        help = "CSV SNP row: 1–75"
      ),
      make_option(
        "--nmod",
        type = "integer",
        default = 1L,
        help = "Module list position: 1–889"
      ),
      make_option(
        "--out",
        type = "character",
        default = "/case_stucy_res_dir/",
        help = "Output directory"
      ),
      make_option(
        "--audit-only",
        dest = "audit_only",
        action = "store_true",
        default = FALSE,
        help = "Print module sizes after top5k filtering, then exit"
      )
    )
  )
)

modules <- readRDS(
  here("/data/real_data/AJHG_PC_reactome.rds")
)

top5k <- readRDS(file.path(base_dir, "ROSMAP_microglia_top5k_genes.rds")) 
# Please make a list for top 5k exprssed genes in the data

# Check that the list matches the array configuration.
if (!is.list(modules) || length(modules) != 889L) {
  stop("Expected a list containing exactly 889 modules.")
}

# Preserve actual pathway IDs from the list names for later annotation.
if (
  is.null(names(modules)) ||
  anyNA(names(modules)) ||
  any(!nzchar(names(modules))) ||
  anyDuplicated(names(modules))
) {
  stop("Modules must have unique, nonempty pathway-ID names.")
}

# Module genes, top5k genes, and expression row names must use
# the same identifiers, e.g. all gene symbols.
if (!is.character(top5k) || !is.null(dim(top5k))) {
  stop("top5k must be a character vector of gene IDs/symbols.")
}

top5k <- unique(top5k[!is.na(top5k) & nzchar(top5k)])

# Remove missing and repeated genes within each module.
get_genes <- function(g) {
  if (!is.atomic(g) || !is.null(dim(g))) {
    stop("Each module must be a gene vector.")
  }
  
  g <- as.character(g)
  unique(g[!is.na(g) & nzchar(g)])
}

# Optional audit: print all module sizes; do not write an audit/status file.
if (isTRUE(opt$audit_only)) {
  all_genes <- lapply(modules, get_genes)
  n_top5k <- lengths(lapply(all_genes, intersect, y = top5k))
  
  audit <- data.frame(
    module_index = seq_along(modules),
    pathway_id = names(modules),
    n_module_genes = lengths(all_genes),
    n_top5k_genes = n_top5k,
    eligible = n_top5k > 4L
  )
  
  print(
    audit,
    row.names = FALSE,
    max = nrow(audit) * ncol(audit)
  )
  
  message(
    sum(audit$eligible),
    "/889 eligible modules before checking expression rows."
  )
  
  quit(save = "no", status = 0)
}

# Validate task indices.
if (
  is.na(opt$nmod) ||
  opt$nmod < 1L ||
  opt$nmod > length(modules)
) {
  stop("Invalid --nmod; expected 1–889.")
}

if (
  is.na(opt$npara) ||
  opt$npara < 1L ||
  opt$npara > 75L
) {
  stop("Invalid --npara; expected 1–75.")
}

# Direct positional lookup: no panel file.
pathway_id <- names(modules)[opt$nmod]
module_genes <- get_genes(modules[[opt$nmod]])

# Retain only genes in top5k.
genes <- intersect(module_genes, top5k)

message(
  "Module ", opt$nmod,
  " / PC ", pathway_id,
  ": ", length(module_genes), " original genes; ",
  length(genes), " genes in top5k."
)

# Successful skip BEFORE loading large expression/genotype datasets.
# There is NO upper gene-count cutoff.
if (length(genes) <= 4L) {
  message("Skipping: <=4 genes remain after top5k filtering.")
  quit(save = "no", status = 0)
}

# Read the SNP table and select one of its first 75 rows.
snps <- read.csv(
  file.path(base_dir, "AD_GWAS_37.csv"),
  check.names = FALSE
)

if (!all(c("refsnp_id", "chr_name", "chrom_start") %in% names(snps))) {
  stop("Missing SNP columns.")
}

if (nrow(snps) < 75L) {
  stop("CSV must contain at least 75 SNP rows.")
}

eQTL <- snps[opt$npara, , drop = FALSE]

snp <- as.character(eQTL$refsnp_id)
chr <- sub(
  "^chr", "",
  as.character(eQTL$chr_name),
  ignore.case = TRUE
)
pos <- suppressWarnings(as.numeric(eQTL$chrom_start))

if (
  is.na(snp) ||
  !nzchar(snp) ||
  is.na(chr) ||
  !is.finite(pos)
) {
  stop("Missing SNP identifier/location.")
}

# Include both module position and pathway ID in filenames.
safe_name <- function(x) {
  gsub("[^A-Za-z0-9_.-]", "_", x)
}

tag <- sprintf(
  "snpRow%d_%s_module%d_PC%s",
  opt$npara,
  safe_name(snp),
  opt$nmod,
  safe_name(pathway_id)
)

dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Rcpp)
  library(dplyr)
  library(Seurat)
  library(plink2R)
  library(CSCORE)
})

source(file.path(base_dir, "real_data_algorithm.R"))

microglia <- readRDS("/real_data_dir/microglia_ROSMAP_slim.rds")

counts <- GetAssayData(microglia, layer = "counts")

# Exclude selected genes that are absent from the count matrix.
missing_expression <- setdiff(genes, rownames(counts))

if (length(missing_expression)) {
  message(
    "Genes absent from counts: ",
    paste(missing_expression, collapse = ", ")
  )
}

genes <- intersect(genes, rownames(counts))

# Recheck eligibility after restricting to available expression rows.
if (length(genes) <= 4L) {
  message("Skipping: <=4 genes remain after checking expression rows.")
  quit(save = "no", status = 0)
}

# Build the cell-to-donor mapping.
meta <- microglia@meta.data

if (!"individualID" %in% names(meta)) {
  stop("Missing individualID metadata.")
}

Bar <- data.frame(
  ind_ID = as.character(meta$individualID),
  cell_ID = rownames(meta)
)

Bar <- Bar[
  !is.na(Bar$ind_ID) &
    nzchar(Bar$ind_ID) &
    Bar$ind_ID != "NA",
  ,
  drop = FALSE
]

# Load genotypes for the selected chromosome.
genos = read_plink(paste0("/real_data_dir/WGS/plink_files/chr",chr),impute="avg")

snp_idx <- which(
  as.character(genos$bim$V1) == chr &
    genos$bim$V4 == pos
)

# If multiple variants share a position, disambiguate using rsID.
if (length(snp_idx) > 1L) {
  snp_idx <- snp_idx[
    as.character(genos$bim$V2[snp_idx]) == snp
  ]
}

if (length(snp_idx) != 1L) {
  stop(
    "Expected one matching variant for ",
    snp, "; found ", length(snp_idx)
  )
}

geno_values <- as.numeric(genos$bed[, snp_idx])
geno_ids <- as.character(genos$fam$V2)

# Release the full chromosome genotype object.
rm(genos)
gc()

# This file must have a header containing geno_ID and individualID.
indID_match <- read.table("/real_data_dir/WGS_snRNAseq_sample_matching.txt")

if (!all(c("geno_ID", "individualID") %in% names(id_match))) {
  stop("Matching-file header must include geno_ID and individualID.")
}

id_match <- unique(id_match[, c("geno_ID", "individualID")])

if (anyDuplicated(id_match$geno_ID)) {
  stop("Ambiguous genotype-to-individual mapping.")
}

id_map <- setNames(id_match$individualID, id_match$geno_ID)

valid_id <- function(x) {
  !is.na(x) & nzchar(x) & x != "NA"
}

gid <- unname(id_map[geno_ids])
keep <- valid_id(gid) & is.finite(geno_values)

if (anyDuplicated(gid[keep])) {
  stop("Multiple genotype samples map to the same individual.")
}

Geno <- data.frame(
  SNP = geno_values[keep],
  row.names = gid[keep]
)

# Read donor-level covariates.
covariates <- read.table("/real_data_dir/ROSMAP_Columbia/covariates_with_hidden_batch.txt", header = TRUE)

if (!"sampleid" %in% names(covariates) || ncol(covariates) < 9L) {
  stop("Unexpected covariate layout.")
}

cid <- unname(id_map[as.character(covariates$sampleid)])

# Retain your original covariate selection.
Covar <- covariates[, 3:9, drop = FALSE]

if (!all(vapply(Covar, is.numeric, logical(1)))) {
  stop("Covariate columns 3:9 must be numeric; encode categories explicitly.")
}

keep <- valid_id(cid) &
  complete.cases(Covar) &
  apply(
    as.matrix(Covar),
    1,
    function(x) all(is.finite(x))
  )

if (anyDuplicated(cid[keep])) {
  stop("Multiple covariate rows map to the same individual.")
}

Covar <- Covar[keep, , drop = FALSE]
rownames(Covar) <- cid[keep]

# Keep donors represented in cells, genotypes, and covariates.
common_ids <- Reduce(
  intersect,
  list(Bar$ind_ID, rownames(Geno), rownames(Covar))
)

Bar <- Bar[
  Bar$ind_ID %in% common_ids &
    Bar$cell_ID %in% colnames(counts),
  ,
  drop = FALSE
]

Bar <- Bar[order(Bar$ind_ID, Bar$cell_ID), , drop = FALSE]

# Library sizes are calculated from ALL genes, not only module genes.
depth <- Matrix::colSums(counts)

Bar <- Bar[
  is.finite(depth[Bar$cell_ID]) &
    depth[Bar$cell_ID] > 0,
  ,
  drop = FALSE
]

if (!nrow(Bar)) {
  stop("No cells remain after matching samples and covariates.")
}

# Align donor-level inputs and cell-level inputs.
donors <- unique(Bar$ind_ID)

Geno <- Geno[donors, , drop = FALSE]
Covar <- Covar[donors, , drop = FALSE]

if (length(unique(Geno$SNP)) < 2L) {
  stop("SNP has no variation in retained donors.")
}

seq_depth <- data.frame(
  seq_depth = as.numeric(depth[Bar$cell_ID]),
  row.names = Bar$cell_ID
)

module_counts <- counts[genes, Bar$cell_ID, drop = FALSE]

rm(counts, microglia)
gc()

message(
  "PC ", pathway_id, ": ",
  length(genes), " genes, ",
  length(donors), " donors, ",
  nrow(Bar), " cells."
)

# Fit one gene pair and safely capture any failure.
fit_pair <- function(X, adjust) {
  tryCatch({
    z <- CORE_QTL_wls_R(
      X,
      Geno,
      Bar,
      seq_depth,
      1e-5,
      15,
      Covar = Covar,
      Cell_covar = NULL,
      quantile_adj = adjust
    )
    
    if (
      length(z$conv) != 1L ||
      is.na(z$conv) ||
      !as.logical(z$conv)
    ) {
      stop("Algorithm did not converge")
    }
    
    fields <- c("Beta0", "Beta1", "Var0", "Var1", "z_stat")
    
    valid_estimates <- vapply(
      fields,
      function(n) {
        is.numeric(z[[n]]) &&
          length(z[[n]]) == 1L &&
          is.finite(z[[n]])
      },
      logical(1)
    )
    
    if (!all(valid_estimates)) {
      stop("Nonfinite or missing model estimates")
    }
    
    list(result = z, error = "")
  }, error = function(e) {
    list(result = NULL, error = conditionMessage(e))
  })
}

# Preallocate result columns to reduce overhead for larger modules.
# Avoid creating a full combn matrix or a data.frame for every pair.
n_genes <- length(genes)
n_pairs <- choose(n_genes, 2)

message("Testing ", n_pairs, " gene pairs.")

res <- data.frame(
  snp_row = rep(opt$npara, n_pairs),
  SNP = rep(snp, n_pairs),
  module_index = rep(opt$nmod, n_pairs),
  pathway_id = rep(pathway_id, n_pairs),
  Gene1 = character(n_pairs),
  Gene2 = character(n_pairs),
  Beta0 = rep(NA_real_, n_pairs),
  Beta1 = rep(NA_real_, n_pairs),
  Var0 = rep(NA_real_, n_pairs),
  Var1 = rep(NA_real_, n_pairs),
  z_stat = rep(NA_real_, n_pairs),
  conv = rep(FALSE, n_pairs),
  quantile_adj = rep(FALSE, n_pairs),
  fit_message = character(n_pairs)
)

k <- 0L

for (i in seq_len(n_genes - 1L)) {
  for (j in seq.int(i + 1L, n_genes)) {
    k <- k + 1L
    
    pair <- genes[c(i, j)]
    
    # Convert only the two current genes to a dense matrix.
    X <- t(as.matrix(module_counts[pair, , drop = FALSE]))
    
    attempt <- fit_pair(X, FALSE)
    used_quantile <- FALSE
    errors <- attempt$error
    
    # Retry using quantile adjustment only when the first fit fails.
    if (is.null(attempt$result)) {
      used_quantile <- TRUE
      attempt <- fit_pair(X, TRUE)
      
      errors <- paste(
        errors,
        attempt$error,
        sep = "; quantile retry: "
      )
    }
    
    z <- attempt$result
    
    res$Gene1[k] <- pair[1]
    res$Gene2[k] <- pair[2]
    res$quantile_adj[k] <- used_quantile
    res$fit_message[k] <- errors
    
    if (!is.null(z)) {
      res$conv[k] <- TRUE
      
      for (field in c("Beta0", "Beta1", "Var0", "Var1", "z_stat")) {
        res[[field]][k] <- z[[field]]
      }
    }
    
    # Failed pairs retain NA estimates and their error messages.
    if (k %% 100L == 0L) {
      message(k, "/", n_pairs, " gene pairs completed.")
    }
  }
}

# Numerically stable two-sided p-values.
res$p_values <- 2*pnorm(abs(res$z_stat),lower.tail = FALSE)

# These corrections are WITHIN the current SNP–module job.
# They are not study-wide corrections across all 66,675 combinations.
# Include every attempted pair in the family size.
res$bonferroni_pvalues <- p.adjust(
  res$p_values,
  method = "bonferroni",
  n = nrow(res)
)

res$FDR <- p.adjust(
  res$p_values,
  method = "BH",
  n = nrow(res)
)

# Write only the analysis result file. No status files.
output_file <- file.path(
  opt$out,
  paste0("coeQTL_", tag, ".tsv")
)

write.table(
  res,
  output_file,
  sep = "\t",
  quote = TRUE,
  row.names = FALSE
)

n_ok <- sum(res$conv)

message("Results saved: ", output_file)

# Size exclusions exit successfully. Genuine fitting failures
# remain errors so Slurm does not report them as successful analyses.
if (n_ok == 0L) {
  stop("All pairs failed; inspect fit_message in the result file.")
}

message(
  "Finished: ", n_ok, "/", nrow(res),
  " successful fits; ",
  sum(res$FDR < 0.05, na.rm = TRUE),
  " with within-job FDR < 0.05.")