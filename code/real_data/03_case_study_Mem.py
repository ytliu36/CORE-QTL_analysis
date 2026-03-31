import scanpy as sc
import seaborn as sns
import pandas as pd
from pandas_plink import read_plink
import matplotlib.pyplot as plt
import numpy as np
import scipy.stats as stats
import scipy.sparse as sp
from scipy.io import mmread
import itertools
import memento
import statsmodels.formula.api as smf
import statsmodels.api as sm
import os
import pickle as pkl
import anndata
import argparse
import sys

# Set up argument parser
parser = argparse.ArgumentParser(description="Process input and output files.")
parser.add_argument("--input", required=True, help="Input file dir")
parser.add_argument("--base", required=True, help="Input file index (int)")
args = parser.parse_args()

file_path = args.input
base = int(args.base)

# Load eQTL table and extract the current entry
eQTL = pd.read_csv("/data/real_data/AD_GWAS_37.csv", index_col=False)

chr37 = eQTL.iloc[base]['chr_name']
pos37 = eQTL.iloc[base]['chrom_start']
snp = eQTL.iloc[base]['refsnp_id']
print(snp)

# Load PLINK files
## This data is a ROSMAP WGS for Fujita et al. 2024, and has been cleaned.
bim, fam, bed = read_plink(f"/real_data_dir/WGS/plink_files/chr{chr37}")

# Locate SNP by position
snp_row = bim[bim['pos'] == pos37]
if snp_row.empty:
    print(f"No SNP found at position {pos37}")
    sys.exit(1)

snp_index = snp_row.index[0]
snp_name = snp_row['snp'].values[0]
snp_genotypes = bed[snp_index].compute()

sample_ids = fam['iid'].values
snp_df = pd.DataFrame({
    'sample_id': sample_ids,
    'snp': snp_genotypes
})

# Match genotype IDs to RNA-seq sample IDs
## This data is a ROSMAP individual ID matching between WGS and scRNA-seq for Fujita et al. 2024, and has been cleaned.
match_df = pd.read_csv(
    "/real_data_dir/WGS_snRNAseq_sample_matching.txt",
    sep=" "
)

# Map genotype ID to individual ID
snp_df['individualID'] = snp_df['sample_id'].map(
    match_df.set_index('geno_ID')['individualID']
)

# Drop missing mappings
snp_df.dropna(subset=['individualID'], inplace=True)
# covariates
## This data is a ROSMAP covariates for Fujita et al. 2024, and has been cleaned.
covariates = pd.read_csv(
    "/real_data_dir/ROSMAP_Columbia/covariates_with_hidden_batch.txt",
    sep="\t",   # read.table() default
    header=0
)

cov_subset = covariates[['sampleid', 'msex', 'Study']].copy()
cov_subset['individualID'] = cov_subset['sampleid'].map(
    match_df.set_index('geno_ID')['individualID']
)

# merge only msex and Study into snp_df
snp_df = snp_df.merge(
    cov_subset[['individualID', 'msex', 'Study']],
    on='individualID',
    how='left'
)
print(snp_df.head())

# Load scRNA-seq data
## This data is a ROSMAP scRNA-seq for Fujita et al. 2024, and has been clean to contain only Microglia cells.
microglia = sc.read('/real_data_dir/microglia_with_counts.h5ad')
obs_with_index = microglia.obs.copy()
obs_with_index['cell_id'] = obs_with_index.index

# Merge genotype info with AnnData obs
merged_obs = obs_with_index.merge(
    snp_df,
    how='inner',
    left_on='individualID',
    right_on='individualID'
)

matched_cell_ids = merged_obs['cell_id']
microglia_subset = microglia[matched_cell_ids].copy()
microglia_subset.obs = merged_obs

# --- NEW CODE: Remove individuals with NA genotype ---
good_inds = microglia_subset.obs['snp'].notna()
microglia_subset = microglia_subset[good_inds].copy()

# Run Memento
microglia_subset.obs['capture_rate'] = 0.07
memento.setup_memento(microglia_subset, q_column='capture_rate')
memento.create_groups(microglia_subset, label_columns=['snp', 'individualID','msex','Study'])
memento.compute_1d_moments(microglia_subset, min_perc_group=0.1)

# Prepare metadata
sample_meta = memento.get_groups(microglia_subset)
sample_meta['individualID'] = sample_meta['individualID'].astype('category')
treatment_df = sample_meta[['snp']]
cov_df = sample_meta[['individualID', 'msex', 'Study']].copy()
projid_dummies = pd.get_dummies(cov_df['individualID'].astype('category'))
cov_df = pd.concat(
    [projid_dummies, cov_df[['msex', 'Study']]],
    axis=1
)

# Load gene pairs
df = pd.read_csv("/data/real_data/all_pairs.txt", sep="\t")  # or sep="," depending on how you wrote it

# Convert to list of tuples (Gene1, Gene2)
gene_pairs = list(df[['Gene1', 'Gene2']].itertuples(index=False, name=None))

print("Example gene pairs:", gene_pairs[:5])

# Compute 2D moments and run hypothesis test
memento.compute_2d_moments(microglia_subset, gene_pairs)
memento.ht_2d_moments(
    microglia_subset,
    treatment=treatment_df,
    covariate=cov_df,
    num_boot=5000,
    verbose=1,
    num_cpus=6
)

# Save results
result_2d = memento.get_2d_ht_result(microglia_subset)
output_file = os.path.join(file_path, f"sig_coeQTL_mem_{snp}.txt")
result_2d.to_csv(output_file, sep=" ")

print(f"Saved result to {output_file}")

