#!/usr/bin/env python3
import argparse
import inspect
import itertools
from pathlib import Path
import time
import warnings

import numpy as np
import pandas as pd


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_r_matrix(path):
    # R write.table uses a header one field shorter than the data rows.
    # Read strings first so cell/subject IDs with leading zeros survive.
    frame = pd.read_csv(path, sep=r'\s+', header=0, index_col=0,
                        dtype=str, keep_default_na=False)
    require(frame.index.is_unique, f'Duplicate row IDs in {path}')
    require(frame.columns.is_unique, f'Duplicate columns in {path}')
    return frame.apply(pd.to_numeric, errors='raise')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True)
    parser.add_argument('--base', required=True)
    parser.add_argument('--barcodes', default='/sulab/users/yli2635/memento/data/ROSMAP_Microglia/Barcodes.txt')
    parser.add_argument('--counts', default='/sulab/users/yli2635/memento/data/ROSMAP_Microglia/ROSMAP_Microglia_count.mtx')
    parser.add_argument('--counts-orientation', choices=['cells-by-genes', 'genes-by-cells'], default='cells-by-genes')
    parser.add_argument('--num-boot', type=int, default=5000)
    parser.add_argument('--num-cpus', type=int, default=1)
    parser.add_argument('--seed', type=int, default=36)
    parser.add_argument('--capture-rate', type=float, default=0.07)
    parser.add_argument('--min-perc-group', type=float, default=-0.01,
                        help='Preserves original gene-filter setting; -0.01 retains all genes at this filter')
    args = parser.parse_args()
    require(args.num_boot > 0 and args.num_cpus > 0,
            'Bootstrap count and CPUs must be positive.')
    require(0 <= args.seed < 2**32, 'Seed must lie in [0, 2**32).')
    require(0 < args.capture_rate < 1, 'Capture rate must be between zero and one.')
    require(np.isfinite(args.min_perc_group) and -1 < args.min_perc_group <= 1,
            'Invalid min-perc-group.')

    import scipy.sparse as sp
    from scipy.io import mmread
    import anndata
    import memento

    input_dir = Path(args.input)
    out_dir = input_dir
    expr = read_r_matrix(input_dir / f'{args.base}_Exp.txt')
    geno = read_r_matrix(input_dir / f'{args.base}_Geno.txt')
    require(expr.shape[0] > 0 and expr.shape[1] >= 2, 'Need cells and at least two module genes.')
    module_genes = expr.columns.tolist()
    values = expr.to_numpy(dtype=float)
    require(np.isfinite(values).all() and (values >= 0).all() and
            (values == np.floor(values)).all(), 'Expression must contain nonnegative integer counts.')
    require(geno.shape[1] == 1, 'Expected exactly one SNP column.')
    require(np.isfinite(geno.to_numpy(dtype=float)).all(), 'Genotypes must be finite.')
    # CHANGED: Accept SNP or SNP1 (or another sole column name).
    snp = geno.columns[0]
    require(snp not in ['ind_ID', 'cell_ID', 'capture_rate'], 'SNP column name conflicts with metadata.')

    bar = pd.read_csv(args.barcodes, sep=r'\s+', dtype=str, keep_default_na=False)
    require({'ind_ID', 'cell_ID'}.issubset(bar.columns), 'Barcodes need ind_ID and cell_ID columns.')
    require(bar.cell_ID.is_unique and bar.cell_ID.ne('').all() and bar.ind_ID.ne('').all(),
            'Barcode IDs must be nonempty; cell IDs must be unique.')
    # Match module cells to ORIGINAL barcode order before subsetting background rows.
    cell_positions = pd.Index(bar.cell_ID).get_indexer(expr.index)
    require((cell_positions >= 0).all(), 'Some expression cells are absent from barcodes.')
    obs = bar.iloc[cell_positions][['ind_ID', 'cell_ID']].copy()
    obs.index = expr.index.copy()
    obs[snp] = obs.ind_ID.map(geno.iloc[:, 0])
    require(obs[snp].notna().all(), 'Some expression subjects have no genotype.')
    require(obs[snp].nunique() >= 2, 'Genotype has no variation.')
    require(not obs.ind_ID.str.contains('^', regex=False).any(), 'Subject IDs cannot contain the Memento delimiter ^.')

    background = mmread(args.counts)
    background = sp.csr_matrix(background)
    if args.counts_orientation == 'genes-by-cells':
        background = background.T.tocsr()
    require(background.shape[0] == len(bar),
            'Background cell dimension does not match original barcode rows. Check --counts-orientation.')
    background = background[cell_positions, :].tocsr()
    require(np.isfinite(background.data).all() and (background.data >= 0).all() and
            (background.data == np.floor(background.data)).all(), 'Background counts must be nonnegative integers.')
    # Matrix Market files have no cell labels: row ordering cannot be verified
    # from their dimensions alone. The original barcode order is required.
    background_prefix = '__background_'
    while any(g.startswith(background_prefix) for g in module_genes):
        background_prefix = '_' + background_prefix
    background_names = [f'{background_prefix}{j}' for j in range(background.shape[1])]
    matrix = sp.hstack([sp.csr_matrix(values), background], format='csr')
    adata = anndata.AnnData(X=matrix, obs=obs,
                           var=pd.DataFrame(index=module_genes + background_names))
    adata.obs['capture_rate'] = args.capture_rate
    del values, background, matrix, expr
    pairs = list(itertools.combinations(module_genes, 2))
    print(f'{len(module_genes)} module genes; {len(pairs)} unique pairs.', flush=True)

    # CHANGED: Total computation includes setup/1D moments and all 2D tests.
    # It excludes loading, alignment, AnnData construction and output writing.
    total_start = time.perf_counter()
    np.random.seed(args.seed)
    memento.setup_memento(adata, q_column='capture_rate')
    memento.create_groups(adata, label_columns=[snp, 'ind_ID'])
    memento.compute_1d_moments(adata, min_perc_group=args.min_perc_group)
    sample_meta = memento.get_groups(adata)
    require(len(sample_meta) >= 3, 'Fewer than three retained groups.')
    treatment = sample_meta[[snp]].apply(pd.to_numeric, errors='raise')
    require(np.isfinite(treatment.to_numpy()).all() and treatment[snp].nunique() >= 2,
            'Genotype must vary across retained groups.')
    # CHANGED: Subject dummies span the genotype vector (one genotype/subject).
    # Use subjects for grouping, NOT as fixed-effect covariates in this design.
    covariate = pd.DataFrame({'intercept': np.ones(len(sample_meta))}, index=sample_meta.index)
    require(np.linalg.matrix_rank(np.column_stack([covariate, treatment])) == 2,
            'Genotype design is rank deficient.')

    kept = set(adata.var_names)
    records = {pair: dict(gene1=pair[0], gene2=pair[1], status='not_tested', error='') for pair in pairs}
    eligible = []
    for pair in pairs:
        if all(g in kept for g in pair):
            eligible.append(pair)
        else:
            records[pair].update(status='filtered', error='Gene removed by Memento filtering.')
    # Newer releases expose random_state explicitly; older releases use NumPy.
    supports_seed = 'random_state' in inspect.signature(memento.ht_2d_moments).parameters
    if not supports_seed:
        warnings.warn('This Memento API has no explicit random_state; NumPy is seeded, but worker-level reproducibility is version dependent.')
    # CHANGED: Submit the entire module's eligible pairs together, once.
    # The API requires pair identifiers, but users only supply the module file.
    if eligible:
        try:
            memento.compute_2d_moments(adata, eligible)
            np.random.seed(args.seed)
            kwargs = dict(treatment=treatment, covariate=covariate,
                          num_boot=args.num_boot, verbose=1, num_cpus=args.num_cpus)
            if supports_seed:
                kwargs['random_state'] = args.seed
            memento.ht_2d_moments(adata, **kwargs)
            result = memento.get_2d_ht_result(adata)
            needed = {'gene_1', 'gene_2', 'corr_coef', 'corr_se', 'corr_pval'}
            require(needed.issubset(result.columns), 'Unexpected Memento result schema; check installed version.')
            require(not result.duplicated(['gene_1', 'gene_2']).any(), 'Duplicate pair results.')
            found = set()
            for row in result.to_dict('records'):
                pair = (row.pop('gene_1'), row.pop('gene_2'))
                require(pair in eligible, 'Memento returned an unexpected gene pair.')
                found.add(pair)
                numeric = [row['corr_coef'], row['corr_se'], row['corr_pval']]
                ok = np.isfinite(numeric).all() and row['corr_se'] >= 0 and 0 <= row['corr_pval'] <= 1
                records[pair].update(row)
                records[pair].update(status='success' if ok else 'failed',
                                     error='' if ok else 'Nonfinite or invalid fitted statistics.')
            for pair in set(eligible) - found:
                records[pair].update(status='failed', error='No result returned for pair.')
        except Exception as exc:
            warnings.warn(f'Module test failed: {exc}')
            for pair in eligible:
                records[pair] = dict(gene1=pair[0], gene2=pair[1], status='failed', error=str(exc))
        print(f'Processed {len(eligible)} eligible module pairs together.', flush=True)

    combined = pd.DataFrame([records[pair] for pair in pairs])
    for name in ['corr_coef', 'corr_se', 'corr_pval']:
        if name not in combined:
            combined[name] = np.nan
    combined.insert(0, 'simulation', args.base)
    # One module-wide elapsed time, repeated on each result row; do not sum.
    combined['total_time'] = time.perf_counter() - total_start
    output = out_dir / f'{args.base}_Mem.txt'
    combined.to_csv(output, sep='\t', index=False, na_rep='NA')
    print(combined.head().to_string(index=False), flush=True)
    print(f'Saved {len(combined)} pairs to {output}; {combined.status.value_counts().to_dict()}', flush=True)
    # Do not report an entirely failed/filtered run as a successful HPC task.
    return 0 if combined.status.eq('success').any() else 1


if __name__ == '__main__':
    raise SystemExit(main())