#!/usr/bin/env python3
import sys
import argparse
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import fdrcorrection
from multiprocessing import Pool, cpu_count


def calculate_rpkm_significance(args):
    row, target_cols, other_cols = args
    try:
        target = np.log2(row[target_cols].dropna().astype(float).values + 1)
        others = np.log2(row[other_cols].dropna().astype(float).values + 1)
    except Exception:
        return np.nan, np.nan
    if len(target) < 1 or len(others) < 1:
        return np.nan, np.nan
    try:
        _, p = stats.mannwhitneyu(target, others, alternative='less')
        return p, np.mean(target) - np.mean(others)
    except Exception:
        return np.nan, np.nan


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-m", required=True)
    parser.add_argument("-r", required=True)
    parser.add_argument("-t", required=True)
    parser.add_argument("--p_value", type=float, default=0.05)
    parser.add_argument("--max_log2fc", type=float, default=-0.5)
    parser.add_argument("-o")
    parser.add_argument("--threads", type=int, default=64)
    args = parser.parse_args()

    print("loading...")
    occ = pd.read_csv(args.m, sep='\t')
    rpkm = pd.read_csv(args.r, sep='\t')
    df = pd.merge(occ, rpkm, on=['chrom', 'start', 'end'],
                  suffixes=('_occ', '_rpkm'))
    print('sites:', len(df))

    tissues = set(c.split('_')[0] for c in df.columns if '_rpkm' in c)
    if args.t not in tissues:
        sys.exit("tissue '%s' not in matrix; have: %s"
                 % (args.t, sorted(tissues)))
    print('tissues:', len(tissues))

    target_rpkm_cols = [c for c in df.columns
                        if c.startswith(args.t + '_') and '_rpkm' in c]
    other_rpkm_cols = [c for c in df.columns
                       if not c.startswith(args.t + '_') and '_rpkm' in c]
    print('target cols:', len(target_rpkm_cols),
          '/ other cols:', len(other_rpkm_cols))

    filtered = df.copy()
    print('analyze sites:', len(filtered))

    # === parallel block: unchanged ===
    chunk_size = len(filtered) // args.threads + 1
    results = []

    for i in range(0, len(filtered), chunk_size):
        chunk = filtered.iloc[i:i + chunk_size]
        with Pool(min(args.threads, cpu_count())) as pool:
            chunk_results = pool.map(
                calculate_rpkm_significance,
                [(row, target_rpkm_cols, other_rpkm_cols)
                 for _, row in chunk.iterrows()])
        results.extend(chunk_results)
    # === end parallel block ===

    p_values, log2fcs = zip(*results)
    filtered['p_value'] = p_values
    filtered['log2fc'] = log2fcs

    valid_mask = filtered['p_value'].notna()
    if valid_mask.sum() > 0:
        _, p_adj = fdrcorrection(filtered.loc[valid_mask, 'p_value'],
                                 alpha=args.p_value)
        filtered.loc[valid_mask, 'p_adj'] = p_adj
    else:
        filtered['p_adj'] = np.nan

    sig_mask = (filtered['p_adj'] <= args.p_value) & \
               (filtered['log2fc'] <= args.max_log2fc)
    significant = filtered[sig_mask].copy()
    print('hits:', len(significant))
    if len(significant) == 0:
        print('nothing passed')
        return

    for tissue in tissues:
        rpkm_cols = [c for c in df.columns
                     if c.startswith(tissue + '_') and '_rpkm' in c]
        if rpkm_cols:
            significant[tissue + '_mean_rpkm'] = \
                significant[rpkm_cols].mean(axis=1)

    other_tissues = [t for t in tissues if t != args.t]
    other_mean_cols = [t + '_mean_rpkm' for t in other_tissues
                       if t + '_mean_rpkm' in significant]
    if other_mean_cols:
        significant['specificity_score'] = \
            significant[other_mean_cols].max(axis=1) / \
            (significant[args.t + '_mean_rpkm'] + 0.001)
    else:
        significant['specificity_score'] = \
            1 / (significant[args.t + '_mean_rpkm'] + 0.001)

    significant = significant.sort_values('specificity_score', ascending=False)
    output_cols = (['chrom', 'start', 'end', 'p_value', 'p_adj', 'log2fc',
                    'specificity_score', args.t + '_mean_rpkm'] +
                   [t + '_mean_rpkm' for t in other_tissues
                    if t + '_mean_rpkm' in significant])

    if args.o:
        significant[output_cols].to_csv(args.o, sep='\t', index=False)
        print('wrote:', args.o)


if __name__ == '__main__':
    main()