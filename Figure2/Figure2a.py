#!/usr/bin/env python3

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib import rcParams
from matplotlib.lines import Line2D


def load_and_prepare_data(bed_file, rpkm_file, target_tissue):
    print("loading data...")

    bed = pd.read_csv(bed_file, sep='\t', header=None,
                      names=['chrom', 'start', 'end'])[['chrom', 'start', 'end']]
    rpkm = pd.read_csv(rpkm_file, sep='\t')
    df = pd.merge(bed, rpkm, on=['chrom', 'start', 'end'])

    samples = [c for c in df.columns if c not in ('chrom', 'start', 'end')]
    tissues = [s.split('_')[0] if '_' in s else 'unknown' for s in samples]

    # wide -> long; one row per (site, sample)
    plot_df = pd.concat([
        pd.DataFrame({
            'chrom':     df['chrom'],
            'start':     df['start'],
            'end':       df['end'],
            'tissue':    tissue,
            'sample':    sample,
            'rpkm':      df[sample],
            'log2_rpkm': np.log2(df[sample] + 1),
        })
        for sample, tissue in zip(samples, tissues)
    ], ignore_index=True)

    plot_df['group'] = np.where(plot_df['tissue'] == target_tissue,
                                target_tissue, 'other')

    n_target = sum(1 for t in tissues if t == target_tissue)
    print(f"  sites: {len(bed)}")
    print(f"  {target_tissue} samples: {n_target}")
    print(f"  other samples: {len(tissues) - n_target}")
    return plot_df


def plot_rpkm_distribution(plot_df, target_tissue, output_prefix):
    print("plotting...")

    rcParams['font.family'] = 'Arial'
    plt.style.use('seaborn-whitegrid')

    fig, ax = plt.subplots(figsize=(8, 5))

    # trim tails so the KDE isn't stretched by outliers
    vals = plot_df['log2_rpkm'].values
    xmin = np.percentile(vals[vals > 0], 1)
    xmax = np.percentile(vals, 99)

    palette = {target_tissue: '#E41A1C', 'other': '#999999'}
    labels  = {target_tissue: target_tissue, 'other': 'Other Tissues'}

    sns.kdeplot(data=plot_df, x='log2_rpkm', hue='group',
                palette=palette, fill=True, alpha=0.5, linewidth=2,
                ax=ax, common_norm=False, clip=(xmin, xmax))

    ax.set_title(f'log2(RPKM+1) Distribution: {target_tissue} vs Other Tissues',
                 fontsize=14)
    ax.set_xlabel('log2(RPKM+1)', fontsize=12)
    ax.set_ylabel('Density', fontsize=12)

    handles = [Line2D([0], [0], color=palette[k], lw=3, label=labels[k])
               for k in (target_tissue, 'other')]
    ax.legend(handles=handles, title='Tissue Group', frameon=True)

    # median / mean markers per group
    for grp in (target_tissue, 'other'):
        d = plot_df.loc[plot_df['group'] == grp, 'log2_rpkm']
        med, mean = d.median(), d.mean()
        ax.axvline(med, color=palette[grp], linestyle='--',
                   linewidth=1.5, alpha=0.8)
        ax.text(med, ax.get_ylim()[1] * 0.85,
                f'Median: {med:.2f}\nMean: {mean:.2f}',
                color=palette[grp], ha='center', va='center',
                bbox=dict(facecolor='white', alpha=0.7, edgecolor='none'))

    out = f"{output_prefix}_log2rpkm_distribution.pdf"
    plt.savefig(out, bbox_inches='tight')
    print(f"  saved: {out}")

    # summary stats
    tgt = plot_df.loc[plot_df['group'] == target_tissue, 'log2_rpkm']
    oth = plot_df.loc[plot_df['group'] == 'other', 'log2_rpkm']
    print(f"\n{target_tissue}: median={tgt.median():.4f} "
          f"mean={tgt.mean():.4f} sd={tgt.std():.4f}")
    print(f"other: median={oth.median():.4f} "
          f"mean={oth.mean():.4f} sd={oth.std():.4f}")

    fc = (2 ** tgt.median() - 1) / (2 ** oth.median() - 1 + 1e-10)
    print(f"fold change (median RPKM): {fc:.2f}x")


def main():
    p = argparse.ArgumentParser()
    p.add_argument('-b', '--bed',    required=True, help='BED file of selected sites')
    p.add_argument('-r', '--rpkm',   required=True, help='RPKM matrix')
    p.add_argument('-t', '--tissue', required=True, help='target tissue')
    p.add_argument('-o', '--output', required=True, help='output prefix')
    args = p.parse_args()

    plot_df = load_and_prepare_data(args.bed, args.rpkm, args.tissue)
    plot_rpkm_distribution(plot_df, args.tissue, args.output)


if __name__ == '__main__':
    main()