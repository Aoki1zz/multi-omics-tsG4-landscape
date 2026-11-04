#!/usr/bin/env python3
import sys
import argparse
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

KEYWORDS = [
    '93T449', 'CNCC', 'ESC', 'HaCAT', 'HCT116', 'HEK293T', 'HeLa-S3',
    'K562', 'MCF7', 'NSC', 'SW1271', 'A549', 'DDLPS', 'H1975', 'HCCLM3',
    'HEK293', 'HeLa', 'HepG2', 'LnCAP', 'MD231', 'Raji', 'U2OS'
]
KEY_COLS = ['chrom', 'start', 'end']


def classify(cols, kws):
    out = {}
    for col in cols:
        for kw in kws:
            if kw.lower() in col.lower():
                out.setdefault(kw, []).append(col)
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-m", "--occupancy", required=True)
    parser.add_argument("-r", "--rpkm", required=True)
    parser.add_argument("-t", "--target", required=True)
    parser.add_argument("--min_samples", type=int, default=2)
    parser.add_argument("--q_cutoff", type=float, default=0.05)
    parser.add_argument("-o", "--output")
    args = parser.parse_args()

    print("reading matrices...")
    occ = pd.read_csv(args.occupancy, sep='\t')
    rpkm = pd.read_csv(args.rpkm, sep='\t')

    occ_cls = classify([c for c in occ.columns if c not in KEY_COLS], KEYWORDS)
    rpkm_cls = classify([c for c in rpkm.columns if c not in KEY_COLS], KEYWORDS)

    tissues = set(occ_cls) & set(rpkm_cls)
    print("matched:", sorted(tissues))
    if args.target not in tissues:
        sys.exit("target '%s' not found in matrices" % args.target)

    target = list(set(occ_cls[args.target]) & set(rpkm_cls[args.target]))
    if len(target) < args.min_samples:
        sys.exit("target only has %d samples, need >= %d"
                 % (len(target), args.min_samples))
    print("target samples:", len(target))

    others = []
    for t in tissues - {args.target}:
        others.extend(set(occ_cls[t]) & set(rpkm_cls[t]))
    print("other samples:", len(others))
    if not others:
        print("no other samples, empty result")
        empty = pd.DataFrame(columns=[
            'chrom', 'start', 'end', 'pval', 'qval',
            'occupancy_count_in_target', 'mean_rpkm_target', 'mean_rpkm_other'])
        if args.output:
            empty.to_csv(args.output, sep='\t', index=False)
        return

    occ_sub = occ[KEY_COLS + target + others]
    rpkm_sub = rpkm[KEY_COLS + target + others]

    # step 1: target detects >= min_samples
    keep = occ_sub[target].gt(0).sum(axis=1) >= args.min_samples
    f1 = occ_sub[keep]
    print("after step1:", len(f1))

    # step 2: other samples all zero
    keep = (f1[others] == 0).all(axis=1)
    f2 = f1[keep]
    print("after step2:", len(f2))

    fr = rpkm_sub.loc[f2.index]

    # step 3: one-sided MWU, target > other
    pvals = []
    for _, row in fr.iterrows():
        a = row[target].dropna().values
        b = row[others].dropna().values
        if len(a) >= args.min_samples and len(b) >= args.min_samples:
            try:
                p = mannwhitneyu(a, b, alternative='greater')[1]
            except Exception:
                p = 1.0
        else:
            p = 1.0
        pvals.append(p)

    qvals = multipletests(pvals, method='fdr_bh')[1]

    res = pd.DataFrame({
        'chrom': fr['chrom'],
        'start': fr['start'],
        'end': fr['end'],
        'pval': pvals,
        'qval': qvals,
        'occupancy_count_in_target': f2[target].gt(0).sum(axis=1),
        'mean_rpkm_target': fr[target].mean(axis=1),
        'mean_rpkm_other': fr[others].mean(axis=1),
    })

    hit = res[res['qval'] < args.q_cutoff].sort_values('qval')
    print("hits:", len(hit))
    if args.output:
        hit.to_csv(args.output, sep='\t', index=False)
        print("wrote:", args.output)


if __name__ == '__main__':
    main()