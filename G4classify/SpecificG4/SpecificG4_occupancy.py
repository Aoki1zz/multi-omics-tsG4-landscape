#!/usr/bin/env python3
import sys
import argparse
import pandas as pd

TISSUES = ["blood", "bone", "breast", "cervical", "colon",
           "embryonic_stem_cells", "immortalized_keratinocytes",
           "kidney", "liposarcoma", "liver", "lung", "nervous",
           "ovarian", "prostate"]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-m", required=True)
    parser.add_argument("-r", required=True)
    parser.add_argument("-t", required=True)
    parser.add_argument("--min_samples", type=int)
    parser.add_argument("--min_datasets", type=float)
    parser.add_argument("--rpkm_min", type=float, default=1.0)
    parser.add_argument("-o")
    args = parser.parse_args()

    if args.t not in TISSUES:
        sys.exit("unknown tissue: %s (supported: %s)"
                 % (args.t, ", ".join(TISSUES)))
    if args.min_samples is None and args.min_datasets is None:
        sys.exit("need --min_samples or --min_datasets")

    print("reading", args.m)
    occ = pd.read_csv(args.m, sep='\t')
    print("reading", args.r)
    rpkm = pd.read_csv(args.r, sep='\t')

    occ = occ.drop(columns=['total_occupancy'], errors='ignore')
    rpkm = rpkm.drop(columns=['median_across_tissues'], errors='ignore')

    occ = occ.rename(columns={c: c + '_occupancy' for c in occ.columns
                              if c not in ('chrom', 'start', 'end')})
    rpkm = rpkm.rename(columns={c: c + '_rpkm' for c in rpkm.columns
                                if c not in ('chrom', 'start', 'end')})

    df = pd.merge(occ, rpkm, on=['chrom', 'start', 'end'])

    occ_col = args.t + '_occupancy'
    rpkm_col = args.t + '_rpkm'
    if occ_col not in df.columns or rpkm_col not in df.columns:
        sys.exit("missing columns: %s / %s" % (occ_col, rpkm_col))

    others = [t for t in TISSUES if t != args.t]
    thresh = args.min_samples if args.min_samples is not None else args.min_datasets
    other_cols = [t + '_occupancy' for t in others]

    mask = (
        (df[occ_col] >= thresh) &
        (df[other_cols].sum(axis=1) == 0) &
        (df[rpkm_col] >= args.rpkm_min)
    )
    hit = df[mask].copy()
    hit['specificity_score'] = hit[rpkm_col]
    hit = hit.sort_values('specificity_score', ascending=False)

    print("hits:", len(hit))
    if args.o:
        hit.to_csv(args.o, sep='\t', index=False)
        print("wrote:", args.o)
    else:
        print("no -o given, skip writing")


if __name__ == '__main__':
    main()