#!/usr/bin/env python3
import sys
import argparse
import pandas as pd

KEY_COLS = ['chrom', 'start', 'end']


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-m', '--occupancy_matrix', required=True)
    parser.add_argument('-t', '--tissue', required=True)
    parser.add_argument('--max_occupancy', type=int, default=2)
    parser.add_argument('--min_other', type=int, default=2)
    parser.add_argument('-o', '--output')
    args = parser.parse_args()

    try:
        df = pd.read_csv(args.occupancy_matrix, sep='\t')
    except Exception as e:
        sys.exit('cannot read matrix: %s' % e)
    print('sites:', len(df))

    if 'total_occupancy' in df.columns:
        df = df.drop(columns=['total_occupancy'])

    if args.tissue not in df.columns:
        avail = [c for c in df.columns if c not in KEY_COLS]
        sys.exit("column '%s' not found; available: %s"
                 % (args.tissue, ', '.join(avail)))

    others = [c for c in df.columns if c not in KEY_COLS + [args.tissue]]
    print('other tissues:', len(others))

    present = (df[others] > 0).sum(axis=1)
    mask = (df[args.tissue] <= args.max_occupancy) & (present >= args.min_other)
    res = df[mask].copy()

    if len(res) == 0:
        print('no hit')
        return

    res['present_in'] = present[res.index]
    res['present_ratio'] = res['present_in'] / len(others)
    res['max_other_occupancy'] = res[others].max(axis=1)
    res['median_other_occupancy'] = res[others].median(axis=1)
    res['target_occupancy'] = res[args.tissue]

    res = res.sort_values([args.tissue, 'present_ratio'], ascending=[True, False])
    print('hits:', len(res))

    cols = ['chrom', 'start', 'end', args.tissue,
            'present_in', 'present_ratio',
            'max_other_occupancy', 'median_other_occupancy']
    print(res[cols].head(10).to_string(index=False, float_format='%.2f'))

    if args.output:
        save_cols = (['chrom', 'start', 'end', args.tissue] + others +
                     ['present_in', 'present_ratio',
                      'max_other_occupancy', 'median_other_occupancy'])
        save_cols = [c for c in save_cols if c in res.columns]
        res[save_cols].to_csv(args.output, sep='\t', index=False,
                              float_format='%.4f')
        print('wrote:', args.output)


if __name__ == '__main__':
    main()