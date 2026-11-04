import os
import sys
import argparse
import numpy as np
import pyBigWig
import pandas as pd
from multiprocessing import Pool, cpu_count
from functools import partial


def load_bed(bedfile):
    """load BED into [(site_id, chrom, start, end), ...]"""
    sites = []
    for line in open(bedfile):
        if not line.strip():
            continue
        parts = line.strip().split('\t')
        if len(parts) < 3:
            continue
        chrom, s, e = parts[:3]
        sites.append(('%s:%s-%s' % (chrom, s, e), chrom, int(s), int(e)))
    return sites


def calc_site(site, bw_files):
    site_id, chrom, s, e = site
    vals = []
    for bw_file in bw_files:
        try:
            with pyBigWig.open(bw_file) as bw:
                v = bw.stats(chrom, s, e, type='mean')[0]
            vals.append(float(v) if v is not None else np.nan)
        except Exception:
            vals.append(np.nan)
    return vals


def process_tissue(tdir, sites):
    tname = os.path.basename(tdir.rstrip('/'))
    bws = sorted([os.path.join(tdir, f) for f in os.listdir(tdir)
                  if f.endswith('.50.bw')])
    if not bws:
        print('  %s: no bigwig, skip' % tname)
        return tname, None, 0
    print('  %s: %d samples' % (tname, len(bws)))

    pool = Pool(cpu_count())
    vals = pool.map(partial(calc_site, bw_files=bws), sites)
    pool.close()
    pool.join()

    return tname, list(zip(*vals)), len(bws)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-n', '--non_redundant', required=True)
    parser.add_argument('-d', '--tissue_dir', required=True)
    parser.add_argument('-o', '--output', required=True)
    args = parser.parse_args()

    if not os.path.isdir(args.tissue_dir):
        sys.exit('dir not found: ' + args.tissue_dir)
    if not os.path.isfile(args.non_redundant):
        sys.exit('file not found: ' + args.non_redundant)

    sites = load_bed(args.non_redundant)
    print('sites:', len(sites))

    tissues = sorted([d for d in os.listdir(args.tissue_dir)
                      if os.path.isdir(os.path.join(args.tissue_dir, d))])
    print('tissues:', len(tissues))

    counts = {}
    cols = {}
    for t in tissues:
        tname, vals, n = process_tissue(os.path.join(args.tissue_dir, t), sites)
        if n == 0:
            continue
        counts[tname] = n
        for i in range(n):
            cols['%s_%d' % (tname, i + 1)] = vals[i]

    df = pd.DataFrame({
        'site_id': [x[0] for x in sites],
        'chrom': [x[1] for x in sites],
        'start': [x[2] for x in sites],
        'end': [x[3] for x in sites],
    })
    for c, v in cols.items():
        df[c] = v

    mat_file = args.output + '_sample_rpkm_matrix.tsv'
    df.to_csv(mat_file, sep='\t', index=False)

    stats_file = args.output + '_tissue_stats.tsv'
    pd.DataFrame({'tissue': list(counts.keys()),
                  'sample_count': list(counts.values())}
                 ).to_csv(stats_file, sep='\t', index=False)

    print('total samples:', sum(counts.values()))
    print('wrote:', mat_file)
    print('wrote:', stats_file)


if __name__ == '__main__':
    main()