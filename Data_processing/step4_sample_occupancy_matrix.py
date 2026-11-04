import os
import sys
import argparse
from collections import defaultdict
from multiprocessing import Pool, cpu_count
import functools
import pandas as pd


def load_bed(bedfile):
    """load BED into {chrom: [(s, e), ...]}"""
    regions = defaultdict(list)
    for line in open(bedfile):
        if not line.strip():
            continue
        parts = line.strip().split('\t')
        if len(parts) < 3:
            continue
        try:
            regions[parts[0]].append((int(parts[1]), int(parts[2])))
        except ValueError:
            continue
    return regions


def is_overlap(chrom, s, e, regions):
    if chrom not in regions:
        return 0
    for rs, re_ in regions[chrom]:
        if not (e <= rs or s >= re_):
            return 1
    return 0


def process_site(site, sample_data):
    site_id, chrom, s, e = site
    row = [site_id, chrom, s, e]
    for name, regions in sample_data:
        row.append(is_overlap(chrom, s, e, regions))
    return row


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-n', '--non_redundant', required=True)
    parser.add_argument('-d', '--tissue_dir', required=True)
    parser.add_argument('-o', '--output', required=True)
    parser.add_argument('-p', '--processes', type=int, default=None)
    args = parser.parse_args()

    if not os.path.isdir(args.tissue_dir):
        sys.exit('dir not found: ' + args.tissue_dir)
    if not os.path.isfile(args.non_redundant):
        sys.exit('file not found: ' + args.non_redundant)

    # walk tissue dirs, collect samples
    tissues = sorted([d for d in os.listdir(args.tissue_dir)
                      if os.path.isdir(os.path.join(args.tissue_dir, d))])
    print('tissues:', len(tissues))

    sample_data = []
    sample_counts = {}
    for t in tissues:
        tdir = os.path.join(args.tissue_dir, t)
        files = sorted([f for f in os.listdir(tdir) if f.endswith('.narrowPeak')])
        tname = os.path.basename(tdir.rstrip('/'))
        for i, f in enumerate(files):
            sname = '%s_%d' % (tname, i + 1)
            sample_data.append((sname, load_bed(os.path.join(tdir, f))))
        sample_counts[t] = len(files)
        print('  %s: %d samples' % (t, len(files)))

    # load sites
    sites = []
    for line in open(args.non_redundant):
        if not line.strip():
            continue
        parts = line.strip().split('\t')
        if len(parts) < 3:
            continue
        chrom, s, e = parts[:3]
        sites.append(('%s:%s-%s' % (chrom, s, e), chrom, int(s), int(e)))
    print('sites:', len(sites))

    # build matrix
    nproc = args.processes or cpu_count()
    print('using %d processes' % nproc)
    func = functools.partial(process_site, sample_data=sample_data)
    pool = Pool(nproc)
    matrix = pool.map(func, sites)
    pool.close()
    pool.join()

    samples = [s[0] for s in sample_data]
    df = pd.DataFrame(matrix, columns=['site_id', 'chrom', 'start', 'end'] + samples)
    df['samples_with_peak'] = df[samples].sum(axis=1)
    df['peak_fraction'] = df['samples_with_peak'] / len(samples)

    # write output
    mat_file = args.output + '_sample_peak_matrix.tsv'
    df.to_csv(mat_file, sep='\t', index=False)

    stats_file = args.output + '_tissue_stats.tsv'
    pd.DataFrame({'tissue': list(sample_counts.keys()),
                  'sample_count': list(sample_counts.values())}
                 ).to_csv(stats_file, sep='\t', index=False)

    print('mean samples with peak:', round(df['samples_with_peak'].mean(), 2))
    print('max samples with peak:', int(df['samples_with_peak'].max()))
    print('sites with >=1 peak:', int((df['samples_with_peak'] > 0).sum()))
    print('wrote:', mat_file)
    print('wrote:', stats_file)


if __name__ == '__main__':
    main()