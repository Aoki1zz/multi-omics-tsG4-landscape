import os
import sys
import argparse
from collections import defaultdict
from multiprocessing import Pool, cpu_count
import functools
import pandas as pd


def load_bed(bedfile):
    """load a BED file into {chrom: [(start, end), ...]}"""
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


def process_site(site, tissue_data):
    site_id, chrom, s, e = site
    row = [site_id]
    for tname, datasets in tissue_data:
        cnt = 0
        for d in datasets:
            if is_overlap(chrom, s, e, d):
                cnt += 1
        row.append(cnt)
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

    # collect tissue dirs
    tissues = sorted([d for d in os.listdir(args.tissue_dir)
                      if os.path.isdir(os.path.join(args.tissue_dir, d))])
    print('tissues:', len(tissues))

    tissue_data = []
    for t in tissues:
        tdir = os.path.join(args.tissue_dir, t)
        files = [f for f in os.listdir(tdir) if f.endswith('.narrowPeak')]
        print('  %s: %d datasets' % (t, len(files)))
        datasets = [load_bed(os.path.join(tdir, f)) for f in files]
        tissue_data.append((t, datasets))

    # load non-redundant sites
    sites = []
    for line in open(args.non_redundant):
        if not line.strip():
            continue
        parts = line.strip().split('\t')
        if len(parts) < 3:
            continue
        sites.append(('\t'.join(parts[:3]), parts[0], int(parts[1]), int(parts[2])))
    print('sites:', len(sites))

    # count overlaps
    nproc = args.processes or cpu_count()
    print('using %d processes' % nproc)
    func = functools.partial(process_site, tissue_data=tissue_data)

    if nproc > 1:
        pool = Pool(nproc)
        matrix = pool.map(func, sites)
        pool.close()
        pool.join()
    else:
        matrix = [func(s) for s in sites]

    df = pd.DataFrame(matrix, columns=['site_id'] + tissues)
    df['total_occupancy'] = df[tissues].sum(axis=1)

    # write output
    df.to_csv(args.output + '_tissue_occupancy_matrix.tsv', sep='\t', index=False)
    df[['site_id', 'total_occupancy']].to_csv(
        args.output + '_total_occupancy.tsv', sep='\t', index=False)
    stats = pd.DataFrame([{'tissue': t, 'dataset_count': len(d)}
                          for t, d in tissue_data])
    stats.to_csv(args.output + '_tissue_stats.tsv', sep='\t', index=False)

    print('mean occupancy:', df['total_occupancy'].mean())
    print('occupied sites:', int((df['total_occupancy'] > 0).sum()))
    print('total sites:', len(df))


if __name__ == '__main__':
    main()