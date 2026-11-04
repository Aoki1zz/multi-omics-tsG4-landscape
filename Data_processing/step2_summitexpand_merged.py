import sys
import re
from GenomeData import species_chroms
from operator import itemgetter
import association_with_regions


def read_summits_from_narrowpeak_bed(infile, species, expand, write_out=None, region_sorted=True):
    if species in species_chroms.keys():
        chroms = species_chroms[species]
    else:
        print('Species not recognized!')
        exit(1)
    regions = {}
    with open(infile, 'r') as inf:
        for line in inf:
            if not re.match("#", line):
                sline = line.strip().split()
                chrom = sline[0]
                start = int(sline[1]) + int(sline[-1])
                end = start
                fold_enrichment = float(sline[6])
                if chrom in chroms and fold_enrichment >= 4:
                    if chrom not in regions:
                        regions[chrom] = []
                    regions[chrom].append([max(0, start - expand), end + expand])
    if region_sorted:
        for chrom in regions:
            regions[chrom] = sorted(regions[chrom], key=itemgetter(0), reverse=False)
    if write_out:
        with open(write_out, 'w') as outf:
            for chrom in regions:
                for region in regions[chrom]:
                    outf.write('{}\t{}\t{}\n'.format(chrom, region[0], region[1]))
    return regions


def write_regions_bed3(regions, outfile):
    with open(outfile, 'w') as outf:
        i = 0
        for chrom in regions:
            for region in regions[chrom]:
                outf.write('{}\t{}\t{}\t{}\t{}\t{}\n'.format(chrom, region[0], region[1], i, 0, '+'))
                i = i + 1


def main():
    peak_file = '/home/dingyw/G4P/tissue_peak/filtered_fc4_narrowPeak/all_gquadruplex_noblacklist_fe4_new.bed'
    species = 'hg38'
    for width in [400]:
        regions = read_summits_from_narrowpeak_bed(peak_file, species, expand=int(width / 2), region_sorted=True)
        for ele in regions:
            regions[ele] = association_with_regions.union_islands(regions[ele])
        write_regions_bed3(regions, '/home/dingyw/G4P/tissue_peak/all_quadruplex_peak_noblacklist_summits_width_{}_new.bed'.format(width))


if __name__ == '__main__':
    main()