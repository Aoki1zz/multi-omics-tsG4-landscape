#!/usr/bin/env python3
import os
import sys
import pandas as pd
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
CHROMHMM_DIR = os.path.join(HERE, "ChromHMM_bed")

SITES = ("/home/dingyw/G4P/tissue_peak/cell_line_new/tissue_occupancy/"
         "tissue_ver3/cervical_specificG4_log2fc1_max1_final_clean.bed")  # G4 sites
FILES = {
    "K562":    "ENCFF963KIA_K562_ChromHMM.bed",
    "HepG2":   "ENCFF808IZE_HepG2_ChromHMM.bed",
    "A549":    "ENCFF418WHV_A549_ChromHMM.bed",
    "MCF7":    "ENCFF506GEX_MCF7_chromHMM.bed",
    "HeLaS3":  "ENCFF863UQD_HeLaS3_ChromHMM.bed",
    "HCT116":  "ENCFF513PJK_HCT116_ChromHMM.bed",
    "LnCAP":   "ENCFF851KZD_LNCAP_ChromHMM.bed",
    "H9":      "ENCFF690JCO_H9_ChromHMM.bed",
    "HEK293T": "ENCFF071AXS_293T_ChromHMM.bed",
}

OUT = ("/home/dingyw/G4P/tissue_peak/cell_line_new/tissue_occupancy/"
       "tissue_ver3/chromHMM/AllG4_HighIdentify_chromHMM_matrix.bed") #output dir


def load_states(bedfile):
    chrom_regions = defaultdict(list)
    for line in open(bedfile):
        parts = line.strip().split('\t')
        if len(parts) < 4:
            continue
        chrom_regions[parts[0]].append((int(parts[1]), int(parts[2]), parts[3]))
    return chrom_regions


def pick_state(chrom, s, e, regions):
    hits = []
    for rs, re_, st in regions.get(chrom, []):
        if rs < e and re_ > s:
            hits.append((st, min(e, re_) - max(s, rs)))
    if not hits:
        return "No_overlap"
    hits.sort(key=lambda x: x[1], reverse=True)
    return hits[0][0]


def main():
    bed_paths = [os.path.join(CHROMHMM_DIR, fn) for fn in FILES.values()]
    missing = [f for f in [SITES] + bed_paths if not os.path.exists(f)]
    if missing:
        sys.exit("missing files:\n" + "\n".join(missing))

    data = {}
    for cell, fn in FILES.items():
        data[cell] = load_states(os.path.join(CHROMHMM_DIR, fn))
        print(cell, 'chroms:', len(data[cell]))

    res = defaultdict(dict)
    for n, line in enumerate(open(SITES), 1):
        parts = line.strip().split('\t')
        if len(parts) < 3:
            continue
        chrom, s, e = parts[0], int(parts[1]), int(parts[2])
        sid = '%s:%s-%s' % (chrom, s, e)
        for cell, regions in data.items():
            res[sid][cell] = pick_state(chrom, s, e, regions)
        if n % 100 == 0:
            print('processed', n)

    df = pd.DataFrame.from_dict(res, orient='index')
    df = df[sorted(df.columns)]
    df.to_csv(OUT, sep='\t')
    print('wrote:', OUT, 'shape:', df.shape)


if __name__ == '__main__':
    main()