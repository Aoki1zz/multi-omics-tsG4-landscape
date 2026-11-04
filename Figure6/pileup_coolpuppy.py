#!/usr/bin/env python3
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import warnings
warnings.simplefilter(action='ignore', category=FutureWarning)

import cooler
import bioframe
from coolpuppy import coolpup
from coolpuppy.lib.puputils import get_score

COOL_FILE = "/home/dingyw/G4P/fastq/K562/HiC_new/ENCFF621AIY.5000_hictk.cool"
PEAK_DIR = "/home/dingyw/Wahid_benchmark/G4_test/5group_G4/"
OUT_DIR = os.path.join(PEAK_DIR, "pileup_matrix_result_test")
EXPECTED_FILE = "/home/dingyw/Wahid_benchmark/expected_cis.tsv"
FLANK = 200_000
NPROC = 32

os.makedirs(OUT_DIR, exist_ok=True)

# cooler + arms
clr = cooler.Cooler(COOL_FILE)
chromsizes = bioframe.fetch_chromsizes('hg38')
cens = bioframe.fetch_centromeres('hg38')
arms = bioframe.make_chromarms(chromsizes, cens)
arms = arms.set_index("chrom").loc[clr.chromnames].reset_index()
view_df = bioframe.make_viewframe(arms)

# expected cis
if not os.path.exists(EXPECTED_FILE):
    from cooltools import expected_cis
    print("calculating expected...")
    expected = expected_cis(clr, ignore_diags=0, view_df=view_df,
                            chunksize=2000000, nproc=NPROC)
    expected.to_csv(EXPECTED_FILE, sep='\t', index=False)
else:
    expected = pd.read_csv(EXPECTED_FILE, sep='\t')
    print("loaded expected")

# peak files
file_map = {
    "specificG4": os.path.join(PEAK_DIR, "blood_specific_G4.bed"),
    "absentG4": os.path.join(PEAK_DIR, "blood_absent_G4.bed"),
    "conservedG4": os.path.join(PEAK_DIR, "conservedG4_0.7_clean.bed"),
    "AllG4": os.path.join(PEAK_DIR, "occupancy_score_final_OC2_clean.bed"),
}
conditions = ["specificG4", "absentG4", "conservedG4", "AllG4"]

# pileup per condition
pup_res = {}
scores = {}
for cond in conditions:
    bed_path = file_map[cond]
    prefix = "blood_" + cond
    print("pileup:", prefix)

    feats = pd.read_csv(
        bed_path, sep=r"\s+", comment="#", header=None,
        usecols=[0, 1, 2], names=["chrom", "start", "end"],
        dtype={"chrom": str, "start": int, "end": int}
    ).dropna()
    if feats.empty:
        print("  empty:", bed_path)
        continue

    pup_df = coolpup.pileup(
        clr=clr, features=feats,
        features_format='bed', view_df=view_df,
        local=True, expected_df=expected,
        flank=FLANK, min_diag=2, nproc=NPROC,
        clr_weight_name='weight'
    )
    pup_res[prefix] = pup_df

    if len(pup_df) > 0 and 'data' in pup_df.columns:
        s = pup_df.iloc[0]
        s['local'] = True
        s['rescale'] = False
        scores[prefix] = get_score(s, center=1, ignore_central=1)
        print("  score: %.3f" % scores[prefix])
    else:
        scores[prefix] = np.nan

# plot
if not pup_res:
    raise SystemExit("no pileup results")

fig, axes = plt.subplots(1, len(conditions),
                         figsize=(len(conditions) * 3, 3),
                         squeeze=False)
VMIN, VMAX = -0.5, 0.5
res = clr.binsize
CMAP = 'coolwarm'

for j, cond in enumerate(conditions):
    ax = axes[0, j]
    prefix = "blood_" + cond
    pup_df = pup_res.get(prefix)
    if pup_df is None or len(pup_df) == 0 or 'data' not in pup_df.columns:
        ax.axis('off')
        continue

    data = pup_df.iloc[0]['data']
    log_data = np.log2(np.maximum(data, 1e-10))
    im = ax.imshow(np.flipud(log_data), cmap=CMAP, vmin=VMIN, vmax=VMAX,
                   interpolation='nearest', origin='lower')

    t = np.linspace(0, data.shape[0] - 1, 5)
    kb = ((t - t[-1] / 2) * res / 1000).astype(int)
    ax.set_xticks(t); ax.set_xticklabels(kb)
    ax.set_yticks(t); ax.set_yticklabels(kb)

    if j == 0:
        ax.set_ylabel("distance (kb)", fontsize=10)
    if j == len(conditions) - 1:
        cax = fig.add_axes([0.92, 0.3, 0.02, 0.4])
        cb = fig.colorbar(im, cax=cax)
        cb.set_label('log2(obs/exp)', rotation=270, labelpad=12, fontsize=10)

    sc = scores.get(prefix, np.nan)
    if not np.isnan(sc):
        ax.text(0.03, 0.95, "%.3f" % sc, transform=ax.transAxes,
                fontsize=9, fontweight='bold', color='black',
                va='top', ha='left')

    ax.set_title(cond.capitalize(), fontsize=12)
    ax.tick_params(axis='x', rotation=45, labelsize=8)
    ax.tick_params(axis='y', labelsize=8)

plt.suptitle("Blood G4 Pileup Matrix", fontsize=14, y=0.98)
plt.tight_layout(rect=[0, 0, 0.9, 0.95])

out_pdf = os.path.join(OUT_DIR, "G4_pileup_matrix_blood.pdf")
fig.savefig(out_pdf, dpi=300, bbox_inches='tight')
plt.show()
plt.close(fig)
print("wrote:", out_pdf)