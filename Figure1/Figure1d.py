import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.cm as cm

INPUT = ("/home/dingyw/G4P/tissue_peak/cell_line_new/tissue_occupancy/tissue_ver3/"
         "tissue_occupancy_allsamples_sample_peak_matrix_Clean.tsv")
ORGAN = "embryonic_stem_cells"
BINS = np.linspace(0, 1, 11)
OUT = ORGAN + "_occupancy_by_frequency_heatmap_logscale_with_0.pdf"

df = pd.read_csv(INPUT, sep="\t")

drop = ["chrom", "start", "end", "samples_with_peak", "peak_fraction"]
df_data = df.drop(columns=[c for c in drop if c in df.columns])

all_samples = df_data.columns.tolist()
target = [c for c in all_samples if c.startswith(ORGAN + "_")]
others = [c for c in all_samples if c not in target]

other_freq = (df_data[others] > 0).astype(int).sum(axis=1) / len(others)

bin_idx = np.digitize(other_freq, BINS, right=True) - 1
bin_idx = np.clip(bin_idx, 0, len(BINS) - 2)

max_target = len(target)
hm = np.zeros((max_target + 1, len(BINS) - 1), dtype=int)

for b in range(len(BINS) - 1):
    counts = (df_data[target][bin_idx == b] > 0).sum(axis=1)
    hm[:, b] = np.bincount(counts, minlength=max_target + 1)

sorted_matrix = np.flipud(hm)
log_matrix = np.log10(sorted_matrix + 1)
masked_matrix = np.ma.masked_where(sorted_matrix == 0, log_matrix)

y_pos = np.arange(0, max_target + 1, 5)
if max_target not in y_pos:
    y_pos = np.append(y_pos, max_target)
y_ticks = [max_target - y for y in y_pos]
y_labels = [str(y) for y in y_pos]

x_ticks = [0, 5, 10]
x_labels = ["0%", "50%", "100%"]

plt.figure(figsize=(6, 6))
cmap = cm.get_cmap("GnBu").copy()
cmap.set_bad(color="white")

ax = sns.heatmap(
    masked_matrix,
    xticklabels=False,
    yticklabels=False,
    cmap=cmap,
    norm=None,
    cbar_kws={"label": "Log10(Peak count + 1)", "shrink": 0.8, "aspect": 20},
    square=False,
)

ax.set_yticks(y_ticks)
ax.set_yticklabels(y_labels)
ax.set_xticks(x_ticks)
ax.set_xticklabels(x_labels, rotation=0, ha="center")

plt.xlabel("Occupancy frequency in other tissues", fontsize=12)
plt.ylabel("Number of target samples with peak", fontsize=12)
plt.title(ORGAN + " Occupancy by Frequency Heatmap", fontsize=12, loc="center")

cbar = ax.collections[0].colorbar
ticks = [0, 1, 3, 5]
cbar.set_ticks(ticks)
cbar.set_ticklabels(["0" if t == 0 else "$10^{%d}$" % t for t in ticks])
cbar.ax.set_ylabel("count", fontsize=10)

plt.tight_layout()
plt.savefig(OUT, bbox_inches="tight")
plt.show()