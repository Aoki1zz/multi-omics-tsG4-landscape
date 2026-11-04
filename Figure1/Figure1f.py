#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE

plt.rcParams['pdf.fonttype'] = 42

# ---------- 1. Load occupancy score matrix ----------
occ_file = ("/home/dingyw/G4P/tissue_peak/cell_line_new/tissue_occupancy/"
            "tissue_occupancy_score_tissue_occupancy_matrix_clean.tsv")
occ_df = pd.read_csv(occ_file, sep="\t")
occ_df = occ_df[occ_df["chrom"] != "chrM"].copy()

tissues = [c for c in occ_df.columns
           if c not in ("chrom", "start", "end", "total_occupancy")]

# ---------- 2. Select G4 sites with occupancy > 50% per tissue ----------
sample_counts = {
    "blood": 41, "bone": 22, "breast": 42, "cervical": 10, "colon": 2,
    "embryonic_stem_cells": 9, "immortalized_keratinocytes": 6,
    "kidney": 32, "liposarcoma": 7, "liver": 12, "lung": 11,
    "nervous": 17, "ovarian": 6, "prostate": 3,
}

selected_sites = set()
for tissue in tissues:
    total = sample_counts.get(tissue, 0)
    if total == 0:
        continue
    thr = max(1, total * 0.5)
    tmp = occ_df.loc[occ_df[tissue] > thr, ["chrom", "start", "end"]]
    for chrom, start, end in tmp.itertuples(index=False):
        selected_sites.add(f"{chrom}_{start}_{end}")

print("Selected G4 sites:", len(selected_sites))

# ---------- 3. Load RPKM matrix ----------
rpkm_file = ("/home/dingyw/G4P/tissue_peak/cell_line_new/tissue_occupancy/"
             "tissue_ver3/tissue_RPKM_allsamples_sample_rpkm_matrix_clean.tsv")
rpkm_df = pd.read_csv(rpkm_file, sep="\t")
rpkm_df = rpkm_df[rpkm_df.chrom != "chrM"].copy()
rpkm_df["site_id"] = (rpkm_df["chrom"].astype(str) + "_"
                      + rpkm_df["start"].astype(str) + "_"
                      + rpkm_df["end"].astype(str))

filtered_rpkm = rpkm_df[rpkm_df.site_id.isin(selected_sites)].copy()
print("Matched RPKM sites:", len(filtered_rpkm))

# ---------- 4. Build sample x G4 matrix ----------
sample_data  = filtered_rpkm.iloc[:, 3:-1]
sample_names = sample_data.columns

data_log = np.log2(sample_data + 1)

# rows = samples, columns = G4 sites
data_z = pd.DataFrame(
    StandardScaler().fit_transform(data_log.T),
    index=sample_names,
    columns=data_log.index,
)
print("Matrix:", data_z.shape)

# ---------- 5. PCA ----------
print("Running PCA...")
n_pcs = min(10, data_z.shape[0] - 1)
pca = PCA(n_components=n_pcs, svd_solver="randomized", random_state=123)
pca_emb = pca.fit_transform(data_z)
print("PCA embedding:", pca_emb.shape)
print("Explained variance:", round(np.sum(pca.explained_variance_ratio_), 3))

# ---------- 6. Tissue annotation ----------
sample_groups = sample_names.str.extract(r"^([a-zA-Z]+(?:_[a-zA-Z]+)*)")[0]
unique_groups = sorted(sample_groups.unique())
cmap = plt.get_cmap("tab20")
group_colors = {g: cmap(i % 20) for i, g in enumerate(unique_groups)}

# ---------- 7. PCA scatter plot ----------
fig, ax = plt.subplots(figsize=(8, 6))
for g in unique_groups:
    idx = sample_groups == g
    ax.scatter(pca_emb[idx, 0], pca_emb[idx, 1],
               label=g, c=[group_colors[g]], s=60)
ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)")
ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)")
ax.set_title("PCA of Tissue-specific G4 occupancy")
ax.legend(bbox_to_anchor=(1.05, 1), fontsize=10)
fig.tight_layout()
fig.savefig("PCA_G4_landscape.pdf", dpi=300, bbox_inches="tight")
plt.show()

# ---------- 8. PCA -> t-SNE ----------
print("Running t-SNE...")
tsne = TSNE(n_components=2, perplexity=min(30, len(sample_names) - 1),
            init="pca", random_state=42)
tsne_emb = tsne.fit_transform(pca_emb)

# ---------- 9. t-SNE scatter plot ----------
fig, ax = plt.subplots(figsize=(8, 6))
for g in unique_groups:
    idx = sample_groups == g
    ax.scatter(tsne_emb[idx, 0], tsne_emb[idx, 1],
               label=g, c=[group_colors[g]], s=60)
ax.set_xlabel("t-SNE1")
ax.set_ylabel("t-SNE2")
ax.set_title("PCA(10 PCs)-tSNE of G4 occupancy")
ax.legend(bbox_to_anchor=(1.05, 1), fontsize=10)
fig.tight_layout()
fig.savefig("tSNE_PCA10_G4_landscape.pdf", dpi=300, bbox_inches="tight")
plt.show()

# ---------- 10. Save PCA / t-SNE coordinates ----------
pd.DataFrame(pca_emb[:, :10], index=sample_names,
             columns=[f"PC{i+1}" for i in range(10)]).to_csv(
    "G4_PCA_coordinates.tsv", sep="\t")

tsne_out = pd.DataFrame(tsne_emb, index=sample_names, columns=["tSNE1", "tSNE2"])
tsne_out["tissue"] = sample_groups
tsne_out.to_csv("G4_tSNE_coordinates.tsv", sep="\t")

# ---------- 11. Export final G4 site list ----------
filtered_rpkm[["chrom", "start", "end", "site_id"]] \
    .drop_duplicates() \
    .to_csv("PCA_selected_G4_sites.tsv", sep="\t", index=False)