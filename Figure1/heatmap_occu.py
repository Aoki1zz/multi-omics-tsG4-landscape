import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.cm as cm

# ====== 参数设置 ======
input_file = "/home/dingyw/G4P/tissue_peak/cell_line_new/tissue_occupancy/tissue_ver3/" \
             "tissue_occupancy_allsamples_sample_peak_matrix_Clean.tsv"
target_organ = "embryonic_stem_cells"
freq_bins = np.linspace(0, 1, 11)  # 10个频率区间
output_file = f"{target_organ}_occupancy_by_frequency_heatmap_logscale_with_0.pdf"

# ====== 读入数据 ======
df = pd.read_csv(input_file, sep="\t")

# 去掉非样本列
drop_cols = ["chrom", "start", "end", "samples_with_peak", "peak_fraction"]
df_data = df.drop(columns=[col for col in drop_cols if col in df.columns])

# ====== 样本分类 ======
all_samples = df_data.columns.tolist()
target_samples = [col for col in all_samples if col.startswith(f"{target_organ}_")]
other_samples = [col for col in all_samples if col not in target_samples]

# ====== 计算其他组织频率 ======
binary_other = (df_data[other_samples] > 0).astype(int)
other_freq = binary_other.sum(axis=1) / len(other_samples)

# ====== 分配频率 bin ======
freq_bin_idx = np.digitize(other_freq, freq_bins, right=True) - 1
freq_bin_idx = np.clip(freq_bin_idx, 0, len(freq_bins) - 2)

# ====== 构建 count 矩阵 ======
max_target = len(target_samples)
heatmap_matrix = np.zeros((max_target + 1, len(freq_bins) - 1), dtype=int)

for b in range(len(freq_bins) - 1):
    bin_mask = (freq_bin_idx == b)
    bin_data = df_data[target_samples][bin_mask]
    target_counts = (bin_data > 0).sum(axis=1)
    
    for count in range(max_target + 1):
        heatmap_matrix[count, b] = (target_counts == count).sum()

# ====== 反转 y 轴（0 在底部）=====
sorted_matrix = np.flipud(heatmap_matrix)

# ====== 对计数取对数 ======
log_matrix = np.log10(sorted_matrix + 1)

# ====== 设置 count=0 为 NaN，使其颜色为白色 ======
masked_matrix = np.ma.masked_where(sorted_matrix == 0, log_matrix)

# ====== 设置 y 轴标签 ======
y_tick_positions = np.arange(0,max_target+1,5)
if max_target not in y_tick_positions:
    y_tick_positions = np.append(y_tick_positions, max_target)
y_ticks = [max_target - y for y in y_tick_positions]
yticklabels = [str(y) for y in y_tick_positions]

# ====== x 轴标签：仅 0%、50%、100% ======
xtick_positions = [0, 5, 10]
xticklabels = ["0%", "50%", "100%"]

# ====== 绘图 ======
plt.figure(figsize=(6, 6))

cmap = cm.get_cmap("GnBu").copy()
cmap.set_bad(color='white')  # count=0 显示为白色

ax = sns.heatmap(
    masked_matrix,
    xticklabels=False,  # 先关闭，稍后自己设定
    yticklabels=False,
    cmap=cmap,
    norm=None,  # 数据已log转换，不用LogNorm
    cbar_kws={
        "label": "Log10(Peak count + 1)",
        "shrink": 0.8,
        "aspect": 20
    },
    square=False
)

# 设置 y 轴
ax.set_yticks(y_ticks)
ax.set_yticklabels(yticklabels)

# 设置 x 轴
ax.set_xticks(xtick_positions)
ax.set_xticklabels(xticklabels, rotation=0, ha='center')

# 设置 label 和 title
plt.xlabel("Occupancy frequency in other tissues", fontsize=12)
plt.ylabel("Number of target samples with peak", fontsize=12)
plt.title(f"{target_organ} Occupancy by Frequency Heatmap", fontsize=12,loc='center')

# ====== 自定义 colorbar 刻度 ======
cbar = ax.collections[0].colorbar
tick_positions = [0, 1, 3, 5]
cbar.set_ticks(tick_positions)

tick_labels = []
for t in tick_positions:
    if t == 0:
        tick_labels.append("0")
    else:
        tick_labels.append(f"$10^{{{t}}}$")

cbar.set_ticklabels(tick_labels)
cbar.ax.set_ylabel("count", fontsize=10)

plt.tight_layout()
plt.savefig(output_file,bbox_inches='tight')
plt.show()
