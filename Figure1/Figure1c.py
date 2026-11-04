#!/usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.interpolate import make_interp_spline

# ---------- read occupancy scores from bed ----------
bed_file = "/home/dingyw/G4P/tissue_peak/cell_line_new/occupancy_score_final_occupancy_scores_clean.bed"

scores = []
with open(bed_file, 'r') as f:
    for line in f:
        parts = line.strip().split()
        if len(parts) >= 5:
            scores.append(int(parts[4]))

print('total scores:', len(scores))

# ---------- histogram ----------
max_occ = max(scores)
bins = np.arange(1, max_occ + 2)
observed_counts, _ = np.histogram(scores, bins=bins)
x = bins[:-1]
Oi = observed_counts

# ---------- power law fit (skip the noisy tail, count > 2) ----------
def power_law(x, a, b):
    return a * np.power(x, -b)

fit_mask = Oi > 2
fit_x = x[fit_mask]
fit_y = Oi[fit_mask]

# weight each point by 1/sqrt(y) so low-count points don't dominate
weights = 1 / np.sqrt(fit_y)
popt, pcov = curve_fit(power_law, fit_x, fit_y,
                       sigma=weights, absolute_sigma=True,
                       maxfev=10000)
a_fit, b_fit = popt
print(f'fit params: a={a_fit:.2f}, b={b_fit:.3f}')

Ei = power_law(x, *popt)

# ---------- smooth curve over observed points ----------
plot_mask = Oi > 0
smooth_x = x[plot_mask]
smooth_y = Oi[plot_mask]

if len(smooth_x) > 3:
    spline = make_interp_spline(smooth_x, smooth_y, k=3)
    x_smooth = np.linspace(smooth_x.min(), smooth_x.max(), 500)
    y_smooth = spline(x_smooth)
else:
    x_smooth, y_smooth = smooth_x, smooth_y

# ---------- plotting ----------
plt.figure(figsize=(5, 5))

plt.plot(x_smooth, y_smooth, color='#1f77b4', linewidth=2,
         label='Observed (smoothed)', zorder=2)
plt.plot(x, Ei, color='#359273', linestyle='-', linewidth=2,
         label='Power-law fit: $y = %.1f \\cdot x^{-%.2f}$' % (a_fit, b_fit),
         zorder=3)

# reference lines -- low / high end of the "enriched" region
plt.axvline(70, color='red', linestyle='--', linewidth=1, alpha=0.7, zorder=1)
plt.axvline(190, color='red', linestyle='--', linewidth=1, alpha=0.7, zorder=1)

# shade where observed is above the fit
above = (x >= 70) & (x <= 200) & (Oi > Ei)
if sum(above) > 0:
    plt.fill_between(x[above], Oi[above], Ei[above],
                     color='gray', alpha=0.3, label='Observed > Expected')

plt.xlabel('Occupancy Score', fontsize=13)
plt.ylabel('Site Count (log scale)', fontsize=13)
plt.yscale('log')
plt.title('Occupancy Distribution with Power-law Fit', fontsize=14, pad=15)
plt.legend(fontsize=11, framealpha=0.8, loc='upper right')
plt.tight_layout()
plt.savefig('occupancy_distribution_with_fit.pdf', dpi=300)
plt.show()