# assumes conda activate shape
# srun --pty -t 02:00:00 -c 4 --mem=16G --chdir=/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE /bin/bash -l

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.colors import LinearSegmentedColormap

### Base directory
base = "/groups/as6282_gp/scratch_bkup/jgg2144/xrRNASHAPE/work/05_sm/250608_all"

### Mg concentration mapping
mg_map = {
    "A": 5.0,
    "B": 2.0,
    "C": 1.0,
    "D": 0.5,
    "E": 0.1,
    "F": 0.0
}

### Dot-bracket structure annotation string
dot_bracket = "...............................(((((.....)))))........(((..(((((..[.[[[[[[[[......).)))))))......]]]]]]]]]....(((((((((.....)))))))))....................."

# --- Step 1: Load normalized profiles ---
profiles = {}

for code, mg in mg_map.items():
    folder = f"{base}/250608-r0337-1{code}-00"
    profile_file = f"{folder}/250608-r0337-1{code}-00_rJG0337_profile.txt"

    df = pd.read_csv(profile_file, sep="\t", comment="#")
    df = df[["Nucleotide", "Norm_profile"]]

    profiles[mg] = df.set_index("Nucleotide")["Norm_profile"]

# Create matrix: rows = Mg conc., columns = nucleotide
reactivity_matrix = pd.DataFrame(profiles).T.sort_index(ascending=False)

# --- Step 2: Δ relative to 5 mM instead of 0 mM ---
ref_profile = reactivity_matrix.loc[5.0]
delta_matrix = reactivity_matrix.subtract(ref_profile, axis=1)

# Remove the 5 mM row (will be zero)
delta_matrix = delta_matrix.drop(index=5.0)

# --- Step 3: Symmetric color limits ---
max_abs = np.nanmax(np.abs(delta_matrix.values))
vlim = max_abs

# --- Step 4: Custom colormap for absolute reactivity ---
cmap_abs = LinearSegmentedColormap.from_list(
    "white_yellow_red",
    ["white", "yellow", "red"]
)

# --- Step 5: Plot side-by-side ---
fig, axes = plt.subplots(1, 2, figsize=(22, 7))

# --- Heatmap: normalized reactivity ---
sns.heatmap(
    reactivity_matrix,
    cmap=cmap_abs,
    vmin=0,
    vmax=1,
    ax=axes[0],
    cbar_kws={"label": "Normalized SHAPE Reactivity"},
    linewidths=0
)
axes[0].set_title("Normalized SHAPE Reactivity")
axes[0].set_xlabel("Nucleotide Position")
axes[0].set_ylabel("Mg²⁺ concentration (mM)")

# --- Add dot-bracket annotation under the first heatmap ---
ax2 = axes[0].twiny()
ax2.xaxis.set_ticks_position('bottom')
ax2.xaxis.set_label_position('bottom')
ax2.spines['bottom'].set_position(('outward', 40))

positions = np.arange(len(dot_bracket))
ax2.set_xticks(positions)
ax2.set_xticklabels(list(dot_bracket), fontsize=6)

ax2.spines['top'].set_visible(False)
ax2.spines['bottom'].set_visible(False)
ax2.tick_params(axis='x', length=0)
ax2.set_xlim(axes[0].get_xlim())
axes[0].tick_params(axis='x', pad=2)

# --- Heatmap: delta reactivity ---
sns.heatmap(
    delta_matrix,
    cmap="seismic",
    center=0,
    vmin=-vlim,
    vmax=vlim,
    ax=axes[1],
    cbar_kws={"label": "Δ SHAPE Reactivity vs 5 mM"},
    linewidths=0
)
axes[1].set_title("Δ SHAPE Reactivity (relative to 5 mM Mg²⁺)")
axes[1].set_xlabel("Nucleotide Position")
axes[1].set_ylabel("")

# --- Add dot-bracket annotation under the delta heatmap ---
ax3 = axes[1].twiny()
ax3.xaxis.set_ticks_position('bottom')
ax3.xaxis.set_label_position('bottom')
ax3.spines['bottom'].set_position(('outward', 40))

ax3.set_xticks(positions)
ax3.set_xticklabels(list(dot_bracket), fontsize=6)

ax3.spines['top'].set_visible(False)
ax3.spines['bottom'].set_visible(False)
ax3.tick_params(axis='x', length=0)
ax3.set_xlim(axes[1].get_xlim())
axes[1].tick_params(axis='x', pad=2)

plt.tight_layout()

# --- Save output ---
outpath = f"{base}/shape_heatmaps_side_by_side3.pdf"
plt.savefig(outpath, dpi=300)
plt.show()

print(f"Saved: {outpath}")
