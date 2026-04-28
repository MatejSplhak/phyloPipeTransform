import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import matplotlib.patches as mpatches
import numpy as np

TSV_PATH = "experiment_results/merge_trigger_log_1H_OverClust.tsv"

df = pd.read_csv(TSV_PATH, sep="\t")
df["experiment"] = df["run"].str.extract(r"^([^_]+)")
df["seed_rank"] = df.groupby("experiment").cumcount()

# Compute variances for non-merged and merged cluster counts per experiment
variances = {}
for exp in df["experiment"].unique():
    # Variance for non-merged across all runs
    non_merged_var = df[df["experiment"] == exp]["non_merged_n_clusters"].var()
    
    # Variance for merged across runs where merge_triggered
    merged_df = df[(df["experiment"] == exp) & (df["merge_triggered"])]
    if len(merged_df) > 1:
        merged_var = merged_df["merged_n_clusters"].var()
    else:
        merged_var = None
    
    variances[exp] = {'non_merged': non_merged_var, 'merged': merged_var}

GROUPS = {
    "Subsample": sorted([e for e in df["experiment"].unique() if e.startswith("sub")]),
    "Noise": sorted([e for e in df["experiment"].unique() if e.startswith("noise")]),
    "Cluster count (k)": sorted([e for e in df["experiment"].unique() if e.startswith("k")]),
}

EXP_COLORS = [
    "#4e79a7", "#f28e2b", "#e15759", "#76b7b2", "#59a14f", "#edc948", "#b07aa1"
]

GT_COLOR = "#FF0D0D53"
MERGED_COLOR = "#2dc653"

fig, axes = plt.subplots(len(GROUPS) + 1, 1, figsize=(14, 4 * (len(GROUPS) + 1)))
fig.suptitle(f"PyClone-VI Merge Results", fontsize=13, y=1.01)

for ax, (group_name, exps) in zip(axes, GROUPS.items()):
    n_per_exp = 50
    offset = 0
    xtick_positions = []
    xtick_labels = []

    for ei, exp in enumerate(exps):
        sub = df[df["experiment"] == exp].sort_values("seed_rank").reset_index(drop=True)
        x = np.arange(offset, offset + len(sub))

        ax.plot(x, sub["non_merged_n_clusters"], color=EXP_COLORS[ei % len(EXP_COLORS)],
                linewidth=1.4, alpha=0.85, label=exp)

        merged = sub[sub["merge_triggered"]]
        mx = x[merged.index]
        ax.scatter(mx, merged["merged_n_clusters"], color=MERGED_COLOR,
                   s=18, zorder=4, linewidths=0)
        ax.plot(mx, merged["merged_n_clusters"], color=MERGED_COLOR,
                linewidth=1, linestyle=":", alpha=0.7)

        if offset > 0:
            ax.axvline(offset - 0.5, color="gray", linewidth=0.6, linestyle="--", alpha=0.4)

        mid = offset + len(sub) / 2
        xtick_positions.append(mid)
        xtick_labels.append(exp)
        offset += len(sub)
    ax.set_title(group_name, fontsize=11)
    ax.set_ylabel("N clusters")
    ax.set_xticks(xtick_positions)
    ax.set_xticklabels(xtick_labels, fontsize=9)
    ax.set_xlabel("Seeds →", labelpad=4)
    ax.tick_params(axis="x", length=0)
    ax.yaxis.set_major_locator(ticker.MaxNLocator(integer=True))
    ax.grid(axis="y", alpha=0.25)
    ax.set_xlim(-1, offset)

    legend_handles = [mpatches.Patch(color=EXP_COLORS[i], label=exp) for i, exp in enumerate(exps)]
    legend_handles += [
        plt.Line2D([0], [0], color=MERGED_COLOR, linewidth=1, linestyle=":", marker="o",
                   markersize=4, label="Merged"),
    ]
    ax.legend(handles=legend_handles, fontsize=8, loc="upper left", bbox_to_anchor=(1.02, 1), framealpha=0.8)

# Add variance plot
ax = axes[-1]
ax.set_title("Variance of Cluster Counts (Non-merged and Merged)", fontsize=11)
all_exps = []
for exps in GROUPS.values():
    all_exps.extend(exps)
x_pos = np.arange(len(all_exps))
width = 0.35
ax.bar(x_pos - width/2, [variances[exp]['non_merged'] for exp in all_exps], width, label='Non-merged', color='#4e79a7', alpha=0.7)
ax.bar(x_pos + width/2, [variances[exp]['merged'] if variances[exp]['merged'] is not None else 0 for exp in all_exps], width, label='Merged', color=MERGED_COLOR, alpha=0.7)
ax.set_xticks(x_pos)
ax.set_xticklabels(all_exps, rotation=45, ha='right', fontsize=9)
ax.set_ylabel("Variance")
ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1), framealpha=0.8)
ax.grid(axis="y", alpha=0.25)

plt.tight_layout()
plt.subplots_adjust(right=0.85)
out = "merge_results_1H_OverClust.png"
plt.savefig(out, dpi=150, bbox_inches="tight")
print(f"Saved: {out}")

# Print variances
print("\nCluster count variances:")
for exp in all_exps:
    nm_var = variances[exp]['non_merged']
    m_var = variances[exp]['merged']
    merged_str = f"{m_var:.2f}" if m_var is not None else "N/A"
    print(f"{exp}: Non-merged: {nm_var:.2f}, Merged: {merged_str}")