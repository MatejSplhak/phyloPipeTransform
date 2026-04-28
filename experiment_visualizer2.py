import argparse
import sys

try:
    import pandas as pd
    import matplotlib.pyplot as plt
    import numpy as np
except ImportError as e:
    sys.exit(f"Missing dependency: {e}. pip install pandas matplotlib numpy")


# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

EXP_COLORS = [
    "#4e79a7", "#f28e2b", "#e15759", "#76b7b2", "#59a14f",
    "#edc948", "#b07aa1", "#ff9da7", "#9c755f", "#bab0ac",
]
MERGED_COLOR    = "#2dc653"
NON_MERGED_COLOR = '#4e79a7'


# ---------------------------------------------------------------------------
# Mode detection
# ---------------------------------------------------------------------------

def detect_mode(df: pd.DataFrame) -> str:
    if "condition_a" in df.columns and "condition_b" in df.columns:
        return "condition_stability"
    return "cross_run"


# ---------------------------------------------------------------------------
# Data preparation
# ---------------------------------------------------------------------------

def prepare_cross_run(df: pd.DataFrame) -> pd.DataFrame:
    """
    Cross-run format:
      condition = "sub70_seed1087"  →  sub_exp="sub70", seed=1087
      group_label = sub_exp
      pair_label  = condition  (used on x-axis)
    """
    df = df.copy()
    df["sub_exp"]    = df["condition"].str.extract(r"^([^_]+)")
    df["seed"]       = df["condition"].str.extract(r"seed(\d+)").astype(float)
    df["group_label"] = df["sub_exp"]
    df["pair_label"]  = df["condition"]
    return df


def prepare_condition_stability(df: pd.DataFrame) -> pd.DataFrame:
    """
    Condition-stability format:
      condition_a = "k10", condition_b = "k12", seed = 1087
      group_label = "k10 vs k12"
      pair_label  = seed (as string, for x-axis)
    """
    df = df.copy()
    df["group_label"] = df["condition_a"] + " vs " + df["condition_b"]
    df["pair_label"]  = df["seed"].astype(str)
    df["seed"]        = df["seed"].astype(float)
    # Keep sub_exp consistent with cross-run naming conventions
    df["sub_exp"]     = df["group_label"]
    return df


def pivot_to_wide(df: pd.DataFrame) -> pd.DataFrame:
    """
    Pivot so each row has both merged and non-merged norm_distance.
    Works for both modes since they share group_label / pair_label / seed columns
    after preparation.
    """
    pivot = df.pivot_table(
        index=["exp", "group_label", "pair_label", "seed"],
        columns="variant",
        values="norm_distance",
        aggfunc="mean",
    ).reset_index()
    pivot.columns.name = None

    # Rename whichever variant columns exist
    rename = {}
    if "merged" in pivot.columns:
        rename["merged"] = "merged_dist"
    if "non-merged" in pivot.columns:
        rename["non-merged"] = "non_merged_dist"
    pivot = pivot.rename(columns=rename)

    # Ensure both columns exist even if one variant is absent
    for col in ("merged_dist", "non_merged_dist"):
        if col not in pivot.columns:
            pivot[col] = float("nan")

    return pivot.sort_values(["group_label", "seed"]).reset_index(drop=True)


# ---------------------------------------------------------------------------
# Grouping helper
# ---------------------------------------------------------------------------

def build_groups(pivot: pd.DataFrame, mode: str) -> dict:
    """
    Returns an OrderedDict: group_title -> [group_label, ...]

    Cross-run:   guess group from sub_exp name (Subsampling / Noise / k / Other)
    Cond-stab:   each unique exp gets its own group (or merge all into one)
    """
    all_labels = sorted(pivot["group_label"].unique())

    if mode == "cross_run":
        groups = {}
        for lbl in all_labels:
            lower = lbl.lower()
            if "sub" in lower:
                g = "Subsampling"
            elif "noise" in lower:
                g = "Noise"
            elif lower.startswith("k"):
                g = "Cluster count (k)"
            else:
                g = "Other"
            groups.setdefault(g, []).append(lbl)
    else:
        # Condition-stability: group by exp if multiple, else one panel
        exps = sorted(pivot["exp"].unique())
        if len(exps) > 1:
            groups = {}
            for exp in exps:
                exp_labels = sorted(
                    pivot[pivot["exp"] == exp]["group_label"].unique()
                )
                groups[exp] = exp_labels
        else:
            groups = {"Condition pairs": all_labels}

    return {k: v for k, v in groups.items() if v}


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def plot_stability(pivot: pd.DataFrame, groups: dict, mode: str,
                   output_path: str, title_suffix: str = ""):
    n_groups  = len(groups)
    n_panels  = n_groups + 1          # +1 for variance bar chart
    fig_h     = max(4 * n_panels, 8)
    fig, axes = plt.subplots(n_panels, 1, figsize=(14, fig_h))
    if n_panels == 1:
        axes = [axes]

    x_label = "Seeds →" if mode == "cross_run" else "Seed"
    main_title = f"PyClone-VI Stability Distances K-sens Merged vs Non-merged (CRUK0001-Hatchet2)"
    if title_suffix:
        main_title += f"  [{title_suffix}]"
    fig.suptitle(main_title, fontsize=13, y=1.01)

    variances = {}   # label -> {merged, non_merged, max_increase, max_decrease}

    for ax, (group_name, labels) in zip(axes, groups.items()):
        offset = 0
        xtick_positions = []
        xtick_labels    = []

        for ei, label in enumerate(labels):
            sub = pivot[pivot["group_label"] == label].copy()
            sub = sub.sort_values("seed").reset_index(drop=True)
            if sub.empty:
                continue

            x     = np.arange(offset, offset + len(sub))
            color = "#4e79a7"

            # Non-merged line (solid)
            nm_vals = sub["non_merged_dist"]
            if nm_vals.notna().sum() > 0:
                ax.plot(x, nm_vals, color=color, linewidth=1.4, alpha=0.85,
                        linestyle="-", label=f"{label} — non-merged")

            # Merged line (dotted + markers)
            m_vals = sub["merged_dist"]
            if m_vals.notna().sum() > 0:
                ax.plot(x, m_vals, color=color, linewidth=1.4, alpha=0.85,
                        linestyle=":", marker="o", markersize=4,
                        label=f"{label} — merged")

            # Shaded band
            better = m_vals < nm_vals  # merged lower = better
            ax.fill_between(x, nm_vals, m_vals, where=better,  alpha=0.3, color=MERGED_COLOR)
            ax.fill_between(x, nm_vals, m_vals, where=~better, alpha=0.3, color="#e90004")

            # Separator between label groups
            if offset > 0:
                ax.axvline(offset - 0.5, color="gray", linewidth=0.6,
                           linestyle="--", alpha=0.4)

            mid = offset + len(sub) / 2
            xtick_positions.append(mid)

            # X-tick label: for condition-stability use the pair label,
            # for cross-run use the sub_exp (condition is the x label)
            xtick_labels.append(label)
            offset += len(sub)

            # Compute stats only over paired seeds (both merged and non-merged exist)
            # so means and deltas are over the same population
            paired = sub.dropna(subset=["merged_dist", "non_merged_dist"])
            delta = paired["merged_dist"] - paired["non_merged_dist"]

            max_increase = delta.max() if len(delta) > 0 and delta.max() > 0 else 0.0
            max_decrease = abs(delta.min()) if len(delta) > 0 and delta.min() < 0 else 0.0

            variances[label] = {
                "non_merged":   paired["non_merged_dist"].mean() if len(paired) > 0 else 0.0,
                "merged":       paired["merged_dist"].mean()     if len(paired) > 0 else 0.0,
                "max_increase": max_increase,
                "max_decrease": max_decrease,
                "n_paired":     len(paired),
            }

        ax.set_title(group_name, fontsize=11)
        ax.set_ylabel("Normalised distance")
        ax.set_xticks(xtick_positions)
        ax.set_xticklabels(xtick_labels, fontsize=9, rotation=15 if mode == "condition_stability" else 0)
        ax.set_xlabel(x_label, labelpad=4)
        ax.tick_params(axis="x", length=0)
        ax.grid(axis="y", alpha=0.25)
        ax.set_xlim(-1, offset)

        # Legend - 4 elements: merged/non-merged lines + shade color assignments
        legend_handles = [
            plt.Line2D([0], [0], color="#4e79a7", linewidth=1.8,
                       linestyle="-", label="Merged"),
            plt.Line2D([0], [0], color="#4e79a7", linewidth=1.4,
                       linestyle=":", label="Non-merged"),
            plt.Rectangle((0, 0), 1, 1, fc=MERGED_COLOR, alpha=0.3,
                          label="Merged better (shade)"),
            plt.Rectangle((0, 0), 1, 1, fc="#e90004", alpha=0.3,
                          label="Non-merged better (shade)"),
        ]
        ax.legend(handles=legend_handles, fontsize=8, loc="upper left", bbox_to_anchor=(1.02, 1), framealpha=0.8)

    # ── Bar chart (bottom panel) ─────────────────────────────────────────────
    ax       = axes[-1]
    all_lbls = list(variances.keys())
    x_pos    = np.arange(len(all_lbls))
    n_bars   = 4
    width    = 0.15
    total_w  = n_bars * width

    ax.bar(x_pos - total_w / 2 + 0.5 * width,
           [variances[l]["non_merged"] for l in all_lbls],
           width, label="Mean non-merged", color=NON_MERGED_COLOR, alpha=0.7)
    ax.bar(x_pos - total_w / 2 + 1.5 * width,
           [variances[l]["merged"] for l in all_lbls],
           width, label="Mean merged", color=MERGED_COLOR, alpha=0.7)

    ax.set_title("Mean Normalised Distance (Merged vs Non-merged)", fontsize=11)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(all_lbls, rotation=45, ha="right", fontsize=9)
    ax.set_ylabel("Normalised distance")
    ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.02, 1), framealpha=0.8)
    ax.grid(axis="y", alpha=0.25)

    plt.tight_layout()
    plt.subplots_adjust(right=0.85)
    plt.savefig(output_path, dpi=150, bbox_inches="tight")
    print(f"Saved: {output_path}")


# ---------------------------------------------------------------------------
# Summary stats
# ---------------------------------------------------------------------------

def print_summary(pivot: pd.DataFrame, mode: str):
    print(f"\nNormalised distance summary — mode: {mode}")
    print(f"{'Label':<30} {'Variant':<12} {'Mean':>8} {'Std':>8} {'N':>4}")
    print("-" * 66)
    for label in sorted(pivot["group_label"].unique()):
        sub = pivot[pivot["group_label"] == label]
        for col, vname in [("non_merged_dist", "non-merged"), ("merged_dist", "merged")]:
            vals = sub[col].dropna()
            if len(vals) == 0:
                continue
            print(f"  {label:<28} {vname:<12} {vals.mean():>8.4f} {vals.std():>8.4f} {len(vals):>4}")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Visualise PyClone-VI stability distances (cross-run or condition-stability)."
    )
    parser.add_argument("--input", "-i", required=True,
                        help="Path to stability distances TSV")
    parser.add_argument("--output", "-o", default=None,
                        help="Output PNG path (default: auto-derived from input name)")
    parser.add_argument("--title", default="",
                        help="Optional suffix appended to the plot title")
    args = parser.parse_args()

    df = pd.read_csv(args.input, sep="\t")
    mode = detect_mode(df)
    print(f"Detected mode: {mode}", file=sys.stderr)

    if mode == "condition_stability":
        df = prepare_condition_stability(df)
    else:
        df = prepare_cross_run(df)

    pivot  = pivot_to_wide(df)
    groups = build_groups(pivot, mode)

    if not groups:
        sys.exit("No groups found — check that the TSV has the expected columns.")

    out = args.output or args.input.replace(".tsv", "_plot.png")
    plot_stability(pivot, groups, mode, out, title_suffix=args.title)
    print_summary(pivot, mode)


if __name__ == "__main__":
    main()