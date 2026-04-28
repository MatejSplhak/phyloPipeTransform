import argparse
import os
import subprocess
import logging
import json
import itertools
from pathlib import Path
from datetime import datetime

import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, v_measure_score
from sklearn.metrics import silhouette_score
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[logging.StreamHandler()],
)
log = logging.getLogger(__name__)

PYCLONE_CONDA = "pyclone-vi"
SCALA_CONDA = "spark-scala"
PYCLONE_NUM_CLUSTERS = 15
PYCLONE_NUM_RESTARTS = 20
SUBSAMPLE_FRACTION = 0.7
VAF_NOISE_LEVELS = []
CLUSTER_RANGE = [10, 12, 15]
N_CONSENSUS_SEEDS = 5
N_CONSENSUS_REPLICAS = 2
CONSENSUS_THRESHOLDS = [0.3, 0.4, 0.5, 0.6, 0.7]

# 50 static seeds for robust experimentation
SEEDS = [
    42, 123, 256, 389, 512, 637, 741, 853, 964, 1087,
    1201, 1342, 1478, 1593, 1717, 1834, 1956, 2073, 2198, 2314,
    2447, 2563, 2689, 2801, 2934, 3057, 3172, 3298, 3415, 3537,
    3661, 3784, 3907, 4023, 4156, 4278, 4391, 4517, 4638, 4762,
    4889, 5013, 5137, 5264, 5389, 5512, 5638, 5761, 5887, 6013,
]


# ─── Infrastructure ───────────────────────────────────────────────────────────

def run_cmd(cmd: str, conda_env: str, cwd: str = None) -> subprocess.CompletedProcess:
    full_cmd = f"conda run -n {conda_env} {cmd}"
    log.info(f"CMD [{conda_env}]: {cmd}")
    result = subprocess.run(full_cmd, shell=True, capture_output=True, text=True, cwd=cwd)
    if result.stdout:
        log.debug(f"STDOUT: {result.stdout[-2000:]}")
    if result.returncode != 0:
        log.error(f"STDERR: {result.stderr}")
        raise RuntimeError(f"Command failed (exit {result.returncode}): {cmd}")
    return result


def run_pyclone_fit(input_tsv: str, clusters_tsv: str, seed: int, num_clusters: int = PYCLONE_NUM_CLUSTERS) -> str:
    h5_path = clusters_tsv.replace(".tsv", ".h5")
    run_cmd(
        f"pyclone-vi fit "
        f"--in-file {input_tsv} "
        f"--out-file {h5_path} "
        f"--num-threads 8 "
        f"--seed {seed} "
        f"--num-clusters {num_clusters} "
        f"--num-restarts {PYCLONE_NUM_RESTARTS} "
        f"--convergence-threshold 1e-6",
        PYCLONE_CONDA,
    )
    run_cmd(
        f"pyclone-vi write-results-file --in-file {h5_path} --out-file {clusters_tsv}",
        PYCLONE_CONDA,
    )
    return clusters_tsv


def run_scala_postprocess(
    pyclone_input: str,
    pyclone_output: str,
    annotation_file: str,
    postprocessed_base: str,
    sbt_project_dir: str,
) -> tuple[str, str | None]:
    os.makedirs(os.path.dirname(postprocessed_base), exist_ok=True)
    run_cmd(
        f"sbt \"runMain pipeline.tools.PycloneViTool postprocess "
        f"--output {postprocessed_base} "
        f"--pyclone-input {pyclone_input} "
        f"--pyclone-output {pyclone_output} "
        f"--annotation-file {annotation_file}\"",
        SCALA_CONDA,
        cwd=sbt_project_dir,
    )
    non_merged = postprocessed_base.replace(".tsv", "_non-merged.tsv")
    merged = postprocessed_base.replace(".tsv", "_merged.tsv")

    if not os.path.exists(non_merged):
        raise RuntimeError(f"Expected non-merged output not found: {non_merged}")

    has_merged = os.path.exists(merged)
    log.info(
        f"  Scala output: non-merged=OK  "
        f"merged={'YES — merge occurred' if has_merged else 'NO — no merge triggered'}"
    )
    return non_merged, (merged if has_merged else None)


# ─── Data helpers ─────────────────────────────────────────────────────────────

def load_cluster_assignments(tsv_path: str) -> pd.DataFrame:
    return pd.read_csv(tsv_path, sep="\t")


def get_mutation_cluster_map(df: pd.DataFrame) -> pd.Series:
    if "mutation_id" in df.columns and "cluster_id" in df.columns:
        per_mutation = df.groupby("mutation_id")["cluster_id"].first()
        return per_mutation
    raise ValueError(f"Cannot extract mutation->cluster map from columns: {df.columns.tolist()}")

def subsample_input(df: pd.DataFrame, fraction: float, seed: int) -> pd.DataFrame:
    if fraction >= 1.0:
        return df.copy()
    rng = np.random.default_rng(seed)
    mutation_ids = df["mutation_id"].unique()
    sampled = rng.choice(mutation_ids, size=int(len(mutation_ids) * fraction), replace=False)
    return df[df["mutation_id"].isin(sampled)].copy()


def add_vaf_noise(df: pd.DataFrame, noise_std: float, seed: int) -> pd.DataFrame:
    if noise_std == 0.0:
        return df.copy()
    out = df.copy()
    rng = np.random.default_rng(seed)
    total = out["ref_counts"] + out["alt_counts"]
    vaf = out["alt_counts"] / total.replace(0, np.nan)
    noisy_vaf = (vaf + rng.normal(0, noise_std, size=len(vaf))).clip(0.001, 0.999)
    noisy_alt = (noisy_vaf * total).round().fillna(0)
    out["alt_counts"] = noisy_alt.astype(int).clip(0)
    out["ref_counts"] = (total - out["alt_counts"]).clip(0)
    return out


# ─── Metrics ──────────────────────────────────────────────────────────────────

def compute_pairwise_metrics(assignments: list[tuple[str, pd.Series]]) -> pd.DataFrame:
    records = []
    for (name_a, s_a), (name_b, s_b) in itertools.combinations(assignments, 2):
        common = s_a.index.intersection(s_b.index)
        if len(common) < 2:
            continue
        a, b = s_a[common].values, s_b[common].values
        records.append({
            "run_a": name_a,
            "run_b": name_b,
            "n_common_mutations": len(common),
            "ARI": round(adjusted_rand_score(a, b), 4),
            "NMI": round(normalized_mutual_info_score(a, b), 4),
            "V_measure": round(v_measure_score(a, b), 4),
        })
    return pd.DataFrame(records)


def compute_ccf_silhouette_from_scala(tsv_path: str) -> float | None:
    df = pd.read_csv(tsv_path, sep="\t")
    if "cluster_id" not in df.columns or "cp" not in df.columns:
        return None
    try:
        pivot = df.pivot_table(
            index="mutation_id",
            columns="sample_id",
            values="cp",
            aggfunc="first"
        ).fillna(0)
        labels = df.drop_duplicates("mutation_id").set_index("mutation_id")["cluster_id"]
        labels = labels.loc[pivot.index]
        if labels.nunique() < 2 or labels.nunique() >= len(labels):
            return None
        return round(silhouette_score(pivot.values, labels.values), 4)
    except Exception as e:
        log.debug(f"Silhouette computation failed: {e}")
        return None

def cluster_count_distribution(assignments: list[tuple[str, pd.Series]]) -> pd.DataFrame:
    return pd.DataFrame([{"run": n, "n_clusters": s.nunique()} for n, s in assignments])


def log_pairwise_summary(label: str, df: pd.DataFrame):
    if df.empty:
        return
    log.info(
        f"  {label} — "
        f"ARI mean={df['ARI'].mean():.4f} std={df['ARI'].std():.4f}  "
        f"NMI mean={df['NMI'].mean():.4f}"
    )


def write_summary(output_dir: str, summary: dict):
    path = os.path.join(output_dir, "experiment_summary.json")
    with open(path, "w") as f:
        json.dump(summary, f, indent=2, default=str)
    log.info(f"Summary written to {path}")


# ─── Per-run executor ─────────────────────────────────────────────────────────
#
# Returns a dict:
#   run_name        : str
#   raw_map         : pd.Series  mutation_id -> cluster_id
#   non_merged_map  : pd.Series | None
#   merged_map      : pd.Series | None   (only if merge was triggered)
#   merge_triggered : bool

def execute_run(
    run_name: str,
    run_dir: Path,
    input_tsv: str,
    annotation_file: str,
    sbt_project_dir: str,
    skip_scala: bool,
    seed: int,
    num_clusters: int = PYCLONE_NUM_CLUSTERS,
) -> dict | None:
    run_dir.mkdir(parents=True, exist_ok=True)
    clusters_tsv = str(run_dir / "pyclone_clusters.tsv")

    try:
        run_pyclone_fit(input_tsv, clusters_tsv, seed=seed, num_clusters=num_clusters)
    except Exception as e:
        log.warning(f"  [{run_name}] PyClone fit failed: {e}")
        return None

    raw_df = load_cluster_assignments(clusters_tsv)
    raw_map = get_mutation_cluster_map(raw_df)
    log.info(f"  [{run_name}] raw n_clusters={raw_map.nunique()}  n_mutations={len(raw_map)}")

    result = {
        "run_name": run_name,
        "raw_map": raw_map,
        "non_merged_map": None,
        "merged_map": None,
        "merge_triggered": False,
    }

    if skip_scala:
        return result

    postproc_base = str(run_dir / "pyclone_postprocessed.tsv")
    try:
        non_merged_path, merged_path = run_scala_postprocess(
            pyclone_input=input_tsv,
            pyclone_output=clusters_tsv,
            annotation_file=annotation_file,
            postprocessed_base=postproc_base,
            sbt_project_dir=sbt_project_dir,
        )
        non_merged_map = get_mutation_cluster_map(load_cluster_assignments(non_merged_path))
        result["non_merged_map"] = non_merged_map
        silhouette_nm = compute_ccf_silhouette_from_scala(non_merged_path)

        if merged_path:
            merged_map = get_mutation_cluster_map(load_cluster_assignments(merged_path))
            result["merged_map"] = merged_map
            result["merge_triggered"] = True
            silhouette_m = compute_ccf_silhouette_from_scala(merged_path)
            log.info(
                f"  [{run_name}] MERGE TRIGGERED  "
                f"non-merged n_clusters={non_merged_map.nunique()}  "
                f"merged n_clusters={merged_map.nunique()}  "
                f"silhouette non-merged={silhouette_nm}  merged={silhouette_m}"
            )
        else:
            log.info(
                f"  [{run_name}] no merge  "
                f"non-merged n_clusters={non_merged_map.nunique()}  "
                f"silhouette={silhouette_nm}"
            )

    except Exception as e:
        log.warning(f"  [{run_name}] Scala postprocess failed: {e}")

    return result


# ─── Per-experiment summariser ────────────────────────────────────────────────
#
# Computes and saves pairwise metrics for raw, non-merged, and merged
# assignments independently, then returns a summary dict for the JSON report.

def summarise_run_set(runs: list[dict], exp_dir: Path, label: str) -> dict:
    raw_assignments = [(r["run_name"], r["raw_map"]) for r in runs]
    non_merged_assignments = [
        (r["run_name"], r["non_merged_map"]) for r in runs if r["non_merged_map"] is not None
    ]
    merged_assignments = [
        (r["run_name"], r["merged_map"]) for r in runs if r["merged_map"] is not None
    ]
    merge_rate = sum(r["merge_triggered"] for r in runs) / len(runs) if runs else 0.0

    log.info(
        f"\n  [{label}] merge triggered in "
        f"{sum(r['merge_triggered'] for r in runs)}/{len(runs)} runs ({merge_rate:.0%})"
    )

    out: dict = {"merge_rate": round(merge_rate, 4)}

    if len(raw_assignments) >= 2:
        pw_raw = compute_pairwise_metrics(raw_assignments)
        pw_raw.to_csv(exp_dir / f"{label}_pairwise_raw.tsv", sep="\t", index=False)
        log_pairwise_summary(f"{label} raw pyclone", pw_raw)
        counts_raw = cluster_count_distribution(raw_assignments)
        counts_raw.to_csv(exp_dir / f"{label}_cluster_counts_raw.tsv", sep="\t", index=False)
        out["raw_pyclone"] = {
            "mean_ARI": round(float(pw_raw["ARI"].mean()), 4),
            "std_ARI": round(float(pw_raw["ARI"].std()), 4),
            "mean_NMI": round(float(pw_raw["NMI"].mean()), 4),
            "mean_Vmeasure": round(float(pw_raw["V_measure"].mean()), 4),
            "cluster_count_std": round(float(counts_raw["n_clusters"].std()), 4),
        }

    if len(non_merged_assignments) >= 2:
        pw_nm = compute_pairwise_metrics(non_merged_assignments)
        pw_nm.to_csv(exp_dir / f"{label}_pairwise_non_merged.tsv", sep="\t", index=False)
        log_pairwise_summary(f"{label} non-merged", pw_nm)
        out["non_merged"] = {
            "mean_ARI": round(float(pw_nm["ARI"].mean()), 4),
            "std_ARI": round(float(pw_nm["ARI"].std()), 4),
            "mean_NMI": round(float(pw_nm["NMI"].mean()), 4),
        }

    if len(merged_assignments) >= 2:
        pw_m = compute_pairwise_metrics(merged_assignments)
        pw_m.to_csv(exp_dir / f"{label}_pairwise_merged.tsv", sep="\t", index=False)
        log_pairwise_summary(f"{label} merged", pw_m)
        counts_merged = cluster_count_distribution(merged_assignments)
        counts_merged.to_csv(exp_dir / f"{label}_cluster_counts_merged.tsv", sep="\t", index=False)
        out["merged"] = {
            "mean_ARI": round(float(pw_m["ARI"].mean()), 4),
            "std_ARI": round(float(pw_m["ARI"].std()), 4),
            "mean_NMI": round(float(pw_m["NMI"].mean()), 4),
            "cluster_count_std": round(float(counts_merged["n_clusters"].std()), 4),
        }

    return out


# ─── Experiment 4: global consensus ───────────────────────────────────────────

def run_exp4_consensus(all_runs: list[dict], exp4_dir: Path, summary: dict):
    log.info("\n" + "=" * 60)
    log.info("EXPERIMENT 4: Merged result as consensus — proximity to all raw runs")
    log.info("=" * 60)

    all_raw = [(r["run_name"], r["raw_map"]) for r in all_runs]

    # Prefer merged output if merge was triggered, non-merged otherwise
    all_postprocessed = []
    for r in all_runs:
        if r["merged_map"] is not None:
            all_postprocessed.append((f"merged_{r['run_name']}", r["merged_map"]))
        elif r["non_merged_map"] is not None:
            all_postprocessed.append((f"nonmerged_{r['run_name']}", r["non_merged_map"]))

    if not all_postprocessed or len(all_raw) < 2:
        log.warning("  Insufficient data for consensus experiment.")
        return

    raw_pairwise = compute_pairwise_metrics(all_raw)
    baseline_ari = float(raw_pairwise["ARI"].mean()) if not raw_pairwise.empty else None
    raw_pairwise.to_csv(exp4_dir / "all_raw_pairwise.tsv", sep="\t", index=False)

    consensus_records = []
    for post_name, post_map in all_postprocessed:
        aris = []
        for raw_name, raw_map in all_raw:
            common = post_map.index.intersection(raw_map.index)
            if len(common) < 2:
                continue
            aris.append(adjusted_rand_score(post_map[common].values, raw_map[common].values))
        if aris:
            consensus_records.append({
                "postprocessed_run": post_name,
                "mean_ARI_vs_all_raw": round(np.mean(aris), 4),
                "std_ARI_vs_all_raw": round(np.std(aris), 4),
                "min_ARI": round(np.min(aris), 4),
                "max_ARI": round(np.max(aris), 4),
                "n_raw_runs_compared": len(aris),
            })

    if not consensus_records:
        return

    consensus_df = pd.DataFrame(consensus_records)
    consensus_df.to_csv(exp4_dir / "postprocessed_vs_raw_consensus.tsv", sep="\t", index=False)

    mean_post_ari = float(consensus_df["mean_ARI_vs_all_raw"].mean())
    merged_only = consensus_df[consensus_df["postprocessed_run"].str.startswith("merged_")]
    nonmerged_only = consensus_df[consensus_df["postprocessed_run"].str.startswith("nonmerged_")]

    if baseline_ari is not None:
        log.info(f"\n  Baseline inter-run ARI (raw vs raw): {baseline_ari:.4f}")
    log.info(f"  Post-processed mean ARI vs all raw: {mean_post_ari:.4f}")
    if not merged_only.empty:
        log.info(f"  Merged-only mean ARI vs raw: {merged_only['mean_ARI_vs_all_raw'].mean():.4f}")
    if not nonmerged_only.empty:
        log.info(f"  Non-merged-only mean ARI vs raw: {nonmerged_only['mean_ARI_vs_all_raw'].mean():.4f}")

    delta = (mean_post_ari - baseline_ari) if baseline_ari is not None else None
    if delta is not None:
        log.info(f"  Delta (post-processed vs raw-to-raw baseline): {delta:+.4f}")

    summary["experiments"]["exp4_consensus"] = {
        "baseline_inter_run_ARI": round(baseline_ari, 4) if baseline_ari else None,
        "postprocessed_mean_ARI_vs_raw": round(mean_post_ari, 4),
        "merged_mean_ARI_vs_raw": (
            round(float(merged_only["mean_ARI_vs_all_raw"].mean()), 4)
            if not merged_only.empty else None
        ),
        "nonmerged_mean_ARI_vs_raw": (
            round(float(nonmerged_only["mean_ARI_vs_all_raw"].mean()), 4)
            if not nonmerged_only.empty else None
        ),
        "delta": round(delta, 4) if delta is not None else None,
    }


# ─── Consensus Clustering ─────────────────────────────────────────────────────

def build_co_clustering_matrix(assignments: list[pd.Series]) -> tuple[np.ndarray, np.ndarray]:
    """Build a co-clustering matrix from multiple run assignments.
    
    Returns:
        co_matrix: (n_mutations x n_mutations) matrix of co-clustering frequencies [0,1]
        mutation_ids: array of mutation_id strings (index into matrix)
    """
    # Get common mutations across all runs
    common = assignments[0].index
    for s in assignments[1:]:
        common = common.intersection(s.index)
    common = common.sort_values()
    mutation_ids = common.values
    n = len(mutation_ids)
    
    co_matrix = np.zeros((n, n), dtype=np.float64)
    
    for s in assignments:
        labels = s.loc[common].values
        # same_cluster[i,j] = 1 if mutation i and j are in the same cluster
        same = (labels[:, None] == labels[None, :]).astype(np.float64)
        co_matrix += same
    
    co_matrix /= len(assignments)
    return co_matrix, mutation_ids


def consensus_cluster(co_matrix: np.ndarray, threshold: float) -> np.ndarray:
    """Apply hierarchical clustering on the co-clustering distance matrix.
    
    Args:
        co_matrix: (n x n) co-clustering frequency matrix
        threshold: distance threshold for fcluster (1 - co_freq)
    
    Returns:
        labels: cluster assignment for each mutation
    """
    distance_matrix = 1.0 - co_matrix
    # Zero out diagonal and fix floating point
    np.fill_diagonal(distance_matrix, 0.0)
    distance_matrix = np.clip(distance_matrix, 0.0, 1.0)
    # Make symmetric
    distance_matrix = (distance_matrix + distance_matrix.T) / 2.0
    
    condensed = squareform(distance_matrix)
    Z = linkage(condensed, method='average')
    labels = fcluster(Z, t=threshold, criterion='distance')
    return labels


def run_exp5_consensus(
    base_df: pd.DataFrame,
    baseline_input: str,
    annotation_file: str,
    sbt_project_dir: str,
    exp5_dir: Path,
    summary: dict,
    skip_scala: bool,
):
    """Experiment 5: Co-clustering consensus — between-run stability across k.
    
    Design:
      - For each k in CLUSTER_RANGE (10, 12, 15):
        - Build N_CONSENSUS_REPLICAS independent consensus outputs, each from
          a different pool of N_CONSENSUS_SEEDS PyClone-VI fits
      - Total consensus outputs: N_CONSENSUS_REPLICAS * len(CLUSTER_RANGE)
      - Compare ALL consensus outputs pairwise (ARI/NMI) to measure:
        1. Within-k stability: do two consensus replicas at same k agree?
        2. Cross-k stability: do consensus outputs at k10 vs k12 vs k15 agree?
      - Baseline: also run the same seeds through agglo merge for comparison
    """
    log.info("\n" + "=" * 60)
    log.info("EXPERIMENT 5: Co-clustering consensus — between-run stability")
    log.info("=" * 60)
    
    n_replicas = N_CONSENSUS_REPLICAS
    seeds_per_replica = N_CONSENSUS_SEEDS
    total_seeds_needed = n_replicas * seeds_per_replica
    
    log.info(f"  Cluster range: {CLUSTER_RANGE}")
    log.info(f"  Replicas per k: {n_replicas}")
    log.info(f"  Seeds per replica: {seeds_per_replica}")
    log.info(f"  Total PyClone-VI fits: {total_seeds_needed * len(CLUSTER_RANGE)}")
    
    # Split seeds into non-overlapping pools for each replica
    seed_pools = []
    for rep in range(n_replicas):
        start = rep * seeds_per_replica
        end = start + seeds_per_replica
        seed_pools.append(SEEDS[start:end])
    
    log.info(f"  Seed pools: {seed_pools}")
    
    # ── Phase 1: Run all PyClone-VI fits and build consensus outputs ──
    # Structure: consensus_outputs[label] = pd.Series(mutation_id -> cluster_id)
    # Also: agglo_outputs[label] = pd.Series (from merged post-processing)
    consensus_outputs = {}  # e.g. "k10_r1" -> pd.Series
    agglo_outputs = {}      # e.g. "k10_r1_merged" -> pd.Series
    raw_outputs = {}        # e.g. "k10_r1_seeds" -> list[pd.Series]
    
    for k in CLUSTER_RANGE:
        for rep_idx, seed_pool in enumerate(seed_pools):
            label = f"k{k}_r{rep_idx + 1}"
            log.info(f"\n--- Building consensus: {label} (seeds={seed_pool}) ---")
            
            rep_dir = exp5_dir / label
            rep_dir.mkdir(parents=True, exist_ok=True)
            
            # Run PyClone-VI for each seed in this pool
            rep_assignments = []
            rep_agglo_runs = []
            
            for seed in seed_pool:
                run_name = f"{label}_seed{seed}"
                run_dir = rep_dir / f"seed{seed}"
                r = execute_run(
                    run_name=run_name,
                    run_dir=run_dir,
                    input_tsv=baseline_input,
                    annotation_file=annotation_file,
                    sbt_project_dir=sbt_project_dir,
                    skip_scala=skip_scala,
                    seed=seed,
                    num_clusters=k,
                )
                if r:
                    rep_assignments.append(r["raw_map"])
                    rep_agglo_runs.append(r)
            
            if len(rep_assignments) < 2:
                log.warning(f"  {label}: Not enough runs ({len(rep_assignments)}). Skipping.")
                continue
            
            raw_outputs[label] = rep_assignments
            
            # Build co-clustering matrix for this replica
            co_matrix, mutation_ids = build_co_clustering_matrix(rep_assignments)
            
            # Log matrix stats
            upper_tri = co_matrix[np.triu_indices_from(co_matrix, k=1)]
            n_ambiguous = ((upper_tri > 0.2) & (upper_tri < 0.8)).sum()
            log.info(
                f"  {label} co-matrix: {len(mutation_ids)} muts, "
                f"mean={upper_tri.mean():.3f}, ambiguous={n_ambiguous}"
            )
            
            # Apply consensus at best threshold (we'll try all and pick later)
            for thresh in CONSENSUS_THRESHOLDS:
                labels = consensus_cluster(co_matrix, thresh)
                assignment = pd.Series(labels, index=mutation_ids)
                consensus_outputs[f"{label}_t{thresh}"] = assignment
                log.info(f"    t={thresh}: {assignment.nunique()} clusters")
            
            # Collect agglo merged outputs for baseline comparison
            for r in rep_agglo_runs:
                if r["merged_map"] is not None:
                    agglo_outputs[f"{r['run_name']}_merged"] = r["merged_map"]
                elif r["non_merged_map"] is not None:
                    agglo_outputs[f"{r['run_name']}_nonmerged"] = r["non_merged_map"]
    
    if len(consensus_outputs) < 2:
        log.warning("  Not enough consensus outputs to compare. Skipping.")
        return
    
    # ── Phase 2: Pairwise stability comparison of all consensus outputs ──
    log.info("\n--- Phase 2: Pairwise consensus stability ---")
    
    consensus_pairwise_records = []
    consensus_labels = sorted(consensus_outputs.keys())
    
    for (label_a, map_a), (label_b, map_b) in itertools.combinations(
        [(l, consensus_outputs[l]) for l in consensus_labels], 2
    ):
        common = map_a.index.intersection(map_b.index)
        if len(common) < 2:
            continue
        
        ari = adjusted_rand_score(map_a[common].values, map_b[common].values)
        nmi = normalized_mutual_info_score(map_a[common].values, map_b[common].values)
        
        # Parse k and replica from label (e.g. "k10_r1_t0.5")
        parts_a = label_a.split("_")
        parts_b = label_b.split("_")
        k_a = parts_a[0]  # "k10"
        k_b = parts_b[0]  # "k12"
        rep_a = parts_a[1]  # "r1"
        rep_b = parts_b[1]  # "r2"
        thresh_a = parts_a[2]  # "t0.5"
        thresh_b = parts_b[2]
        
        # Categorize comparison type
        if k_a == k_b and rep_a == rep_b:
            comp_type = "same_k_same_rep"
        elif k_a == k_b and rep_a != rep_b and thresh_a == thresh_b:
            comp_type = "within_k"  # Same k, different seed pools — this is stability
        elif k_a != k_b and rep_a == rep_b and thresh_a == thresh_b:
            comp_type = "cross_k"   # Different k, same seed pool — this is normalization
        elif k_a != k_b and rep_a != rep_b and thresh_a == thresh_b:
            comp_type = "cross_k_cross_rep"
        else:
            comp_type = "cross_threshold"
        
        consensus_pairwise_records.append({
            "label_a": label_a,
            "label_b": label_b,
            "k_a": k_a,
            "k_b": k_b,
            "rep_a": rep_a,
            "rep_b": rep_b,
            "thresh_a": thresh_a,
            "thresh_b": thresh_b,
            "comparison_type": comp_type,
            "ARI": round(ari, 4),
            "NMI": round(nmi, 4),
            "n_common": len(common),
            "n_clusters_a": map_a[common].nunique(),
            "n_clusters_b": map_b[common].nunique(),
        })
    
    consensus_pw_df = pd.DataFrame(consensus_pairwise_records)
    consensus_pw_df.to_csv(exp5_dir / "consensus_pairwise_stability.tsv", sep="\t", index=False)
    
    # ── Phase 3: Agglo merge pairwise stability (baseline) ──
    log.info("\n--- Phase 3: Agglo merge baseline stability ---")
    
    agglo_pairwise_records = []
    agglo_labels = sorted(agglo_outputs.keys())
    
    for (label_a, map_a), (label_b, map_b) in itertools.combinations(
        [(l, agglo_outputs[l]) for l in agglo_labels], 2
    ):
        common = map_a.index.intersection(map_b.index)
        if len(common) < 2:
            continue
        
        ari = adjusted_rand_score(map_a[common].values, map_b[common].values)
        nmi = normalized_mutual_info_score(map_a[common].values, map_b[common].values)
        
        agglo_pairwise_records.append({
            "label_a": label_a,
            "label_b": label_b,
            "ARI": round(ari, 4),
            "NMI": round(nmi, 4),
            "n_common": len(common),
            "n_clusters_a": map_a[common].nunique(),
            "n_clusters_b": map_b[common].nunique(),
        })
    
    agglo_pw_df = pd.DataFrame(agglo_pairwise_records)
    agglo_pw_df.to_csv(exp5_dir / "agglo_pairwise_stability.tsv", sep="\t", index=False)
    
    # ── Phase 4: Summary ──
    log.info("\n" + "=" * 60)
    log.info("EXPERIMENT 5: RESULTS SUMMARY")
    log.info("=" * 60)
    
    exp5_summary = {
        "n_replicas_per_k": n_replicas,
        "seeds_per_replica": seeds_per_replica,
        "cluster_range": CLUSTER_RANGE,
        "thresholds": CONSENSUS_THRESHOLDS,
        "consensus_stability": {},
        "agglo_baseline": {},
    }
    
    # Summarize consensus stability per threshold
    for thresh in CONSENSUS_THRESHOLDS:
        t_str = f"t{thresh}"
        t_data = consensus_pw_df[
            (consensus_pw_df["thresh_a"] == t_str) & 
            (consensus_pw_df["thresh_b"] == t_str)
        ]
        
        within_k = t_data[t_data["comparison_type"] == "within_k"]
        cross_k = t_data[t_data["comparison_type"].isin(["cross_k", "cross_k_cross_rep"])]
        
        # Cluster counts at this threshold
        t_outputs = {l: s for l, s in consensus_outputs.items() if f"_t{thresh}" in l}
        cluster_counts = {l: s.nunique() for l, s in t_outputs.items()}
        
        log.info(f"\n  Threshold t={thresh}:")
        log.info(f"    Cluster counts: {cluster_counts}")
        
        within_ari = round(float(within_k["ARI"].mean()), 4) if not within_k.empty else None
        cross_ari = round(float(cross_k["ARI"].mean()), 4) if not cross_k.empty else None
        
        if within_ari is not None:
            log.info(f"    Within-k stability (same k, diff seeds):  ARI={within_ari}")
        if cross_ari is not None:
            log.info(f"    Cross-k stability  (diff k, same thresh): ARI={cross_ari}")
        
        exp5_summary["consensus_stability"][t_str] = {
            "cluster_counts": cluster_counts,
            "within_k_ARI": within_ari,
            "cross_k_ARI": cross_ari,
        }
    
    # Summarize agglo baseline
    if not agglo_pw_df.empty:
        agglo_mean_ari = round(float(agglo_pw_df["ARI"].mean()), 4)
        log.info(f"\n  Agglo merge baseline:")
        log.info(f"    Overall pairwise ARI: {agglo_mean_ari}")
        log.info(f"    n_pairs: {len(agglo_pw_df)}")
        exp5_summary["agglo_baseline"]["overall_ARI"] = agglo_mean_ari
    
    summary["experiments"]["exp5_consensus_clustering"] = exp5_summary


# ─── Main ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="PyClone-VI stability evaluation")
    parser.add_argument("--input", required=True, help="PyClone-VI input TSV")
    parser.add_argument("--annotation-file", required=True, help="Annotated VCF for Scala postprocess")
    parser.add_argument("--sbt-project-dir", required=True, help="SBT project root directory")
    parser.add_argument("--output-dir", default="stability_eval_output")
    parser.add_argument("--patient-id", default="CRUK0001")
    parser.add_argument("--skip-scala", action="store_true", help="Skip Scala postprocessing")
    args = parser.parse_args()

    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    out_root = Path(args.output_dir) / f"{args.patient_id}_{ts}"
    out_root.mkdir(parents=True, exist_ok=True)

    fh = logging.FileHandler(out_root / "run.log")
    fh.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
    log.addHandler(fh)

    log.info("=== PyClone-VI Stability Evaluation ===")
    log.info(f"Patient: {args.patient_id}  Input: {args.input}  Output: {out_root}")

    base_df = pd.read_csv(args.input, sep="\t")
    log.info(
        f"Loaded: {base_df['mutation_id'].nunique()} mutations "
        f"across {base_df['sample_id'].nunique()} samples"
    )

    baseline_input = str(out_root / "baseline_input.tsv")
    base_df.to_csv(baseline_input, sep="\t", index=False)

    summary = {
        "patient_id": args.patient_id,
        "input_file": args.input,
        "n_mutations": int(base_df["mutation_id"].nunique()),
        "n_samples": int(base_df["sample_id"].nunique()),
        "experiments": {},
    }

    all_runs: list[dict] = []

    # ─── Experiment 1: Mutation subsampling ───────────────────────────────────
    # log.info("\n" + "=" * 60)
    # log.info("EXPERIMENT 1: Mutation subsampling stability")
    # log.info("=" * 60)

    # exp1_dir = out_root / "exp1_subsampling"
    # exp1_dir.mkdir(exist_ok=True)
    # exp1_runs = []

    # for seed in SEEDS:
    #     run_name = f"sub{int(SUBSAMPLE_FRACTION * 100)}_seed{seed}"
    #     run_dir = exp1_dir / run_name
    #     run_dir.mkdir(parents=True, exist_ok=True)
    #     perturbed = subsample_input(base_df, SUBSAMPLE_FRACTION, seed)
    #     input_tsv = str(run_dir / "pyclone_input.tsv")
    #     perturbed.to_csv(input_tsv, sep="\t", index=False)
    #     r = execute_run(
    #         run_name=run_name,
    #         run_dir=run_dir,
    #         input_tsv=input_tsv,
    #         annotation_file=args.annotation_file,
    #         sbt_project_dir=args.sbt_project_dir,
    #         skip_scala=args.skip_scala,
    #         seed=seed,
    #     )
    #     if r:
    #         exp1_runs.append(r)

    # summary["experiments"]["exp1_subsampling"] = summarise_run_set(exp1_runs, exp1_dir, "subsampling")
    # all_runs.extend(exp1_runs)

    # ─── Experiment 2: VAF noise injection ───────────────────────────────────
    log.info("\n" + "=" * 60)
    log.info("EXPERIMENT 2: VAF noise injection")
    log.info("=" * 60)

    exp2_dir = out_root / "exp2_vaf_noise"
    exp2_dir.mkdir(exist_ok=True)
    exp2_runs = []

    for noise in VAF_NOISE_LEVELS:
        for seed in SEEDS:
            run_name = f"noise{int(noise * 100)}_seed{seed}"
            run_dir = exp2_dir / run_name
            run_dir.mkdir(parents=True, exist_ok=True)
            noisy = add_vaf_noise(base_df, noise, seed)
            input_tsv = str(run_dir / "pyclone_input.tsv")
            noisy.to_csv(input_tsv, sep="\t", index=False)
            r = execute_run(
                run_name=run_name,
                run_dir=run_dir,
                input_tsv=input_tsv,
                annotation_file=args.annotation_file,
                sbt_project_dir=args.sbt_project_dir,
                skip_scala=args.skip_scala,
                seed=seed,
            )
            if r:
                exp2_runs.append(r)

    # Cross-noise degradation: how much does raw ARI drop from noise0 to noisy
    noise0 = [(r["run_name"], r["raw_map"]) for r in exp2_runs if r["run_name"].startswith("noise0_")]
    noisy_runs = [(r["run_name"], r["raw_map"]) for r in exp2_runs if not r["run_name"].startswith("noise0_")]
    if noise0 and noisy_runs:
        cross = compute_pairwise_metrics(noise0 + noisy_runs)
        cross_only = cross[
            cross["run_a"].str.startswith("noise0_") != cross["run_b"].str.startswith("noise0_")
        ]
        cross_only.to_csv(exp2_dir / "cross_noise_degradation_raw.tsv", sep="\t", index=False)
        log.info(f"\n  Cross-noise ARI raw (noise0 vs noisy): mean={cross_only['ARI'].mean():.4f}")

        if not args.skip_scala:
            noise0_nm = [
                (r["run_name"], r["non_merged_map"]) for r in exp2_runs
                if r["run_name"].startswith("noise0_") and r["non_merged_map"] is not None
            ]
            noisy_nm = [
                (r["run_name"], r["non_merged_map"]) for r in exp2_runs
                if not r["run_name"].startswith("noise0_") and r["non_merged_map"] is not None
            ]
            if noise0_nm and noisy_nm:
                cross_nm = compute_pairwise_metrics(noise0_nm + noisy_nm)
                cross_nm_only = cross_nm[
                    cross_nm["run_a"].str.startswith("noise0_") != cross_nm["run_b"].str.startswith("noise0_")
                ]
                cross_nm_only.to_csv(exp2_dir / "cross_noise_degradation_non_merged.tsv", sep="\t", index=False)
                log.info(f"  Cross-noise ARI non-merged (noise0 vs noisy): mean={cross_nm_only['ARI'].mean():.4f}")

    summary["experiments"]["exp2_vaf_noise"] = summarise_run_set(exp2_runs, exp2_dir, "vaf_noise")
    all_runs.extend(exp2_runs)

    # ─── Experiment 3: num-clusters sensitivity ───────────────────────────────
    # log.info("\n" + "=" * 60)
    # log.info("EXPERIMENT 3: num-clusters parameter sensitivity")
    # log.info("=" * 60)

    # exp3_dir = out_root / "exp3_cluster_sensitivity"
    # exp3_dir.mkdir(exist_ok=True)
    # exp3_runs = []

    # for k in CLUSTER_RANGE:
    #     for seed in SEEDS:
    #         run_name = f"k{k}_seed{seed}"
    #         run_dir = exp3_dir / run_name
    #         r = execute_run(
    #             run_name=run_name,
    #             run_dir=run_dir,
    #             input_tsv=baseline_input,
    #             annotation_file=args.annotation_file,
    #             sbt_project_dir=args.sbt_project_dir,
    #             skip_scala=args.skip_scala,
    #             seed=seed,
    #             num_clusters=k,
    #         )
    #         if r:
    #             exp3_runs.append(r)

    # exp3_summary = summarise_run_set(exp3_runs, exp3_dir, "cluster_sensitivity")
    # exp3_summary["cluster_range"] = CLUSTER_RANGE
    # summary["experiments"]["exp3_cluster_sensitivity"] = exp3_summary
    # all_runs.extend(exp3_runs)

    # # ─── Experiment 4: global consensus ───────────────────────────────────────
    # exp4_dir = out_root / "exp4_merge_consensus"
    # exp4_dir.mkdir(exist_ok=True)
    # if not args.skip_scala:
    #     run_exp4_consensus(all_runs, exp4_dir, summary)
    # else:
    #     log.info("\n  Skipping exp4 (--skip-scala active)")

    # ─── Experiment 5: Co-clustering consensus ────────────────────────────────
    exp5_dir = out_root / "exp5_consensus_clustering"
    exp5_dir.mkdir(exist_ok=True)
    run_exp5_consensus(
        base_df=base_df,
        baseline_input=baseline_input,
        annotation_file=args.annotation_file,
        sbt_project_dir=args.sbt_project_dir,
        exp5_dir=exp5_dir,
        summary=summary,
        skip_scala=args.skip_scala,
    )

    # ─── Global merge trigger log ─────────────────────────────────────────────
    if not args.skip_scala:
        merge_log = pd.DataFrame([{
            "run": r["run_name"],
            "merge_triggered": r["merge_triggered"],
            "raw_n_clusters": r["raw_map"].nunique(),
            "non_merged_n_clusters": (
                r["non_merged_map"].nunique() if r["non_merged_map"] is not None else None
            ),
            "merged_n_clusters": (
                r["merged_map"].nunique() if r["merged_map"] is not None else None
            ),
        } for r in all_runs])
        merge_log.to_csv(out_root / "merge_trigger_log.tsv", sep="\t", index=False)
        total_merge_rate = float(merge_log["merge_triggered"].mean())
        log.info(f"\n  Overall merge trigger rate across all runs: {total_merge_rate:.0%}")
        summary["overall_merge_rate"] = round(total_merge_rate, 4)

    # ─── Final summary ────────────────────────────────────────────────────────
    log.info("\n" + "=" * 60)
    log.info("EXPERIMENT SUMMARY")
    log.info("=" * 60)
    for exp_name, exp_data in summary["experiments"].items():
        log.info(f"\n  [{exp_name}]")
        for k, v in exp_data.items():
            log.info(f"    {k}: {v}")

    write_summary(str(out_root), summary)
    log.info(f"\nAll outputs written to: {out_root}")


if __name__ == "__main__":
    main()
