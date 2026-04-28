#!/usr/bin/env python3
"""
gene_compare.py
-----------------------------
Crawls a stability_eval_output/ directory, evaluates every
pyclone_postprocessed_*.tsv file against the ground-truth gene
assignment, and produces:

  1. Per-file accuracy score (0-100%)
  2. Merged vs non-merged comparison tables per experiment run
  3. Summary TSV with all results
  4. Optional verbose per-cluster report for a single file
  5. Cluster-vector distance stability analysis

Accuracy definition
-------------------
For each GT cluster C_gt, we find the PyClone cluster that contains
the most GT genes of C_gt (greedy best-match). We count how many of
the expected genes were actually found in that best-match cluster.
Overall accuracy = total_found / TOTAL_GT_GENES * 100.

Cluster-vector distance (--stability)
--------------------------------------
Each PyClone cluster is represented as a vector of length N_samples,
where each element is the mean cellular prevalence (CP) of that
cluster in that sample.  For each pair of run_dirs passed via
--experiments that share the same (exp, condition), we:

  1. Build a cluster matrix (n_clusters x n_samples) for each file.
  2. Find the optimal 1-to-1 cluster mapping between the two matrices
     using the Hungarian algorithm (minimising total L2 distance).
  3. For unmatched clusters (when the two matrices have different
     numbers of rows), add the L2 norm of the unmatched vector itself
     (i.e. distance to the zero vector).
  4. Normalise by max(n_clusters_A, n_clusters_B).

We do this for both the merged pair and the non-merged pair of every
matched condition.  If d(merged) < d(non-merged) we say merging
stabilised the result.

Directory layout expected
--------------------------
  {root}/
    {run_dir}/           e.g. CRUK0001_20260422_203943
      {exp}/             e.g. exp1_subsampling
        {condition}/     e.g. sub100_seed123
          pyclone_postprocessed_non-merged.tsv
          pyclone_postprocessed_merged.tsv   (optional)

Usage
-----
# Compare two specific run directories across all shared experiments:
    python gene_compare.py \\
        --root stability_eval_output/ \\
        --output results.tsv \\
        --experiments CRUK0001_20260422_203943 CRUK0001_20260422_195851

# Also run stability analysis between those two runs:
    python gene_compare.py \\
        --root stability_eval_output/ \\
        --output results.tsv \\
        --stability \\
        --stability-output stability_distances.tsv \\
        --experiments CRUK0001_20260422_203943 CRUK0001_20260422_195851

# Scan entire tree (no --experiments filter):
    python gene_compare.py \\
        --root stability_eval_output/ \\
        --output results.tsv

# Verbose per-cluster report for one file:
    python gene_compare.py \\
        --root stability_eval_output/ \\
        --verbose path/to/pyclone_postprocessed_merged.tsv

# Legacy single-file mode:
    python gene_compare.py postprocess_output.tsv
"""

import argparse
import sys
from collections import defaultdict
from pathlib import Path

try:
    import pandas as pd
except ImportError:
    sys.exit("pandas is required: pip install pandas")

try:
    import numpy as np
except ImportError:
    sys.exit("numpy is required: pip install numpy")

try:
    from scipy.optimize import linear_sum_assignment
except ImportError:
    sys.exit("scipy is required: pip install scipy")


# ---------------------------------------------------------------------------
# Ground truth: (gene, expected_gt_cluster, cytoband, mut_type)
# ---------------------------------------------------------------------------

GROUND_TRUTH1 = [
    ("CDKN2C",    1, "1p32.3",   "SNV"),
    ("CDH1",      1, "18q22.1",  "SNV"),
    ("NF1",       1, "17q11.2",  "SNV"),
    ("ARHGAP36",  2, "19q13.32", "SNV"),
    ("WRN",       3, "8p12",     "SNV"),
    ("MGA",       3, "15q15.1",  "SNV"),
    ("TP53",      3, "17p13.1",  "SNV"),
    ("MGA",       4, "15q15.1",  "SNV"),
    ("PASK",      5, "2q37.3",   "SNV"),
]

GROUND_TRUTH4 = [
    ("NOTCH1",  1, "9q34.3",  "SNV"),
    ("SMAD4",   1, "18q21.2", "SNV"),
    ("EGFR",    2, "7p11.2",  "SNV"),
    ("TP53",    2, "17p13.1", "SNV"),
]

GROUND_TRUTH = GROUND_TRUTH4


# GT cluster -> set of expected genes (uppercase)
GT_BY_CLUSTER: dict = defaultdict(set)
for gene, gt_cl, *_ in GROUND_TRUTH:
    GT_BY_CLUSTER[gt_cl].add(gene.upper())

# Gene -> list of GT clusters it belongs to
GT_BY_GENE: dict = defaultdict(list)
for gene, gt_cl, *_ in GROUND_TRUTH:
    GT_BY_GENE[gene.upper()].append(gt_cl)

GT_GENES: set = {g.upper() for g, *_ in GROUND_TRUTH}
TOTAL_GT_GENES = len(GROUND_TRUTH)
N_GT_CLUSTERS = len(GT_BY_CLUSTER)


# ---------------------------------------------------------------------------
# Core accuracy computation
# ---------------------------------------------------------------------------

def compute_accuracy(df: pd.DataFrame, min_prob: float = 0.0) -> dict:
    """
    Compute gene-level recall against GT for one postprocessed TSV dataframe.
    Returns accuracy dict. On error returns {"error": message}.
    """
    if "gene_name" not in df.columns or "cluster_id" not in df.columns:
        return {"error": "missing required columns (gene_name, cluster_id)"}

    if "cluster_assignment_prob" in df.columns and min_prob > 0:
        df = df[df["cluster_assignment_prob"] >= min_prob].copy()
    else:
        df = df.copy()

    df["gene_upper"] = df["gene_name"].str.upper().str.strip()

    # PyClone cluster -> set of driver genes found in it
    pyclone_genes: dict = defaultdict(set)
    for cl, grp in df.groupby("cluster_id"):
        hits = {g for g in grp["gene_upper"].dropna() if g in GT_GENES}
        pyclone_genes[int(cl)] = hits

    total_found = 0
    gt_cluster_results = {}

    for gt_cl, expected in GT_BY_CLUSTER.items():
        candidate_scores: dict = defaultdict(int)
        for gene in expected:
            for pc_cl, pc_genes in pyclone_genes.items():
                if gene in pc_genes:
                    candidate_scores[pc_cl] += 1

        if candidate_scores:
            best_pc_cl = max(candidate_scores, key=lambda k: candidate_scores[k])
            found = candidate_scores[best_pc_cl]
            found_genes = expected & pyclone_genes[best_pc_cl]
            missing_genes = expected - pyclone_genes[best_pc_cl]
        else:
            best_pc_cl = None
            found = 0
            found_genes = set()
            missing_genes = set(expected)

        total_found += found
        gt_cluster_results[gt_cl] = {
            "expected": sorted(expected),
            "n_expected": len(expected),
            "best_pyclone_cluster": best_pc_cl,
            "n_found": found,
            "found_genes": sorted(found_genes),
            "missing_genes": sorted(missing_genes),
            "recall_pct": round(found / len(expected) * 100, 1) if expected else 0.0,
        }

    overall_accuracy = round(total_found / TOTAL_GT_GENES * 100, 2)

    return {
        "overall_accuracy_pct": overall_accuracy,
        "total_gt_genes": TOTAL_GT_GENES,
        "total_found": total_found,
        "n_pyclone_clusters": df["cluster_id"].nunique(),
        "gt_cluster_results": gt_cluster_results,
    }


# ---------------------------------------------------------------------------
# File loading
# ---------------------------------------------------------------------------

def load_tsv(path: str):
    try:
        return pd.read_csv(path, sep="\t")
    except Exception as e:
        print(f"  [WARN] Could not load {path}: {e}", file=sys.stderr)
        return None


# ---------------------------------------------------------------------------
# Tree crawling
# ---------------------------------------------------------------------------

def find_postprocessed_files(root: str) -> list:
    """
    Walk the tree and collect all pyclone_postprocessed_*.tsv files.

    Expected layout:
        {root}/{run_dir}/{exp}/{condition}/pyclone_postprocessed_*.tsv

    where run_dir starts with "CRUK".
    """
    results = []
    root_path = Path(root)

    for tsv_path in sorted(root_path.rglob("pyclone_postprocessed_*.tsv")):
        parts = tsv_path.parts
        run_dir = None
        exp_dir = None
        cruk_idx = None

        for i, p in enumerate(parts):
            if p.startswith("CRUK"):
                run_dir = p
                cruk_idx = i
                if i + 1 < len(parts):
                    exp_dir = parts[i + 1]
                break

        fname = tsv_path.stem
        if "non-merged" in fname or "non_merged" in fname:
            variant = "non-merged"
        elif "merged" in fname:
            variant = "merged"
        else:
            variant = "unknown"

        # condition is the directory immediately containing the TSV file,
        # which sits at depth cruk_idx + 3:
        #   parts[cruk_idx]     = run_dir
        #   parts[cruk_idx + 1] = exp
        #   parts[cruk_idx + 2] = condition
        #   parts[cruk_idx + 3] = filename
        if cruk_idx is not None and cruk_idx + 2 < len(parts) - 1:
            condition = parts[cruk_idx + 2]
        else:
            condition = tsv_path.parent.name

        results.append({
            "run_dir":   run_dir,
            "exp":       exp_dir,
            "condition": condition,
            "variant":   variant,
            "path":      str(tsv_path),
        })

    return results


# ---------------------------------------------------------------------------
# Verbose per-cluster report
# ---------------------------------------------------------------------------

def print_verbose_report(path: str, min_prob: float = 0.0, outfile=sys.stdout):
    df = load_tsv(path)
    if df is None:
        return

    if "cluster_assignment_prob" in df.columns and min_prob > 0:
        df = df[df["cluster_assignment_prob"] >= min_prob].copy()
    else:
        df = df.copy()

    df["gene_upper"] = df["gene_name"].str.upper().str.strip()

    sep = "=" * 72
    print(sep, file=outfile)
    print(f"  Verbose Report: {path}", file=outfile)
    print(sep, file=outfile)

    pyclone_genes: dict = defaultdict(set)
    n_in_cluster: dict = defaultdict(int)
    for cl, grp in df.groupby("cluster_id"):
        n_in_cluster[int(cl)] = len(grp["gene_upper"].dropna().unique())
        pyclone_genes[int(cl)] = {g for g in grp["gene_upper"].dropna() if g in GT_GENES}

    for pc_cl in sorted(pyclone_genes.keys()):
        driver_hits = sorted(pyclone_genes[pc_cl])
        print(f"\n──── PyClone Cluster {pc_cl}  ({n_in_cluster[pc_cl]} unique genes) ────",
              file=outfile)
        if not driver_hits:
            print("  No GT driver genes found.", file=outfile)
            continue
        print(f"  Driver genes found: {', '.join(driver_hits)}", file=outfile)

        gt_votes: dict = defaultdict(list)
        for gene in driver_hits:
            for gt_cl in GT_BY_GENE[gene]:
                gt_votes[gt_cl].append(gene)

        for gt_cl, genes in sorted(gt_votes.items()):
            expected = GT_BY_CLUSTER[gt_cl]
            pct = len(genes) / len(expected) * 100
            print(f"    -> GT cluster {gt_cl}: {', '.join(sorted(genes))} "
                  f"[{len(genes)}/{len(expected)} = {pct:.0f}%]", file=outfile)

    result = compute_accuracy(df)
    print(f"\n  Overall accuracy: {result['overall_accuracy_pct']:.1f}%  "
          f"({result['total_found']}/{result['total_gt_genes']} GT gene-slots matched)",
          file=outfile)
    print("\n  Per-GT-cluster recall:", file=outfile)
    for gt_cl, r in sorted(result["gt_cluster_results"].items()):
        if r["n_found"] == r["n_expected"]:
            status = "FULL"
        elif r["n_found"] > 0:
            status = "PART"
        else:
            status = "MISS"
        print(f"    GT{gt_cl} [{status}] {r['n_found']}/{r['n_expected']} ({r['recall_pct']}%)"
              f"  best PyClone cluster: {r['best_pyclone_cluster']}", file=outfile)
        if r["missing_genes"]:
            print(f"           missing: {', '.join(r['missing_genes'])}", file=outfile)
    print(file=outfile)


# ===========================================================================
# Cluster-vector distance stability analysis
# ===========================================================================

class ClusterStabilityAnalyzer:
    """
    Compares two PyClone result matrices (clusters x samples, values = mean CP)
    using Hungarian-matched L2 distances.  Unmatched clusters are measured
    against the zero vector.

    When --experiments is used, pairing is:
        same (exp, condition), different run_dir
    When no filter is used (whole-tree mode), pairing is:
        same (run_dir, condition), different exp
    """

    SAMPLE_COL = "sample_id"
    CLUSTER_COL = "cluster_id"
    CP_COL = "cp"
    CP_MEAN_COL = "cellular_prevalence_std"

    @staticmethod
    def build_cluster_matrix(df: pd.DataFrame) -> tuple:
        """
        Build a (n_clusters x n_samples) matrix of mean cellular prevalence.

        Returns
        -------
        matrix      : np.ndarray  shape (n_clusters, n_samples)
        cluster_ids : list of cluster id values (row index)
        sample_ids  : list of sample id values  (col index)
        """
        if ClusterStabilityAnalyzer.SAMPLE_COL not in df.columns:
            raise ValueError(
                f"Column '{ClusterStabilityAnalyzer.SAMPLE_COL}' not found. "
                "Set ClusterStabilityAnalyzer.SAMPLE_COL to match your schema."
            )
        if ClusterStabilityAnalyzer.CP_COL not in df.columns:
            raise ValueError(
                f"Column '{ClusterStabilityAnalyzer.CP_COL}' not found. "
                "Set ClusterStabilityAnalyzer.CP_COL to match your schema."
            )

        pivot = (
            df.groupby([ClusterStabilityAnalyzer.CLUSTER_COL,
                        ClusterStabilityAnalyzer.SAMPLE_COL])[ClusterStabilityAnalyzer.CP_COL]
            .mean()
            .unstack(fill_value=0.0)
        )
        return pivot.values, list(pivot.index), list(pivot.columns)

    @staticmethod
    def hungarian_distance(
        mat_a: np.ndarray,
        mat_b: np.ndarray,
        sample_cols_a: list,
        sample_cols_b: list,
    ) -> dict:
        """
        Compute the normalised L2 distance between two cluster matrices.
        """
        shared = sorted(set(sample_cols_a) & set(sample_cols_b))
        if not shared:
            return {
                "total_distance": float("nan"),
                "norm_distance":  float("nan"),
                "error": "no shared samples between the two files",
            }

        idx_a = [sample_cols_a.index(s) for s in shared]
        idx_b = [sample_cols_b.index(s) for s in shared]
        A = mat_a[:, idx_a]
        B = mat_b[:, idx_b]

        n_a, n_b = A.shape[0], B.shape[0]
        n_max = max(n_a, n_b)

        cost = np.zeros((n_a, n_b))
        for i in range(n_a):
            for j in range(n_b):
                cost[i, j] = float(np.linalg.norm(A[i] - B[j]))

        row_ind, col_ind = linear_sum_assignment(cost)

        matched_pairs = []
        total_distance = 0.0
        matched_a = set()
        matched_b = set()

        for r, c in zip(row_ind, col_ind):
            d = float(cost[r, c])
            matched_pairs.append((int(r), int(c), d))
            total_distance += d
            matched_a.add(int(r))
            matched_b.add(int(c))

        unmatched_a = [i for i in range(n_a) if i not in matched_a]
        unmatched_b = [j for j in range(n_b) if j not in matched_b]

        for i in unmatched_a:
            total_distance += float(np.linalg.norm(A[i]))
        for j in unmatched_b:
            total_distance += float(np.linalg.norm(B[j]))

        norm_distance = total_distance / n_max if n_max > 0 else 0.0

        return {
            "total_distance":   round(total_distance, 6),
            "norm_distance":    round(norm_distance, 6),
            "matched_pairs":    matched_pairs,
            "unmatched_a":      unmatched_a,
            "unmatched_b":      unmatched_b,
            "n_samples_shared": len(shared),
            "n_clusters_a":     n_a,
            "n_clusters_b":     n_b,
        }

    @classmethod
    def analyze(cls, files_meta: list, all_dfs: dict,
                experiments: list = None, condition_stability: str = None) -> list:
        """
        Compute cluster-vector distances between paired files.

        When experiments (a list of two run_dir names) is provided:
            Pair on same (exp, condition), different run_dir.
            This compares two pipeline runs against each other across
            all shared experiment/condition combinations.

        When condition_stability (a single run_dir) is provided:
            Pair on same (run_dir, exp, seed), different condition.
            This compares different conditions (e.g., k10 vs k12 vs k15)
            within the same run for the same seed.

        When experiments is None and condition_stability is None (whole-tree mode):
            Pair on same (run_dir, condition), different exp.
            Original behaviour.

        Parameters
        ----------
        files_meta          : list of dicts from find_postprocessed_files()
        all_dfs             : dict mapping path -> pd.DataFrame
        experiments         : list of two run_dir strings, or None
        condition_stability : single run_dir string for cross-condition mode, or None

        Returns
        -------
        list of result dicts, one per matched pair x variant
        """
        results = []

        if condition_stability:
            # ------------------------------------------------------------------
            # Cross-condition mode: same (run_dir, exp, seed), different condition
            # ------------------------------------------------------------------
            return cls._analyze_cross_condition(
                files_meta, all_dfs, condition_stability
            )
        elif experiments and len(experiments) == 2:
            # ------------------------------------------------------------------
            # Cross-run mode: same (exp, condition), different run_dir
            # ------------------------------------------------------------------
            run_a, run_b = experiments[0], experiments[1]

            # Index: (run_dir, exp, condition, variant) -> meta
            index = {}
            for m in files_meta:
                key = (m["run_dir"], m["exp"], m["condition"], m["variant"])
                index[key] = m

            # All (exp, condition) combos present in both run_dirs
            combos_a = {(m["exp"], m["condition"])
                        for m in files_meta if m["run_dir"] == run_a}
            combos_b = {(m["exp"], m["condition"])
                        for m in files_meta if m["run_dir"] == run_b}
            shared_combos = sorted(combos_a & combos_b)

            for exp, condition in shared_combos:
                for variant in ("merged", "non-merged"):
                    key_a = (run_a, exp, condition, variant)
                    key_b = (run_b, exp, condition, variant)
                    if key_a not in index or key_b not in index:
                        continue

                    meta_a = index[key_a]
                    meta_b = index[key_b]
                    df_a = all_dfs.get(meta_a["path"])
                    df_b = all_dfs.get(meta_b["path"])
                    if df_a is None or df_b is None:
                        continue

                    try:
                        mat_a, cl_a, samp_a = cls.build_cluster_matrix(df_a)
                        mat_b, cl_b, samp_b = cls.build_cluster_matrix(df_b)
                        dist = cls.hungarian_distance(mat_a, mat_b, samp_a, samp_b)
                    except Exception as e:
                        dist = {"error": str(e),
                                "total_distance": float("nan"),
                                "norm_distance":  float("nan")}

                    results.append({
                        "run_dir_a":        run_a,
                        "run_dir_b":        run_b,
                        "exp":              exp,
                        "condition":        condition,
                        "variant":          variant,
                        "path_a":           meta_a["path"],
                        "path_b":           meta_b["path"],
                        "total_distance":   dist.get("total_distance", float("nan")),
                        "norm_distance":    dist.get("norm_distance",  float("nan")),
                        "n_clusters_a":     dist.get("n_clusters_a",  None),
                        "n_clusters_b":     dist.get("n_clusters_b",  None),
                        "n_samples_shared": dist.get("n_samples_shared", None),
                        "error":            dist.get("error", None),
                    })

        else:
            # ------------------------------------------------------------------
            # Whole-tree mode (original): same (run_dir, condition), diff exp
            # ------------------------------------------------------------------
            index = {}
            for m in files_meta:
                key = (m["run_dir"], m["condition"], m["variant"], m["exp"])
                index[key] = m

            groups = set()
            for m in files_meta:
                groups.add((m["run_dir"], m["condition"]))

            for run_dir, condition in sorted(groups):
                exps = sorted({
                    m["exp"] for m in files_meta
                    if m["run_dir"] == run_dir and m["condition"] == condition
                })
                if len(exps) < 2:
                    continue

                for i, exp_a in enumerate(exps):
                    for exp_b in exps[i + 1:]:
                        for variant in ("merged", "non-merged"):
                            key_a = (run_dir, condition, variant, exp_a)
                            key_b = (run_dir, condition, variant, exp_b)
                            if key_a not in index or key_b not in index:
                                continue

                            meta_a = index[key_a]
                            meta_b = index[key_b]
                            df_a = all_dfs.get(meta_a["path"])
                            df_b = all_dfs.get(meta_b["path"])
                            if df_a is None or df_b is None:
                                continue

                            try:
                                mat_a, cl_a, samp_a = cls.build_cluster_matrix(df_a)
                                mat_b, cl_b, samp_b = cls.build_cluster_matrix(df_b)
                                dist = cls.hungarian_distance(mat_a, mat_b, samp_a, samp_b)
                            except Exception as e:
                                dist = {"error": str(e),
                                        "total_distance": float("nan"),
                                        "norm_distance":  float("nan")}

                            results.append({
                                "run_dir":          run_dir,
                                "condition":        condition,
                                "exp_a":            exp_a,
                                "exp_b":            exp_b,
                                "variant":          variant,
                                "path_a":           meta_a["path"],
                                "path_b":           meta_b["path"],
                                "total_distance":   dist.get("total_distance", float("nan")),
                                "norm_distance":    dist.get("norm_distance",  float("nan")),
                                "n_clusters_a":     dist.get("n_clusters_a",  None),
                                "n_clusters_b":     dist.get("n_clusters_b",  None),
                                "n_samples_shared": dist.get("n_samples_shared", None),
                                "error":            dist.get("error", None),
                            })

        return results

    @classmethod
    def _analyze_cross_condition(cls, files_meta: list, all_dfs: dict,
                                  run_dir: str) -> list:
        """
        Cross-condition stability: compare different conditions
        (e.g., k10 vs k12 vs k15) within the same run for the same seed.

        Pairs on: same (run_dir, exp, seed), different condition
        """
        import re

        results = []

        # Filter to the specified run_dir
        run_files = [m for m in files_meta if m["run_dir"] == run_dir]
        if not run_files:
            return results

        # Extract seed from condition (e.g., "k10_seed123" -> seed=123)
        def extract_seed(condition):
            match = re.search(r"seed(\d+)", condition)
            return int(match.group(1)) if match else None

        # Extract condition prefix (e.g., "k10_seed123" -> "k10")
        def extract_condition_prefix(condition):
            match = re.search(r"^([^_]+)", condition)
            return match.group(1) if match else condition

        # Index: (exp, condition_prefix, seed, variant) -> meta
        index = {}
        for m in run_files:
            seed = extract_seed(m["condition"])
            if seed is None:
                continue
            cond_prefix = extract_condition_prefix(m["condition"])
            key = (m["exp"], cond_prefix, seed, m["variant"])
            index[key] = m

        # Group by (exp, seed)
        groups = {}
        for (exp, cond_prefix, seed, variant), meta in index.items():
            group_key = (exp, seed)
            if group_key not in groups:
                groups[group_key] = set()
            groups[group_key].add(cond_prefix)

        # For each (exp, seed) group with 2+ conditions, pair all conditions
        for (exp, seed), conditions in sorted(groups.items()):
            if len(conditions) < 2:
                continue

            cond_list = sorted(conditions)
            for i, cond_a in enumerate(cond_list):
                for cond_b in cond_list[i + 1:]:
                    for variant in ("merged", "non-merged"):
                        key_a = (exp, cond_a, seed, variant)
                        key_b = (exp, cond_b, seed, variant)
                        if key_a not in index or key_b not in index:
                            continue

                        meta_a = index[key_a]
                        meta_b = index[key_b]
                        df_a = all_dfs.get(meta_a["path"])
                        df_b = all_dfs.get(meta_b["path"])
                        if df_a is None or df_b is None:
                            continue

                        try:
                            mat_a, cl_a, samp_a = cls.build_cluster_matrix(df_a)
                            mat_b, cl_b, samp_b = cls.build_cluster_matrix(df_b)
                            dist = cls.hungarian_distance(mat_a, mat_b, samp_a, samp_b)
                        except Exception as e:
                            dist = {"error": str(e),
                                    "total_distance": float("nan"),
                                    "norm_distance":  float("nan")}

                        results.append({
                            "run_dir":          run_dir,
                            "exp":              exp,
                            "condition_a":      cond_a,
                            "condition_b":      cond_b,
                            "seed":             seed,
                            "variant":          variant,
                            "path_a":           meta_a["path"],
                            "path_b":           meta_b["path"],
                            "total_distance":   dist.get("total_distance", float("nan")),
                            "norm_distance":    dist.get("norm_distance",  float("nan")),
                            "n_clusters_a":     dist.get("n_clusters_a",  None),
                            "n_clusters_b":     dist.get("n_clusters_b",  None),
                            "n_samples_shared": dist.get("n_samples_shared", None),
                            "error":            dist.get("error", None),
                        })

        return results

    @staticmethod
    def print_stability_report(results: list, experiments: list = None,
                               condition_stability: str = None, outfile=sys.stdout):
        """
        Print a human-readable stability report.
        Handles cross-run mode, cross-condition mode, and whole-tree mode.
        """
        if not results:
            print("No paired comparisons found for stability analysis.", file=outfile)
            return

        df = pd.DataFrame(results)
        df = df[df["error"].isna()].copy()

        if df.empty:
            print("All paired comparisons had errors — nothing to report.", file=outfile)
            return

        cross_run_mode = experiments is not None and len(experiments) == 2
        cross_cond_mode = condition_stability is not None

        sep = "=" * 80
        print(f"\n{sep}", file=outfile)
        print("  CLUSTER-VECTOR DISTANCE STABILITY REPORT", file=outfile)
        if cross_run_mode:
            print(f"  Comparing run_dirs:", file=outfile)
            print(f"    A: {experiments[0]}", file=outfile)
            print(f"    B: {experiments[1]}", file=outfile)
        elif cross_cond_mode:
            print(f"  Comparing conditions within run:", file=outfile)
            print(f"    Run: {condition_stability}", file=outfile)
        print("  (Lower distance = more similar results)", file=outfile)
        print(sep, file=outfile)

        # Overall summary by variant
        summary = (
            df.groupby("variant")["norm_distance"]
            .agg(["mean", "std", "min", "max", "count"])
            .round(4)
        )
        print("\n  Mean normalised L2 distance by variant:", file=outfile)
        print(f"  {'Variant':<15} {'Mean':>8} {'Std':>8} {'Min':>8} {'Max':>8} {'N pairs':>8}",
              file=outfile)
        print("  " + "-" * 60, file=outfile)
        for variant, row in summary.iterrows():
            print(f"  {variant:<15} {row['mean']:>8.4f} {row['std']:>8.4f} "
                  f"{row['min']:>8.4f} {row['max']:>8.4f} {int(row['count']):>8}",
                  file=outfile)

        # Paired delta
        if cross_run_mode:
            pivot_idx = ["exp", "condition"]
        elif cross_cond_mode:
            pivot_idx = ["exp", "condition_a", "condition_b"]
        else:
            pivot_idx = ["run_dir", "condition", "exp_a", "exp_b"]

        pivot = df.pivot_table(
            index=pivot_idx,
            columns="variant",
            values="norm_distance",
        ).dropna(subset=["merged", "non-merged"], how="any")

        if pivot.empty or "merged" not in pivot.columns or "non-merged" not in pivot.columns:
            print("\n  No matched merged/non-merged pairs for delta.", file=outfile)
        else:
            pivot = pivot.copy()
            pivot["delta"] = pivot["merged"] - pivot["non-merged"]
            n = len(pivot)
            n_better = (pivot["delta"] < 0).sum()
            n_worse  = (pivot["delta"] > 0).sum()
            n_equal  = (pivot["delta"] == 0).sum()
            mean_d   = pivot["delta"].mean()

            print(f"\n  Paired delta (merged - non-merged normalised distance):", file=outfile)
            print(f"  Negative delta = merging REDUCED inter-run distance (= more stable)",
                  file=outfile)
            print(f"\n  Total paired comparisons : {n}", file=outfile)
            print(f"  Merging MORE stable      : {n_better}  ({100*n_better/n:.1f}%)",
                  file=outfile)
            print(f"  Merging LESS stable      : {n_worse}  ({100*n_worse/n:.1f}%)",
                  file=outfile)
            print(f"  Equal                    : {n_equal}  ({100*n_equal/n:.1f}%)",
                  file=outfile)
            print(f"  Mean delta               : {mean_d:+.4f}", file=outfile)

            verdict = (
                "SUPPORTS stabilisation hypothesis (merged clusters closer across runs)"
                if mean_d < 0 else
                "DOES NOT support stabilisation (merging did not reduce distance)"
            )
            print(f"\n  Verdict: {verdict}", file=outfile)

            # Per-experiment breakdown
            if cross_run_mode:
                pivot_with_exp = pivot.copy()
                pivot_with_exp["exp_name"] = [idx[0] for idx in pivot_with_exp.index]
            elif cross_cond_mode:
                pivot_with_exp = pivot.copy()
                pivot_with_exp["exp_name"] = [idx[0] for idx in pivot_with_exp.index]
            else:
                pivot_with_exp = pivot.copy()
                pivot_with_exp["exp_name"] = [f"{idx[2]} vs {idx[3]}" for idx in pivot_with_exp.index]

            print(f"\n{sep}", file=outfile)
            print("  PER-EXPERIMENT BREAKDOWN  (mean normalised L2 distance per experiment)", file=outfile)
            print(sep, file=outfile)

            for exp_name, grp in pivot_with_exp.groupby("exp_name"):
                n_conds = len(grp)
                m_mean  = grp["merged"].mean()
                nm_mean = grp["non-merged"].mean()
                d_mean  = grp["delta"].mean()
                m_std   = grp["merged"].std() if n_conds > 1 else 0.0
                nm_std  = grp["non-merged"].std() if n_conds > 1 else 0.0
                d_std   = grp["delta"].std() if n_conds > 1 else 0.0
                n_stab  = (grp["delta"] < 0).sum()
                n_unstab= (grp["delta"] > 0).sum()
                n_eq    = (grp["delta"] == 0).sum()
                exp_verdict = "stable" if d_mean < 0 else ("unstable" if d_mean > 0 else "equal")

                print(f"\n  Experiment: {exp_name}  ({n_conds} conditions)", file=outfile)
                print(f"    {'Metric':<20} {'Merged':>10} {'Non-merged':>12} {'Delta':>10}", file=outfile)
                print(f"    {'-'*54}", file=outfile)
                print(f"    {'Mean distance':<20} {m_mean:>10.4f} {nm_mean:>12.4f} {d_mean:>+10.4f}", file=outfile)
                print(f"    {'Std deviation':<20} {m_std:>10.4f} {nm_std:>12.4f} {d_std:>+10.4f}", file=outfile)
                print(f"    Merging more stable: {n_stab}  |  less stable: {n_unstab}  |  equal: {n_eq}", file=outfile)
                print(f"    Verdict: {exp_verdict}", file=outfile)

            # Per-pair breakdown
            print(f"\n{sep}", file=outfile)
            print("  PER-PAIR BREAKDOWN", file=outfile)
            print(sep, file=outfile)

            if cross_run_mode:
                hdr = (f"  {'Experiment':<30} {'Condition':<25} "
                       f"{'Merged':>10} {'Non-m':>10} {'Delta':>10} {'Verdict'}")
                print(hdr, file=outfile)
                print("  " + "-" * (len(hdr) + 4), file=outfile)
                for idx_val, row in pivot.iterrows():
                    exp_v, cond = idx_val
                    m  = row.get("merged",     float("nan"))
                    nm = row.get("non-merged", float("nan"))
                    d  = row.get("delta",      float("nan"))
                    v  = "stable" if d < 0 else ("unstable" if d > 0 else "equal")
                    print(f"  {exp_v:<30} {cond:<25} "
                          f"{m:>10.4f} {nm:>10.4f} {d:>+10.4f}  {v}", file=outfile)
            elif cross_cond_mode:
                hdr = (f"  {'Experiment':<30} {'Condition A':<15} {'Condition B':<15} "
                       f"{'Merged':>10} {'Non-m':>10} {'Delta':>10} {'Verdict'}")
                print(hdr, file=outfile)
                print("  " + "-" * (len(hdr) + 4), file=outfile)
                for idx_val, row in pivot.iterrows():
                    exp_v, cond_a, cond_b = idx_val
                    m  = row.get("merged",     float("nan"))
                    nm = row.get("non-merged", float("nan"))
                    d  = row.get("delta",      float("nan"))
                    v  = "stable" if d < 0 else ("unstable" if d > 0 else "equal")
                    print(f"  {exp_v:<30} {cond_a:<15} {cond_b:<15} "
                          f"{m:>10.4f} {nm:>10.4f} {d:>+10.4f}  {v}", file=outfile)
            else:
                hdr = (f"  {'Run':<28} {'Condition':<18} {'Exp A':<20} {'Exp B':<20} "
                       f"{'Merged':>10} {'Non-m':>10} {'Delta':>10} {'Verdict'}")
                print(hdr, file=outfile)
                print("  " + "-" * (len(hdr) + 4), file=outfile)
                for idx_val, row in pivot.iterrows():
                    run, cond, ea, eb = idx_val
                    m  = row.get("merged",     float("nan"))
                    nm = row.get("non-merged", float("nan"))
                    d  = row.get("delta",      float("nan"))
                    v  = "stable" if d < 0 else ("unstable" if d > 0 else "equal")
                    print(f"  {run:<28} {cond:<18} {ea:<20} {eb:<20} "
                          f"{m:>10.4f} {nm:>10.4f} {d:>+10.4f}  {v}", file=outfile)

        print(file=outfile)


# ---------------------------------------------------------------------------
# Main batch evaluation
# ---------------------------------------------------------------------------

def run_batch(root: str, output, min_prob: float, verbose_path,
              run_stability: bool, stability_output, experiments: list = None,
              condition_stability: str = None):

    print(f"Scanning {root} ...", file=sys.stderr)
    files = find_postprocessed_files(root)
    print(f"Found {len(files)} postprocessed TSV files.", file=sys.stderr)

    if not files:
        print("No files found. Check --root path.", file=sys.stderr)
        return

    # --experiments filter: restrict to the specified run_dirs
    if experiments:
        exp_set = set(experiments)
        files = [m for m in files if m["run_dir"] in exp_set]
        found_runs = {m["run_dir"] for m in files}
        print(
            f"Filtered to run_dirs {experiments}: {len(files)} files remain "
            f"({sorted(found_runs)}).",
            file=sys.stderr,
        )
        if len(found_runs) < 2:
            missing = exp_set - found_runs
            print(
                f"[ERROR] Only {len(found_runs)} of the requested run_dirs were found. "
                f"Missing: {missing}\n"
                f"Check that the names match the CRUK* folder names exactly.",
                file=sys.stderr,
            )
            return

    # Pre-load all dataframes
    all_dfs = {}
    rows = []
    for i, meta in enumerate(files):
        if (i + 1) % 50 == 0:
            print(f"  Processing {i+1}/{len(files)} ...", file=sys.stderr)
        df = load_tsv(meta["path"])
        if df is None:
            continue
        all_dfs[meta["path"]] = df

        result = compute_accuracy(df, min_prob=min_prob)
        if "error" in result:
            print(f"  [WARN] {meta['path']}: {result['error']}", file=sys.stderr)
            continue

        row = {
            "run_dir":            meta["run_dir"],
            "experiment":         meta["exp"],
            "condition":          meta["condition"],
            "variant":            meta["variant"],
            "accuracy_pct":       result["overall_accuracy_pct"],
            "genes_found":        result["total_found"],
            "genes_total":        result["total_gt_genes"],
            "n_pyclone_clusters": result["n_pyclone_clusters"],
            "path":               meta["path"],
        }
        for gt_cl, r in result["gt_cluster_results"].items():
            row[f"GT{gt_cl}_recall_pct"] = r["recall_pct"]
            row[f"GT{gt_cl}_found"]      = r["n_found"]

        rows.append(row)

    if not rows:
        print("No results computed.", file=sys.stderr)
        return

    results_df = pd.DataFrame(rows)
    print(f"Evaluated {len(results_df)} files.", file=sys.stderr)

    print_comparison_report(results_df)

    if output:
        results_df.to_csv(output, sep="\t", index=False)
        print(f"\nFull results written to: {output}")

    # Cluster-vector stability analysis
    if run_stability:
        print("\nRunning cluster-vector distance stability analysis...", file=sys.stderr)
        analyzer = ClusterStabilityAnalyzer()
        stability_results = analyzer.analyze(
            files, all_dfs,
            experiments=experiments,
            condition_stability=condition_stability
        )

        if stability_results:
            ClusterStabilityAnalyzer.print_stability_report(
                stability_results,
                experiments=experiments,
                condition_stability=condition_stability
            )

            if stability_output:
                stab_df = pd.DataFrame(stability_results).drop(
                    columns=["error"], errors="ignore"
                )
                stab_df.to_csv(stability_output, sep="\t", index=False)
                print(f"Stability distances written to: {stability_output}")
        else:
            print("No paired comparisons found for stability analysis.", file=sys.stderr)
            if experiments:
                print(
                    "  Ensure both run_dirs share at least one common (exp, condition) "
                    "combination with the same variant (merged or non-merged).",
                    file=sys.stderr,
                )
            elif condition_stability:
                print(
                    "  Ensure the run_dir has multiple conditions (e.g., k10, k12, k15) "
                    "with the same seed across conditions.",
                    file=sys.stderr,
                )
            else:
                print(
                    "  (Need at least two different 'exp' values sharing the same "
                    "run_dir + condition)",
                    file=sys.stderr,
                )

    if verbose_path:
        print_verbose_report(verbose_path, min_prob=min_prob)


def print_comparison_report(df: pd.DataFrame):
    sep = "=" * 80
    print(f"\n{sep}")
    print("  MERGED vs NON-MERGED ACCURACY COMPARISON")
    print(sep)

    summary = (
        df.groupby("variant")["accuracy_pct"]
        .agg(["mean", "std", "min", "max", "count"])
        .round(2)
    )
    print("\n  Raw accuracy by variant (WARNING: file counts differ — use paired delta below):")
    print(f"  {'Variant':<15} {'Mean%':>8} {'Std':>7} {'Min%':>7} {'Max%':>7} {'N files':>8}")
    print("  " + "-" * 58)
    for variant, row in summary.iterrows():
        print(f"  {variant:<15} {row['mean']:>8.2f} {row['std']:>7.2f} "
              f"{row['min']:>7.2f} {row['max']:>7.2f} {int(row['count']):>8}")

    paired_for_delta = df[df["variant"].isin(["merged", "non-merged"])].pivot_table(
        index=["run_dir", "experiment", "condition"],
        columns="variant",
        values="accuracy_pct",
    ).dropna()

    if not paired_for_delta.empty and "merged" in paired_for_delta and "non-merged" in paired_for_delta:
        paired_delta = (paired_for_delta["merged"] - paired_for_delta["non-merged"]).mean()
        winner = ("merged is better" if paired_delta > 0
                  else ("non-merged is better" if paired_delta < 0 else "equal"))
        print(f"\n  Paired delta (merged - non-merged, on {len(paired_for_delta)} matched pairs) = "
              f"{paired_delta:+.2f}%  ({winner})")
    else:
        print("\n  No matched pairs found for delta computation.")

    print(f"\n{sep}")
    print("  PER-EXPERIMENT BREAKDOWN  (mean accuracy % per run)")
    print(sep)

    for exp_name, exp_df in df.groupby("experiment"):
        print(f"\n  Experiment: {exp_name}")
        pivot = (
            exp_df.groupby(["run_dir", "variant"])["accuracy_pct"]
            .mean()
            .unstack(fill_value=None)
            .round(2)
        )
        col_w = 13
        hdr = f"  {'Run':<35}"
        for col in pivot.columns:
            hdr += f"  {col:>{col_w}}"
        has_both = "merged" in pivot.columns and "non-merged" in pivot.columns
        if has_both:
            hdr += f"  {'Delta':>{col_w}}"
        print(hdr)
        print("  " + "-" * (35 + len(pivot.columns) * (col_w + 2) + (col_w + 2 if has_both else 0)))

        for run, row in pivot.iterrows():
            line = f"  {run:<35}"
            for col in pivot.columns:
                val = row[col]
                line += f"  {f'{val:.2f}':>{col_w}}" if pd.notna(val) else f"  {'N/A':>{col_w}}"
            if has_both:
                m  = row.get("merged",     None)
                nm = row.get("non-merged", None)
                if pd.notna(m) and pd.notna(nm):
                    line += f"  {f'{m-nm:+.2f}':>{col_w}}"
                else:
                    line += f"  {'N/A':>{col_w}}"
            print(line)

        avg = f"  {'  [AVG]':<35}"
        for col in pivot.columns:
            v = exp_df[exp_df["variant"] == col]["accuracy_pct"].mean()
            avg += f"  {f'{v:.2f}':>{col_w}}" if pd.notna(v) else f"  {'N/A':>{col_w}}"
        if has_both:
            ma  = exp_df[exp_df["variant"] == "merged"    ]["accuracy_pct"].mean()
            nma = exp_df[exp_df["variant"] == "non-merged"]["accuracy_pct"].mean()
            if pd.notna(ma) and pd.notna(nma):
                avg += f"  {f'{ma-nma:+.2f}':>{col_w}}"
        print(avg)

    print(f"\n{sep}")
    print("  PAIRED COMPARISON  (conditions where BOTH variants exist)")
    print(sep)

    paired = df[df["variant"].isin(["merged", "non-merged"])].copy()
    pivot_p = paired.pivot_table(
        index=["run_dir", "experiment", "condition"],
        columns="variant",
        values="accuracy_pct",
    )
    paired_full = pivot_p.dropna()

    if paired_full.empty:
        print("  No matched pairs found.")
    else:
        paired_full = paired_full.copy()
        paired_full["delta"] = paired_full["merged"] - paired_full["non-merged"]
        n = len(paired_full)
        n_m  = (paired_full["delta"] > 0).sum()
        n_nm = (paired_full["delta"] < 0).sum()
        n_eq = (paired_full["delta"] == 0).sum()
        mean_d = paired_full["delta"].mean()

        print(f"\n  Total paired comparisons  : {n}")
        print(f"  Merged better             : {n_m}  ({100*n_m/n:.1f}%)")
        print(f"  Non-merged better         : {n_nm}  ({100*n_nm/n:.1f}%)")
        print(f"  Equal                     : {n_eq}  ({100*n_eq/n:.1f}%)")
        print(f"  Mean delta (m - nm)       : {mean_d:+.2f}%")

        helped = paired_full[paired_full["delta"] > 0].nlargest(10, "delta")
        hurt   = paired_full[paired_full["delta"] < 0].nsmallest(10, "delta")

        n_helped = (paired_full["delta"] > 0).sum()
        n_hurt   = (paired_full["delta"] < 0).sum()

        print(f"\n  Cases where merging HELPED (delta > 0): {n_helped} total")
        if helped.empty:
            print("  (none)")
        else:
            _print_paired_table(helped)

        print(f"\n  Cases where merging HURT (delta < 0): {n_hurt} total")
        if hurt.empty:
            print("  (none — merging never made things worse on matched pairs)")
        else:
            _print_paired_table(hurt)

    print()


def _print_paired_table(df: pd.DataFrame):
    hdr = f"  {'Run':<30} {'Exp':<22} {'Condition':<20} {'Merged':>8} {'Non-m':>8} {'Delta':>8}"
    print(hdr)
    print("  " + "-" * len(hdr))
    for (run, exp, cond), row in df.iterrows():
        m  = row.get("merged",     float("nan"))
        nm = row.get("non-merged", float("nan"))
        d  = row.get("delta",      float("nan"))
        print(f"  {run:<30} {exp:<22} {cond:<20} {m:>8.2f} {nm:>8.2f} {d:>+8.2f}")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Batch-validate PyClone-VI experiments against GT gene assignments."
    )
    parser.add_argument(
        "--root", default="stability_eval_output",
        help="Root directory containing CRUK* run folders (default: stability_eval_output)"
    )
    parser.add_argument(
        "--output", default=None,
        help="Path to write the full results TSV"
    )
    parser.add_argument(
        "--min-prob", type=float, default=0.0,
        help="Min cluster_assignment_prob to include a row (default: 0)"
    )
    parser.add_argument(
        "--verbose", default=None, metavar="FILE",
        help="Print a verbose per-cluster report for this single TSV file"
    )
    parser.add_argument(
        "--experiments", nargs=2, metavar=("RUN_DIR_A", "RUN_DIR_B"), default=None,
        help=(
            "Limit comparison to exactly two run directories, e.g. "
            "--experiments CRUK0001_20260422_203943 CRUK0001_20260422_195851. "
            "Names must match the CRUK* folder names directly under --root. "
            "Files from both runs are compared against each other across all "
            "shared (exp, condition) combinations."
        )
    )
    parser.add_argument(
        "--stability", action="store_true",
        help=(
            "Run cluster-vector distance analysis. "
            "With --experiments: compares the two specified run_dirs across "
            "shared (exp, condition) pairs. "
            "With --condition-stability: compares different conditions within "
            "a single run (e.g., k10 vs k12 vs k15 for the same seed). "
            "Without --experiments or --condition-stability: compares different "
            "exps within the same run_dir."
        )
    )
    parser.add_argument(
        "--stability-output", default=None, metavar="FILE",
        help="Path to write the per-pair stability distance TSV (requires --stability)"
    )
    parser.add_argument(
        "--condition-stability", default=None, metavar="RUN_DIR",
        help=(
            "Run cross-condition stability analysis within a single run directory. "
            "Compares different conditions (e.g., k10 vs k12 vs k15) for the same seed. "
            "Example: --condition-stability CRUK0004_20260422_174759"
        )
    )
    parser.add_argument(
        "--sample-col", default=None, metavar="COL",
        help="Override the sample_id column name used in stability analysis "
             f"(default: '{ClusterStabilityAnalyzer.SAMPLE_COL}')"
    )
    parser.add_argument(
        "--cp-col", default=None, metavar="COL",
        help="Override the cellular_prevalence column name used in stability analysis "
             f"(default: '{ClusterStabilityAnalyzer.CP_COL}')"
    )

    # Legacy positional argument for single-file mode
    parser.add_argument(
        "input", nargs="?", default=None,
        help="(Legacy) Single postprocessed TSV – prints verbose report and exits"
    )
    parser.add_argument(
        "--sample", default=None,
        help="(Legacy) Filter to a specific sample_id"
    )

    args = parser.parse_args()

    if args.sample_col:
        ClusterStabilityAnalyzer.SAMPLE_COL = args.sample_col
    if args.cp_col:
        ClusterStabilityAnalyzer.CP_COL = args.cp_col

    # Legacy single-file mode
    if args.input:
        df = pd.read_csv(args.input, sep="\t")
        if args.sample and "sample_id" in df.columns:
            df = df[df["sample_id"] == args.sample]
        print_verbose_report(args.input, min_prob=args.min_prob)
        result = compute_accuracy(df, min_prob=args.min_prob)
        print(f"Overall accuracy: {result['overall_accuracy_pct']:.2f}%  "
              f"({result['total_found']}/{result['total_gt_genes']})")
        return

    run_batch(
        root=args.root,
        output=args.output,
        min_prob=args.min_prob,
        verbose_path=args.verbose,
        run_stability=args.stability,
        stability_output=args.stability_output,
        experiments=args.experiments,
        condition_stability=args.condition_stability,
    )


if __name__ == "__main__":
    main()
