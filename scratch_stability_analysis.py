#!/usr/bin/env python3
"""Comprehensive stability analysis: have we reached the ceiling?"""
import pandas as pd
import numpy as np
from collections import defaultdict

# -- 1. MERGE TRIGGER LOGS ----------------------------------------------
print("=" * 80)
print("PART 1: MERGE TRIGGER LOG ANALYSIS")
print("=" * 80)

for label, path in [("HATCHet", "experiment_results/merge_trigger_log.tsv"),
                     ("FACETS",  "experiment_results/merge_trigger_log_1_facets.tsv")]:
    df = pd.read_csv(path, sep="\t")
    df = df[df['run'].notna() & (df['run'] != '')]
    
    # Parse condition prefix
    df['condition'] = df['run'].apply(lambda x: x.rsplit('_seed', 1)[0])
    
    print(f"\n{'-'*40}")
    print(f"  CNA Source: {label}")
    print(f"{'-'*40}")
    
    for cond in sorted(df['condition'].unique()):
        sub = df[df['condition'] == cond]
        n = len(sub)
        merge_rate = sub['merge_triggered'].sum() / n * 100
        
        raw = sub['raw_n_clusters']
        merged_vals = sub['merged_n_clusters'].dropna()
        # For no-merge rows, final = raw
        final = sub.apply(lambda r: r['merged_n_clusters'] if r['merge_triggered'] else r['raw_n_clusters'], axis=1)
        
        print(f"\n  {cond} (n={n}):")
        print(f"    Merge triggered: {merge_rate:.0f}% ({int(sub['merge_triggered'].sum())}/{n})")
        print(f"    RAW  clusters: mean={raw.mean():.1f}, std={raw.std():.2f}, range=[{raw.min()}-{raw.max()}]")
        print(f"    FINAL clusters: mean={final.mean():.1f}, std={final.std():.2f}, range=[{int(final.min())}-{int(final.max())}]")
        print(f"    Variance reduction: {raw.std():.2f} -> {final.std():.2f} ({(1-final.std()/raw.std())*100:.0f}% reduction)")

# -- 2. STABILITY DISTANCES ---------------------------------------------
print("\n\n" + "=" * 80)
print("PART 2: STABILITY DISTANCE ANALYSIS (Hungarian norm_distance)")
print("=" * 80)

sd = pd.read_csv("experiment_results/stability_distances.tsv", sep="\t")

# Parse condition prefix
sd['condition_prefix'] = sd['condition'].apply(lambda x: x.rsplit('_seed', 1)[0])

for exp in sorted(sd['exp'].unique()):
    print(f"\n{'-'*40}")
    print(f"  Experiment: {exp}")
    print(f"{'-'*40}")
    
    exp_data = sd[sd['exp'] == exp]
    
    for cond_prefix in sorted(exp_data['condition_prefix'].unique()):
        cond_data = exp_data[exp_data['condition_prefix'] == cond_prefix]
        
        merged = cond_data[cond_data['variant'] == 'merged']['norm_distance']
        non_merged = cond_data[cond_data['variant'] == 'non-merged']['norm_distance']
        
        print(f"\n  {cond_prefix}:")
        if len(non_merged) > 0:
            print(f"    Non-merged:  mean={non_merged.mean():.4f}, std={non_merged.std():.4f}, n={len(non_merged)}")
        if len(merged) > 0:
            print(f"    Merged:      mean={merged.mean():.4f}, std={merged.std():.4f}, n={len(merged)}")
        
        if len(merged) > 0 and len(non_merged) > 0:
            improvement = (1 - merged.mean() / non_merged.mean()) * 100
            sign = "BETTER" if improvement > 0 else "WORSE"
            print(f"    Δ distance:  {improvement:+.1f}% ({sign})")
        elif len(merged) == 0 and len(non_merged) > 0:
            print(f"    [No merged data - merge rarely triggered]")

# -- 3. SUMMARY TABLE ---------------------------------------------------
print("\n\n" + "=" * 80)
print("PART 3: OVERALL SUMMARY - IS THERE ROOM TO IMPROVE?")
print("=" * 80)

# Aggregate across all conditions per experiment
print("\n  Experiment           | Non-Merged μ | Merged μ  | Δ%      | Non-Merged σ | Merged σ  | N_merged | N_nonmerged")
print("  " + "-" * 115)

for exp in sorted(sd['exp'].unique()):
    exp_data = sd[sd['exp'] == exp]
    merged = exp_data[exp_data['variant'] == 'merged']['norm_distance']
    non_merged = exp_data[exp_data['variant'] == 'non-merged']['norm_distance']
    
    m_mean = merged.mean() if len(merged) > 0 else float('nan')
    nm_mean = non_merged.mean() if len(non_merged) > 0 else float('nan')
    m_std = merged.std() if len(merged) > 0 else float('nan')
    nm_std = non_merged.std() if len(non_merged) > 0 else float('nan')
    
    if len(merged) > 0 and len(non_merged) > 0:
        delta = (1 - m_mean / nm_mean) * 100
        delta_str = f"{delta:+.1f}%"
    else:
        delta_str = "N/A"
    
    print(f"  {exp:<22}| {nm_mean:>11.4f}  | {m_mean:>8.4f}  | {delta_str:>7} | {nm_std:>11.4f}  | {m_std:>8.4f}  | {len(merged):>8} | {len(non_merged):>11}")

# -- 4. DECOMPOSITION: Where does residual variance come from? ----------
print("\n\n" + "=" * 80)
print("PART 4: RESIDUAL VARIANCE DECOMPOSITION")
print("=" * 80)

# For the best-performing condition (noise0, merged), look at distribution
noise0_merged = sd[(sd['exp'] == 'exp2_vaf_noise') & 
                    (sd['condition'].str.startswith('noise0_')) & 
                    (sd['variant'] == 'merged')]

if len(noise0_merged) > 0:
    dists = noise0_merged['norm_distance']
    
    print(f"\n  noise0 merged (best baseline case):")
    print(f"    n = {len(dists)}")
    print(f"    mean = {dists.mean():.4f}")
    print(f"    std  = {dists.std():.4f}")
    print(f"    min  = {dists.min():.4f}")
    print(f"    max  = {dists.max():.4f}")
    print(f"    Q25  = {dists.quantile(0.25):.4f}")
    print(f"    Q50  = {dists.quantile(0.50):.4f}")
    print(f"    Q75  = {dists.quantile(0.75):.4f}")
    
    # Cluster count deltas
    nca = noise0_merged['n_clusters_a']
    ncb = noise0_merged['n_clusters_b']
    delta_k = (nca - ncb).abs()
    print(f"\n    Cluster count delta (|kA - kB|):")
    print(f"      mean = {delta_k.mean():.2f}")
    print(f"      max  = {delta_k.max()}")
    print(f"      same k: {(delta_k == 0).sum()}/{len(delta_k)} ({(delta_k==0).mean()*100:.0f}%)")
    print(f"      delta=1: {(delta_k == 1).sum()}/{len(delta_k)} ({(delta_k==1).mean()*100:.0f}%)")
    print(f"      delta>=2: {(delta_k >= 2).sum()}/{len(delta_k)} ({(delta_k>=2).mean()*100:.0f}%)")
    
    # Distance vs cluster count delta correlation
    if len(delta_k) > 2:
        corr = np.corrcoef(delta_k, dists)[0, 1]
        print(f"\n    Correlation(|Δk|, norm_distance) = {corr:.3f}")
    
    # Stratify: same-k vs different-k
    same_k = dists[delta_k == 0]
    diff_k = dists[delta_k > 0]
    if len(same_k) > 0:
        print(f"\n    Same cluster count:  mean={same_k.mean():.4f}, std={same_k.std():.4f}, n={len(same_k)}")
    if len(diff_k) > 0:
        print(f"    Diff cluster count:  mean={diff_k.mean():.4f}, std={diff_k.std():.4f}, n={len(diff_k)}")

# -- 5. THE CEILING QUESTION --------------------------------------------
print("\n\n" + "=" * 80)
print("PART 5: THEORETICAL FLOOR ANALYSIS")
print("=" * 80)

# Perfect merge = all pairs have same k. What's the best distance achieved?
# Look at cases where merged k_a == merged k_b
all_merged = sd[sd['variant'] == 'merged']
same_k_merged = all_merged[all_merged['n_clusters_a'] == all_merged['n_clusters_b']]
diff_k_merged = all_merged[all_merged['n_clusters_a'] != all_merged['n_clusters_b']]

print(f"\n  All merged pairs: n={len(all_merged)}")
print(f"    Same final k:  n={len(same_k_merged)}, mean_dist={same_k_merged['norm_distance'].mean():.4f}")
print(f"    Diff final k:  n={len(diff_k_merged)}, mean_dist={diff_k_merged['norm_distance'].mean():.4f}")
print(f"\n  >> The floor for same-k pairs is {same_k_merged['norm_distance'].mean():.4f}")
print(f"  >> This represents the IRREDUCIBLE variance from PyClone-VI's stochastic inference.")
print(f"  >> Even with perfect k-alignment, mutations swap clusters between runs.")

# What fraction of the gap has the merge already closed?
all_non = sd[sd['variant'] == 'non-merged']['norm_distance']
all_m = sd[sd['variant'] == 'merged']['norm_distance']
floor = same_k_merged['norm_distance'].mean()

if len(all_m) > 0 and len(all_non) > 0:
    total_gap = all_non.mean() - floor
    closed_gap = all_non.mean() - all_m.mean()
    pct_closed = (closed_gap / total_gap * 100) if total_gap > 0 else 0
    remaining = all_m.mean() - floor
    pct_remaining = (remaining / total_gap * 100) if total_gap > 0 else 0
    
    print(f"\n  Gap analysis:")
    print(f"    Non-merged mean:    {all_non.mean():.4f}")
    print(f"    Merged mean:        {all_m.mean():.4f}")
    print(f"    Same-k floor:       {floor:.4f}")
    print(f"    Total gap:          {total_gap:.4f}")
    print(f"    Gap closed by merge: {closed_gap:.4f} ({pct_closed:.1f}%)")
    print(f"    Remaining gap:      {remaining:.4f} ({pct_remaining:.1f}%)")
    print(f"\n  >> The merge has closed {pct_closed:.0f}% of the theoretically reducible gap.")
    print(f"  >> {pct_remaining:.0f}% remains — this is your improvement headroom.")
