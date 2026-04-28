#!/usr/bin/env python3
"""Quick analysis of cluster depth/noise profiles for noise-adaptive threshold evaluation."""
import pandas as pd
import numpy as np

df = pd.read_csv(r"output\clusteringResults\P1\CRUK0001-pyclone-postprocessed_merged.tsv", sep="\t")

print("=== CLUSTER SUMMARY (Merged Output) ===\n")
print(f"Total rows: {len(df)}, Unique mutations: {df['mutation_id'].nunique()}, Samples: {df['sample_id'].nunique()}")
print(f"Samples: {sorted(df['sample_id'].unique())}")
print(f"Purity values: {dict(df.groupby('sample_id')['purity'].first())}\n")

clusters = df.groupby('cluster_id')
for cid, grp in sorted(clusters):
    n_muts = grp['mutation_id'].nunique()
    mean_cp = grp['cp'].mean()
    
    # Depth per mutation-sample row
    grp = grp.copy()
    grp['depth'] = grp['ref_counts'] + grp['alt_counts']
    mean_depth = grp['depth'].mean()
    median_depth = grp['depth'].median()
    
    # Per-sample CP
    cp_by_sample = grp.groupby('sample_id')['cp'].mean()
    
    # Per-sample depth
    depth_by_sample = grp.groupby('sample_id')['depth'].mean()
    
    # Per-sample purity
    purity_by_sample = grp.groupby('sample_id')['purity'].first()
    
    # Noise estimate: 1/sqrt(depth * purity) per sample
    noise_by_sample = 1.0 / np.sqrt(depth_by_sample * purity_by_sample)
    mean_noise = noise_by_sample.mean()
    
    print(f"Cluster {cid}: {n_muts} mutations, MeanCP={mean_cp:.3f}")
    print(f"  MeanDepth={mean_depth:.1f}, MedianDepth={median_depth:.0f}")
    for s in sorted(cp_by_sample.index):
        print(f"    {s}: CP={cp_by_sample[s]:.3f}, Depth={depth_by_sample[s]:.1f}, Purity={purity_by_sample[s]:.3f}, Noise={noise_by_sample[s]:.4f}")
    print(f"  Mean noise estimate: {mean_noise:.4f}")
    print()

# Now simulate the adaptive threshold for each pair
print("\n=== PAIRWISE ADAPTIVE THRESHOLD SIMULATION ===")
print("(BASE_CCF_SEP = 0.17, CNA_PENALTY_FACTOR = 0.3)\n")

BASE_CCF_SEP = 0.17
CNA_PENALTY_FACTOR = 0.3

cluster_info = {}
for cid, grp in sorted(clusters):
    grp = grp.copy()
    grp['depth'] = grp['ref_counts'] + grp['alt_counts']
    cp_vec = grp.groupby('sample_id')['cp'].mean()
    depth_mean = grp['depth'].mean()
    purity_mean = grp['purity'].mean()
    noise = 1.0 / np.sqrt(depth_mean * purity_mean)
    n_muts = grp['mutation_id'].nunique()
    mean_cp = grp['cp'].mean()
    cluster_info[cid] = {
        'cp_vec': cp_vec,
        'depth': depth_mean,
        'purity': purity_mean,
        'noise': noise,
        'size': n_muts,
        'mean_cp': mean_cp
    }

# Show all pairs sorted by distance
pairs = []
cids = sorted(cluster_info.keys())
for i, a in enumerate(cids):
    for b in cids[i+1:]:
        info_a = cluster_info[a]
        info_b = cluster_info[b]
        
        # Normalized Euclidean distance
        all_samples = sorted(set(info_a['cp_vec'].index) | set(info_b['cp_vec'].index))
        n_samples = len(all_samples)
        sum_sq = sum((info_a['cp_vec'].get(s, 0.0) - info_b['cp_vec'].get(s, 0.0))**2 for s in all_samples)
        dist = np.sqrt(sum_sq) / np.sqrt(n_samples)
        
        # Current threshold (size-based)
        N_REF = info_a['size'] * 0.01  # approximate
        
        # Adaptive threshold with noise
        noise_a = info_a['noise']
        noise_b = info_b['noise']
        adaptive_factor = (noise_a + noise_b) / 2.0
        adaptive_threshold = BASE_CCF_SEP * adaptive_factor
        
        # Current threshold (just BASE_CCF_SEP * sizeFactor * cnaPenalty, simplified)
        current_threshold = BASE_CCF_SEP  # simplified, ignoring size/CNA for comparison
        
        pairs.append((a, b, dist, current_threshold, adaptive_threshold, noise_a, noise_b, info_a['mean_cp'], info_b['mean_cp'], info_a['depth'], info_b['depth']))

pairs.sort(key=lambda x: x[2])

print(f"{'A':>3} {'B':>3} | {'Dist':>7} | {'Curr.Thr':>9} | {'Adapt.Thr':>9} | {'NoiseA':>7} {'NoiseB':>7} | {'CP_A':>6} {'CP_B':>6} | {'DepA':>6} {'DepB':>6} | {'Curr':>5} {'Adapt':>5}")
print("-" * 120)
for a, b, dist, ct, at, na, nb, cpa, cpb, da, db in pairs:
    merge_curr = "MERGE" if dist < ct else ""
    merge_adapt = "MERGE" if dist < at else ""
    print(f"{a:>3} {b:>3} | {dist:>7.4f} | {ct:>9.4f} | {at:>9.4f} | {na:>7.4f} {nb:>7.4f} | {cpa:>6.3f} {cpb:>6.3f} | {da:>6.1f} {db:>6.1f} | {merge_curr:>5} {merge_adapt:>5}")
