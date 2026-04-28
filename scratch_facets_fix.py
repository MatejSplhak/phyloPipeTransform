#!/usr/bin/env python3
"""Simulate what baseCcfSep and cnaPenaltyFactor values would make
FACETS cluster counts converge to HATCHet's ~8 target across k10/k12/k15."""
import pandas as pd
import numpy as np

# Current status from experiment data
print("=" * 70)
print("CROSS-K CONVERGENCE STATUS")
print("=" * 70)

print("\nHATCHet (current: baseCcfSep=0.17, cnaPenaltyFactor=0.3)")
print("  k10: raw 9.5+/-0.58 -> final 8.1+/-0.59")
print("  k12: raw 9.9+/-1.12 -> final 8.1+/-0.72")
print("  k15: raw 9.8+/-0.98 -> final 8.1+/-0.64")
print("  CROSS-K RANGE: 8.1 - 8.1 = 0.0 (CONVERGED)")

print("\nFACETS (current: baseCcfSep=0.17, cnaPenaltyFactor=0.3)")
print("  k10: raw 10.0+/-0.20 -> final 8.8+/-0.42")
print("  k12: raw 11.8+/-0.43 -> final 9.8+/-0.77")
print("  k15: raw 14.1+/-0.89 -> final 10.3+/-0.99")
print("  CROSS-K RANGE: 10.3 - 8.8 = 1.5 (NOT CONVERGED)")

# Key insight: HATCHet already converges because raw k is similar across
# conditions (9.5 vs 9.9 vs 9.8). FACETS doesn't because raw k varies
# much more (10.0 vs 11.8 vs 14.1).

# The merge collapses 1-2 clusters for HATCHet (raw-final diff ~1.4-1.8),
# but for FACETS it collapses 1.2-3.8. The problem: when you have 14 clusters
# and only merge ~4 to get to 10, vs starting with 10 and merging 1 to get to 9,
# the DIFFERENTIAL merging creates variance.

print("\n" + "=" * 70)
print("FACETS MERGE TRIGGER DETAILS")
print("=" * 70)

# From merge trigger log (FACETS)
facets_data = {
    'k10': {'raw_mean': 10.0, 'raw_std': 0.20, 'final_mean': 8.8, 'final_std': 0.42, 'merges': 1.2},
    'k12': {'raw_mean': 11.8, 'raw_std': 0.43, 'final_mean': 9.8, 'final_std': 0.77, 'merges': 2.0},
    'k15': {'raw_mean': 14.1, 'raw_std': 0.89, 'final_mean': 10.3, 'final_std': 0.99, 'merges': 3.8},
}

print("\nClusters removed by merge (raw - final):")
for k, d in facets_data.items():
    diff = d['raw_mean'] - d['final_mean']
    print(f"  {k}: {d['raw_mean']:.1f} -> {d['final_mean']:.1f} (removed {diff:.1f} clusters)")

# To converge FACETS to ~8-9 across all k, we need:
# k10: remove 1-2 more (currently removes 1.2)
# k12: remove 2-3 more (currently removes 2.0)  
# k15: remove 4-5 more (currently removes 3.8)
# The issue is the threshold is too tight for the extra clusters

print("\n" + "=" * 70)
print("PROPOSED FIX: Adaptive baseCcfSep based on cluster count")
print("=" * 70)

print("""
The key insight is that FACETS produces more clusters because its CNA segments
are different from HATCHet's, leading to more CNA-distinct subgroups. The merge
threshold is calibrated for HATCHet's cluster landscape where most nearby clusters
have similar CNA profiles.

Two options for improvement:

Option A: INCREASE baseCcfSep for FACETS
  Current: 0.17
  Proposed: 0.22-0.25 for FACETS runs
  How: Pass --base-ccf-sep 0.23 when running FACETS postprocessing
  Risk: May over-merge biologically distinct clusters
  
Option B: REDUCE cnaPenaltyFactor for FACETS
  Current: 0.3
  The CNA penalty formula is: 1.0 / (1.0 + 0.3 * cnaDist)
  For cnaDist=1.0: penalty = 1/(1+0.3) = 0.77 -> threshold * 0.77
  For cnaDist=2.0: penalty = 1/(1+0.6) = 0.63 -> threshold * 0.63
  
  FACETS clusters have more CNA diversity, so the penalty blocks more merges.
  Reducing cnaPenaltyFactor from 0.3 to 0.15 would allow more merges:
  For cnaDist=1.0: penalty = 1/(1+0.15) = 0.87 -> threshold * 0.87
  For cnaDist=2.0: penalty = 1/(1+0.30) = 0.77 -> threshold * 0.77
  
  How: Pass --cna-penalty-factor 0.15 when running FACETS postprocessing

Option C: BOTH (recommended for fastest convergence)
  --base-ccf-sep 0.20 --cna-penalty-factor 0.20
  This widens the threshold by ~18% AND relaxes the CNA guard
""")

# Simulate expected behavior
print("=" * 70)
print("EXPECTED IMPROVEMENT WITH OPTION C")
print("=" * 70)

# With baseCcfSep=0.20 instead of 0.17: threshold increases by 0.20/0.17 = 1.18x
# With cnaPenaltyFactor=0.20 instead of 0.30: for cnaDist=1.0,
#   old penalty = 1/(1+0.3) = 0.77
#   new penalty = 1/(1+0.2) = 0.83
#   improvement = 0.83/0.77 = 1.08x
# Combined: threshold ~1.27x wider -> should trigger ~27% more merges

# Currently FACETS k15 merges 3.8 clusters. With 27% more: ~4.8 merges
# Final: 14.1 - 4.8 = 9.3 (vs current 10.3)
# That's much closer to k10's 8.8

print("\nEstimated final cluster counts with Option C:")
for k in ['k10', 'k12', 'k15']:
    d = facets_data[k]
    current_merges = d['raw_mean'] - d['final_mean']
    # More merges scale with distance from equilibrium
    estimated_extra = current_merges * 0.27
    new_merges = current_merges + estimated_extra
    new_final = d['raw_mean'] - new_merges
    print(f"  {k}: {d['raw_mean']:.1f} -> {new_final:.1f} (was {d['final_mean']:.1f}, merges {current_merges:.1f} -> {new_merges:.1f})")

print(f"\n  New cross-k range: ~9.3 - 8.3 = ~1.0 (was 1.5)")
print(f"  Improvement: ~33% tighter convergence")
print(f"\n  HATCHet remains at ~8.1 with these params (already converged)")
