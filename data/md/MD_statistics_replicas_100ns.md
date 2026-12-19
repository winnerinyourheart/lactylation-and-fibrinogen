# MD statistics, 3 independent replicas per system (10-100 ns window)

Mean ± SD across 3 independent trajectories; each trajectory contributes one value.

| System | Occupancy <=4 Å, mean ± SD (replicas) | <=3.5 Å | E_ele K151-D165, kJ/mol | dG151 MM/GBSA, kJ/mol | Median NZ-OD, Å |
|---|---|---|---|---|---|
| WT | 42.1 ± 4.0% (46, 42, 38) | 41.4 ± 3.9% | -268 ± 9 (-270, -277, -258) | -27.7 ± 1.3 | 4.88 ± 0.36 |
| K151Kla | 12.7 ± 4.6% (17, 8, 13) | 5.5 ± 2.6% | -19 ± 6 (-26, -17, -13) | -47.2 ± 2.6 | 6.47 ± 1.51 |
| K146Kla | 31.5 ± 16.4% (50, 18, 27) | 30.7 ± 16.2% | -253 ± 36 (-291, -220, -248) | -27.6 ± 2.2 | 5.06 ± 0.90 |

## Between-system comparisons (replica-level, n=3 per system)

| Contrast | Metric | Difference (b - a) | 95% CI (Welch) | Welch p | exact permutation p | frame-level MWU p | Cliff's delta |
|---|---|---|---|---|---|---|---|
| wt_vs_k151kla | occupancy <=4 Å | -29.4 pt | -39.3 to -19.5 | 1.24e-03 | 0.100 | 6.21e-139 | -0.39 |
| wt_vs_k151kla | E_ele | +250 kJ/mol | +230 to +269 | 9.96e-06 | 0.100 | 3.03e-40 | -0.99 |
| wt_vs_k146kla | occupancy <=4 Å | -10.6 pt | -48.6 to +27.3 | 3.79e-01 | 0.400 | 1.77e-08 | -0.09 |
| wt_vs_k146kla | E_ele | +15 kJ/mol | -67 to +97 | 5.41e-01 | 0.600 | 4.79e-01 | -0.05 |
| k151kla_vs_k146kla | occupancy <=4 Å | +18.8 pt | -18.5 to +56.1 | 1.79e-01 | 0.100 | 1.01e-93 | +0.32 |
| k151kla_vs_k146kla | E_ele | -234 kJ/mol | -320 to -149 | 6.31e-03 | 0.100 | 2.75e-40 | +0.99 |
