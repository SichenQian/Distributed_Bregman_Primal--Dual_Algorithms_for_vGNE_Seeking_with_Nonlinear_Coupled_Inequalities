# Distributed Bregman Primal–Dual Algorithms for Nonlinearly Coupled Games: Exponential Rates and Global Variational Nash Equilibria

Sichen Qian, Hongzhe Liu, Wenwu Yu, and Wei Xing Zheng

MATLAB reproduction code for Section IV, Table II, and Figs. 2–5.

## Repository Structure

- `run_simulations.m` runs the three games and computes the rate certificates.
- `plot_figures.m` reads the saved trajectories and writes the four figures.
- `results/` contains the three CSV summaries. The simulation also creates `simulation_results.mat` in this directory for plotting.
- `figures/` contains the EPS files.

## Requirements

Tested with MATLAB R2024a (24.1.0.2537033) on 64-bit Windows. Only base MATLAB is required.

## Reproducing Results

Run these commands in order from the repository root.

```matlab
run_simulations
plot_figures
```

A complete batch run took about 55 seconds on the test machine, including MATLAB startup and figure export. The 40-start experiment uses `rng(20261226, 'twister')`.

| Section | Paper | Output | Contents |
| --- | --- | --- | --- |
| IV-A, IV-B | Table II | `results/table_II.csv` | Rate certificates, local spectral bounds and peak ratios over 13 initial states |
| IV-A, IV-B | Fig. 2 | `figures/fig2_network_conv.eps` | Ten-player graph and error trajectories for edge allocation and server frequency regulation |
| IV-A | Fig. 3 | `figures/fig3_convex_bench.eps` | DBPD and the two projected algorithms, resource residuals and network size comparison |
| IV-A | Fig. 3(c) | `results/scalability_summary.csv` | Results for 10, 30 and 50 players |
| IV-B | Fig. 4 | `figures/fig4_composite_mech.eps` | Canonical feedback, the exponential bound and 40 initial states |
| IV-B | Fig. 4(c) | `results/roa_40starts.csv` | Initial levels and terminal decision, consistency and budget errors |
| IV-C | Fig. 5 | `figures/fig5_global_recovery.eps` | Feasible deviations, four-player trajectories, KKT residuals and unilateral gains |

Table II uses the manuscript's rounding conventions. The CSV retains additional digits and the ratio of the local spectral bound to the certified rate. In Fig. 4(c), the curves show normalized full-state errors. The CSV column `FinalErr_12s` records the decision error at 12 s.

## Citation

```bibtex
@unpublished{QianBregman,
  author = {Qian, Sichen and Liu, Hongzhe and Yu, Wenwu and Zheng, Wei Xing},
  title  = {{Distributed Bregman Primal--Dual Algorithms for Nonlinearly Coupled Games: Exponential Rates and Global Variational Nash Equilibria}},
  note   = {Preprint}
}
```
