# Distributed Bregman Primal–Dual Algorithms for Nonlinearly Coupled Games: Exponential Rates and Global Variational Nash Equilibria

Sichen Qian, Hongzhe Liu, Wenwu Yu, and Wei Xing Zheng

MATLAB reproduction code for Section IV, Table II, and Figs. 2–5.

## Repository Structure

- `run_simulations.m` runs the three games and computes the rate certificates.
- `plot_figures.m` reads `results/simulation_results.mat` and exports the 12 panels of Figs. 2–5.
- `results/` contains the three CSV summaries. The simulation also creates `simulation_results.mat` in this directory for plotting.
- `figures/` contains one EPS file per panel, from `fig2a.eps` to `fig5c.eps`. LaTeX adds the labels (a)–(c) and captions with `\subfloat`.

## Requirements

Tested with MATLAB R2024a (24.1.0.2537033) on 64-bit Windows. Only base MATLAB is required.

## Reproducing Results

Run these commands in order from the repository root.

```matlab
run_simulations
plot_figures
```

Two complete batch runs took 55–56 seconds each on the test machine, including MATLAB startup and EPS export. The 40-start experiment uses `rng(20261226, 'twister')`.

| Section | Paper | Output | Contents |
| --- | --- | --- | --- |
| IV-A, IV-B | Table II | `results/table_II.csv` | Rate certificates, local spectral bounds and peak ratios over 13 initial states |
| IV-A, IV-B | Fig. 2(a)–(c) | `figures/fig2a.eps`–`figures/fig2c.eps` | Ten-player graph, edge allocation errors and server frequency regulation errors |
| IV-A | Fig. 3(a)–(c) | `figures/fig3a.eps`–`figures/fig3c.eps` | DBPD and two projected algorithms, budget residuals and network size comparison |
| IV-A | Fig. 3(c) | `results/scalability_summary.csv` | Results for 10, 30 and 50 players |
| IV-B | Fig. 4(a)–(c) | `figures/fig4a.eps`–`figures/fig4c.eps` | Canonical feedback, the exponential bound and trajectories from 40 initial states |
| IV-B | Fig. 4(c) | `results/roa_40starts.csv` | Initial levels and terminal decision, consistency and budget errors |
| IV-C | Fig. 5(a)–(c) | `figures/fig5a.eps`–`figures/fig5c.eps` | Feasible deviations, four-player trajectories, KKT residuals and unilateral gains |

Table II uses the manuscript's rounding conventions. The CSV retains additional digits and the ratio of the local spectral bound to the certified rate. Fig. 4(b) shows normalized full-state errors $E(t)/E(0)$. Fig. 4(c) shows $E(t)$ for 40 initial states. The CSV column `FinalErr_12s` records the decision error at 12 s.

## Citation

```bibtex
@unpublished{QianBregman,
  author = {Qian, Sichen and Liu, Hongzhe and Yu, Wenwu and Zheng, Wei Xing},
  title  = {{Distributed Bregman Primal--Dual Algorithms for Nonlinearly Coupled Games: Exponential Rates and Global Variational Nash Equilibria}},
  year   = {2026},
  note   = {Preprint}
}
```

The [TCYB-v2-reproducibility release](https://github.com/SichenQian/Distributed_Bregman_Primal--Dual_Algorithms_for_Nonlinearly_Coupled_Games/releases/tag/TCYB-v2-reproducibility) contains the MATLAB code, data and figures for this preprint.
