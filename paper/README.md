<!--
SPDX-FileCopyrightText: Copyright © Timo Koch
SPDX-License-Identifier: CC-BY-4.0
-->

# Figures and numbers of the paper

Scripts that draw the figures of the regime diagram and compute the numbers the text quotes from
the runs. They use the `eikonal` package (`pip install -e ../analysis`) and the run drivers in
`../convergence`.

The regime-diagram runs are written by `python ../convergence/regime_diagram.py run-one OUT INDEX`
for every index of `regime_diagram.py list`. Set `REGIME_RUNS=OUT` (default `regime_runs`). The
load-factor series go to `REGIME_CHI` (default `$REGIME_RUNS/chi`).

| Command | Output |
| --- | --- |
| `python chi_series.py` | load-factor series of the runs drawn in Fig. 2(B) |
| `python fig_regime_map.py OUT` | main text Fig. 2 |
| `python fig_regime_map.py OUT --readme` | regime diagram of the README of the repository |
| `python fig_stable_pattern.py OUT` | SI, figure of the criterion for a stable pattern |
| `python fig_bottom_row.py OUT` | row of the largest capacitance at more relaxation rates |
| `python stable_patterns.py` | first stable checkpoint of every tile of Fig. 2(A), and whether its last one is stable |
| `python regime.py` | Delta P_0/W_0 of the intact medium, Q_c and the loading times t_L |
| `python dielectric.py` | W_0, C_net, t_L and t_L/t_M of the breakdown runs of Fig. 3 |
| `python -m eikonal OUT` | main text Fig. 8(E)-(J), from the runs of `python -m eikonal.simulate` in `EROSION_RUNS` |
| `python -m eikonal --supplement OUT` | SI, figure of the excess distance on the sphere |

`python -m pytest test_paper.py` checks the Darcy solve, the loading time and the network
capacitance against exact cases, and the Bessel kernel of the SI.
