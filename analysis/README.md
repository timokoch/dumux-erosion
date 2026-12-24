<!--
SPDX-FileCopyrightText: Copyright © Timo Koch
SPDX-License-Identifier: CC-BY-4.0
-->

# Eikonal prediction of erosion channels

Predict erosion channels from `|grad S| = sqrt(psi(g))` and compare them with
simulation output. `S` is the threshold-weighted distance. Predictions use `g` before erosion.
Surfaces with a line source and a line sink are ranked by the excess distance of the shortest
source-to-sink path through each point; the cardiac surface, whose sink is distributed, by
the area draining through each point.

Install and test from this directory:

```sh
pip install -e ".[dev]"
pytest
```

Tests use synthetic meshes and fields.

## Simulations

```sh
python -m eikonal.simulate APP RUNS [SCENARIO ...] [--jobs N]
```

`APP` is the build directory with the executables (`build-cmake/app`), `RUNS` receives one
directory per disorder realisation. `simulate.py` lists the parameters of every scenario.
Each run is sequential and writes `record.json` with its parameters, the state of the
sources (in a git clone), the hash of the executable and whether it reached its end time.

| Scenario | Geometry | Realisations | Mesh |
| --- | --- | --- | --- |
| `sphere` | sphere | 11 | `app/sphere.msh` |
| `hyperbolic` | hyperboloid | 4 | `app/hyperbolic.msh` |
| `torus` | torus | 4 | `app/torus.msh` |
| `surface1` | undulate surface `z = 0.25 sin(pi x) sin(pi y)` | 4 | `app/surface.msh` |
| `heart` | cardiac surface | 4 | `data/heart.msh` |
| `erosion2d`, `early` | flat domain, whole run and its first checkpoints | 8 | structured grid |

`data/heart.sh` generates `data/heart.msh`, which is not part of the repository.

## Figures

| Command | Output |
| --- | --- |
| `python -m eikonal figure.pdf` | Surface predictions, their enrichment over chance, and predictions of later growth on the cardiac surface |
| `python -m eikonal relief.pdf --supplement` | Channels of the first sphere realisation over the excess distance drawn as relief |

The figures read the run directories below `--runs` or `EROSION_RUNS`. The first command also
prints the mean enrichment per geometry for the uniform and the threshold metric.

Figure inputs are cached under `~/.cache/eikonal` or `EIKONAL_CACHE`.
Use `--refresh` after changing inputs or analysis code.

## Stable pattern

```sh
python -m eikonal.minkowski RUN [--loading-time T_L]
```

For every checkpoint of a run on a flat grid: area and boundary length of the region where
the cell-averaged `phi` is below 0.6, its parts and holes, and the area below 0.5. The last
line is the first checkpoint at which the pattern is stable over the window
`t_* = max(T, T_L, 1/k_g)`; `eikonal/minkowski.py` states the criterion.

Claude Opus 5.5 (Anthropic) assisted with unit tests and packaging.
