<!--
SPDX-FileCopyrightText: Copyright © Timo Koch
SPDX-License-Identifier: CC-BY-4.0
-->

# Model tests and runs of the regime diagram

`erosion_runs.py` starts `build-cmake/app/run_erosion_2d` from given initial fields and writes
`record.json` with the parameters of the run, the state of the sources (in a git clone), the hash of the
executable and the checks of its output.

## Regime diagram

```sh
python regime_diagram.py list
python regime_diagram.py run-one OUT INDEX
```

One disorder realisation on 250 x 250 cells under one flow-rate ramp. `OUT/tiles` holds the end
states over flux capacitance and threshold relaxation rate; `OUT/series` (without capacitance) and
`OUT/early` (the first part of the runs with capacitance) have frequent checkpoints. `OUT/bottom` is
the largest capacitance at nine relaxation rates from 3e-6 to 10; its run at 0.1 is the tile of
that rate. `OUT/tiles/C1000_kg0_dt25_t240240` repeats the run `C1000_kg0_dt25` to a later end time and is
the one shown in the tile. The runs use `run_erosion_2d_mumps`, which is built when MUMPS is found (see the
[setup](../README.md)).

## Tests

Tests run the executable on small grids and compare with exact solutions.

```sh
python -m pytest
```

| Test | Checks |
| --- | --- |
| `test_flux_capacitance.py` | Relaxation of the potential gradient with the flux capacitance at first order in the time step; steady state independent of the capacitance |
| `test_erosion_runs.py` | Run records |
| `test_regime_diagram.py` | Disorder statistics and run tables of the regime diagram |
