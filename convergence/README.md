<!--
SPDX-FileCopyrightText: Copyright © Timo Koch
SPDX-License-Identifier: CC-BY-4.0
-->

# Model tests

Tests that run `build-cmake/app/run_erosion_2d` on small grids and compare with exact solutions.
`erosion_runs.py` starts a run from given initial fields and writes `record.json` with its
parameters, the state of the sources, the hash of the executable and the checks of its output.

```sh
python -m pytest
```

| Test | Checks |
| --- | --- |
| `test_flux_capacitance.py` | Relaxation of the potential gradient with the flux capacitance at first order in the time step; steady state independent of the capacitance |
| `test_erosion_runs.py` | Run records |
