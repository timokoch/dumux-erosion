# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

"""Potential difference and strength W[g(t)] at every checkpoint of the runs drawn in main text Fig. 2(B).

    python chi_series.py [RUN ...]

RUN is a run directory relative to $REGIME_RUNS; without arguments, every run of Fig. 2(B). Each run gives
one file in $REGIME_CHI with the arrays ``time``, ``drop`` and ``strength``.
"""

import sys
from pathlib import Path

import numpy as np

import regime as rg
from regime import er, rd


def figure_runs():
    runs = [Path("series") / rd.series_name(rate, rd.SERIES[rate][0]) for rate in rd.RATES]
    runs += [Path("series") / rd.series_name(rate, rd.FINE_START[0]) for rate in rd.FINE_START_RATES]
    for capacitance in rd.CAPACITANCES[1:]:
        for rate in rd.RATES:
            runs += [Path("early") / f"C{capacitance:g}_kg{rate:g}", Path(rd.tile_run(capacitance, rate))]
    return runs


def series(run):
    files, times = rg.outputs(rg.RUNS / run)
    grid = rg.Grid(files[0])
    drops, strengths, g_before = [], [], None
    for path in files:
        fields = er.read_vti(path)
        if not all(np.all(np.isfinite(fields[name])) for name in ("p", "g")):
            raise RuntimeError(f"{path}: non-finite fields")
        # a static threshold field keeps its strength
        if g_before is None or not np.array_equal(fields["g"], g_before):
            strength, g_before = grid.strength(fields["g"]), fields["g"]
        drops.append(grid.drop(fields["p"]))
        strengths.append(strength)
    return times, np.array(drops), np.array(strengths)


def main():
    rg.CHI.mkdir(parents=True, exist_ok=True)
    for run in [Path(arg) for arg in sys.argv[1:]] or figure_runs():
        time, drop, strength = series(run)
        np.savez_compressed(rg.chi_file(run), time=time, drop=drop, strength=strength)
        print(f"{run}: {len(time)} checkpoints to t = {time[-1]:g}, chi = {drop[-1] / strength[-1]:.4f} at the end")


if __name__ == "__main__":
    main()
