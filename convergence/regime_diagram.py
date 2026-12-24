# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

"""Run the simulations of the regime diagram on one disorder realisation.

    python regime_diagram.py list
    python regime_diagram.py run-one OUT INDEX

``tiles`` are the end states over flux capacitance and threshold relaxation rate. ``series``
(without capacitance) and ``early`` (the first part of the runs with capacitance) resolve the
evolution in time with frequent checkpoints. ``bottom`` is the largest capacitance at further
relaxation rates. Initial g equals the disordered solidity, so zero relaxation keeps the threshold static.
"""

import json
import os
import sys

import numpy as np

import erosion_runs as er

BINARY = os.path.join(er.REPO, "build-cmake", "app", "run_erosion_2d_mumps")
LOWER, UPPER = -5.0, 5.0
CELLS = 250
CORRELATION_LENGTH = 0.15
MEAN_SOLIDITY, STD_SOLIDITY = 0.8, 0.02
SMOOTHING_LENGTH = 0.05
FLOW_RATE, RAMP_UP_TIME, INFLOW_LENGTH = 0.5, 10.0, 0.4

CAPACITANCES = [0.0, 0.1, 1.0, 10.0, 100.0, 1000.0]
RATES = [100.0, 1.0, 0.1, 0.01, 0.0]
# Match the step count at C = 100 for the largest capacitance.
STEP_CAPS = {1000.0: 25.0}
# end times of tiles whose pattern still changes at the end of the map run; with its checkpoints, so that on one host
# the run repeats the map run up to that end
LONG_TILES = {(1000.0, 0.0): 240240.0}

SERIES_STEP = 0.25
# (end time, checkpoint period); the slow rate runs until its strength has fallen below one half
SERIES = {100.0: (200.0, 1.0), 1.0: (200.0, 1.0), 0.1: (200.0, 1.0), 0.01: (250.0, 1.25), 0.0: (200.0, 1.0)}
SERIES_END_TIME = 200.0
# fast rates are run again with a checkpoint at every time step of the ramp-up
FINE_START_RATES = [100.0, 1.0]
FINE_START = (6.0, 0.25)

# (end time, checkpoint period), to about four times the time the intact medium needs to reach its strength
EARLY = {0.1: (30.0, 0.2), 1.0: (60.0, 0.4), 10.0: (400.0, 2.5), 100.0: (3200.0, 20.0), 1000.0: (32000.0, 200.0)}
EARLY_OTHER = {(1000.0, 100.0): (7500.0, 50.0), (1000.0, 0.0): (30000.0, 200.0)}

BOTTOM_RATES = [10.0, 0.1, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6]
BOTTOM_END_TIME, BOTTOM_PERIOD = 1e5, 500.0


def gaussian_random_field(cells, correlation_length, seed):
    """Nodal field with covariance exp(-r^2 / (2 correlation_length^2)), zero mean, unit variance."""
    n = cells + 1
    h = (UPPER - LOWER) / cells
    padded = 1 << int(np.ceil(np.log2(n + 8 * correlation_length / h)))
    rng = np.random.default_rng(seed)
    k = 2 * np.pi * np.fft.fftfreq(padded, d=h)
    kx, ky = np.meshgrid(k, k)
    # white noise filtered with exp(-r^2 / correlation_length^2)
    transfer = np.exp(-0.25 * correlation_length**2 * (kx**2 + ky**2))
    field = np.fft.ifft2(np.fft.fft2(rng.standard_normal((padded, padded))) * transfer).real[:n, :n]
    return field / np.sqrt(np.sum(transfer**2)) * padded


def initial_solidity():
    field = gaussian_random_field(CELLS, CORRELATION_LENGTH, seed=0)
    return np.clip(MEAN_SOLIDITY + STD_SOLIDITY * field, 0.0, 1.0)


def end_time(capacitance, rate):
    # a slowly relaxing threshold keeps lowering after the channels have formed
    relaxation = 5.0 / rate if rate > 0 else 0.0
    return max(100.0 * max(1.0, capacitance) + 100.0, relaxation)


def max_time_step(capacitance):
    # the degradation time 1/k_b = 1 does not grow with C
    return STEP_CAPS.get(capacitance) or 0.25 * min(max(1.0, capacitance), 10.0)


def parameters(capacitance, rate, max_dt, t_end, period):
    return {
        "Grid.LowerLeft": f"{LOWER} {LOWER}",
        "Grid.UpperRight": f"{UPPER} {UPPER}",
        "Grid.Cells": f"{CELLS} {CELLS}",
        "TimeLoop.TEnd": f"{t_end}s",
        "TimeLoop.MaxTimeStepSize": f"{max_dt}s",
        "TimeLoop.CheckPointPeriod": f"{period}s",
        "ModelParameters.FluxCapacitance": capacitance,
        "ModelParameters.FieldRelaxationRate": rate,
        "ModelParameters.FieldDiffusivity": SMOOTHING_LENGTH**2 * rate,
        "BoundaryConditions.FlowRate": FLOW_RATE,
        "BoundaryConditions.RampUpTime": f"{RAMP_UP_TIME}s",
        "BoundaryConditions.InflowLength": INFLOW_LENGTH,
    }


def tile_name(capacitance, rate):
    cap = STEP_CAPS.get(capacitance)
    return f"C{capacitance:g}_kg{rate:g}" + (f"_dt{cap:g}" if cap else "")


def series_name(rate, t_end=SERIES_END_TIME):
    return f"kg{rate:g}" + ("" if t_end == SERIES_END_TIME else f"_t{t_end:g}")


def tile_run(capacitance, rate):
    """Directory of the run shown in a tile; at the largest capacitance a bottom-row run if one has its rate."""
    if capacitance == CAPACITANCES[-1] and rate in BOTTOM_RATES:
        return os.path.join("bottom", f"kg{rate:g}")
    if (capacitance, rate) in LONG_TILES:
        return os.path.join("tiles", tile_name(capacitance, rate) + f"_t{LONG_TILES[capacitance, rate]:g}")
    return os.path.join("tiles", tile_name(capacitance, rate))


def runs():
    """(directory, parameters) of every run."""
    out = []
    for capacitance in CAPACITANCES:
        for rate in RATES:
            if tile_run(capacitance, rate).startswith("tiles"):
                t_end = end_time(capacitance, rate)
                out.append((os.path.join("tiles", tile_name(capacitance, rate)),
                            parameters(capacitance, rate, max_time_step(capacitance), t_end, t_end / 40)))
    for rate, (t_end, period) in SERIES.items():
        out.append((os.path.join("series", series_name(rate, t_end)),
                    parameters(0.0, rate, SERIES_STEP, t_end, period)))
    for rate in FINE_START_RATES:
        out.append((os.path.join("series", series_name(rate, FINE_START[0])),
                    parameters(0.0, rate, SERIES_STEP, *FINE_START)))
    for capacitance in CAPACITANCES[1:]:
        for rate in RATES:
            t_end, period = EARLY_OTHER.get((capacitance, rate), EARLY[capacitance])
            out.append((os.path.join("early", f"C{capacitance:g}_kg{rate:g}"),
                        parameters(capacitance, rate, max_time_step(capacitance), t_end, period)))
    for rate in BOTTOM_RATES:
        out.append((os.path.join("bottom", f"kg{rate:g}"),
                    parameters(CAPACITANCES[-1], rate, max_time_step(CAPACITANCES[-1]), BOTTOM_END_TIME,
                               BOTTOM_PERIOD)))
    for (capacitance, rate), t_end in LONG_TILES.items():
        out.append((tile_run(capacitance, rate),
                    parameters(capacitance, rate, max_time_step(capacitance), t_end, end_time(capacitance, rate) / 40)))
    return out


def run_one(outdir, index):
    name, params = runs()[index]
    run_dir = os.path.join(outdir, name)
    record_file = os.path.join(run_dir, "record.json")
    if os.path.exists(record_file) and json.load(open(record_file))["ok"]:
        print(name, "already done")
        return
    phi = initial_solidity()
    h = (UPPER - LOWER) / CELLS
    fields = {"p": np.zeros_like(phi), "phi": phi, "g": phi.copy()}
    record = er.run(run_dir, params, fields, origin=(LOWER, LOWER), spacing=(h, h),
                    threads=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")), binary=BINARY)
    print(name, f"{record['time_step_retries']} retries", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "list":
        for i, (name, params) in enumerate(runs()):
            print(i, name, params["TimeLoop.TEnd"], params["TimeLoop.MaxTimeStepSize"])
    else:
        run_one(sys.argv[2], int(sys.argv[3]))
