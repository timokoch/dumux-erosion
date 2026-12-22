# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later


import os
import re
import sys
import tempfile

import numpy as np

import erosion_runs as er

LENGTH = 10.0


def base_params(cells_x, cells_y):
    return {
        "Grid.LowerLeft": "-5 -5",
        "Grid.UpperRight": "5 5",
        "Grid.Cells": f"{cells_x} {cells_y}",
        "Newton.MaxRelativeShift": 1e-12,
        "LinearSolver.ResidualReduction": 1e-14,
    }


def run(workdir, name, phi, params):
    ny, nx = phi.shape
    fields = {"p": np.zeros_like(phi), "phi": phi, "g": np.full_like(phi, 0.8)}
    run_dir = os.path.join(workdir, name)
    record = er.run(run_dir, params, fields, origin=(-5.0, -5.0),
                    spacing=(LENGTH / (nx - 1), LENGTH / (ny - 1)))
    assert record["ok"], f"{name}: run failed, see {run_dir}/run.log"
    assert np.abs(er.load(run_dir)["phi"] - phi).max() < 1e-12, f"{name}: solidity changed"
    return run_dir


def test_relaxation(tmp_path):
    """Uniform medium, flux ramped to q0 over T: the gradient g obeys C g' + K g = q(t)."""
    k = er.permeability(0.8)
    capacitance = 2.0 * k
    rate = k / capacitance
    flow_rate, ramp, t_end = 1e-3, 1.0, 4.0
    q0 = flow_rate / LENGTH

    def exact_drop(t):
        during = q0 / (k * ramp) * (t - (1 - np.exp(-rate * t)) / rate)
        at_ramp = q0 / (k * ramp) * (ramp - (1 - np.exp(-rate * ramp)) / rate)
        after = q0 / k + (at_ramp - q0 / k) * np.exp(-rate * (t - ramp))
        return LENGTH * np.where(t <= ramp, during, after)

    phi = np.full((21, 5), 0.8)

    errors, steps = [], [0.1, 0.05, 0.025, 0.0125]
    for dt in steps:
        params = base_params(4, 20) | {
            "BoundaryConditions.InflowLength": LENGTH,
            "BoundaryConditions.OutflowLength": LENGTH,
            "BoundaryConditions.FlowRate": flow_rate,
            "BoundaryConditions.RampUpTime": f"{ramp}s",
            "TimeLoop.TEnd": f"{t_end}s",
            "TimeLoop.InitialTimeStepSize": f"{dt}s",
            "TimeLoop.MaxTimeStepSize": f"{dt}s",
            "TimeLoop.CheckPointPeriod": "1s",
            "ModelParameters.FluidCompressibility": 1e-10,
            "ModelParameters.FluxCapacitance": capacitance,
            "Newton.MaxRelativeShift": 1e-9,
        }
        run_dir = run(tmp_path, f"relaxation_dt{dt}", phi, params)
        log = open(os.path.join(run_dir, "run.log"), errors="replace").read().replace("\r", "\n")
        taken = [float(v) for v in re.findall(r"Time step \d+ done.*time step size: ([\d.eE+-]+)", log)]
        assert len(taken) == round(t_end / dt) and np.allclose(taken, dt, rtol=1e-4), f"nonconstant steps: {set(taken)}"
        files = er.output_files(run_dir)
        assert len(files) == 5, files
        drops = []
        for f in files:
            p = er.read_vti(f)["p"]
            assert np.abs(p - p.mean(axis=1, keepdims=True)).max() < 1e-9 * exact_drop(t_end)
            drops.append(p[0].mean() - p[-1].mean())
        exact = exact_drop(np.arange(5.0))

        gradient, euler = 0.0, [0.0]
        for n in range(1, round(t_end / dt) + 1):
            gradient = (capacitance / dt * gradient + q0 * min(1.0, n * dt / ramp)) / (k + capacitance / dt)
            if n % round(1.0 / dt) == 0:
                euler.append(LENGTH * gradient)
        assert np.abs(np.array(drops)[1:] / np.array(euler)[1:] - 1).max() < 1e-6, (drops, euler)
        errors.append(np.abs(np.array(drops)[1:] / exact[1:] - 1).max())
    orders = np.log2(np.array(errors[:-1]) / np.array(errors[1:]))
    print(f"relaxation: relative errors {['%.3e' % e for e in errors]}, orders in dt {orders.round(2)}")
    assert errors[-1] < 2e-2
    assert (np.abs(orders - 1.0) < 0.15).all(), orders


def heterogeneous_solidity(nodes):
    """Smooth solidity around 0.8 without a symmetry of the square."""
    x, y = np.meshgrid(np.linspace(0.0, 1.0, nodes), np.linspace(0.0, 1.0, nodes))
    return 0.8 + 0.05 * np.sin(7 * x + 2 * y) * np.cos(5 * y - 3 * x)


def test_steady_state_independent_of_capacitance(tmp_path):
    """Heterogeneous medium, point source: the long-time pressure does not depend on C."""
    phi = heterogeneous_solidity(51)
    fields = {}
    for capacitance in (0.0, 0.0125):
        params = base_params(50, 50) | {
            "BoundaryConditions.FlowRate": 1e-4,
            "BoundaryConditions.RampUpTime": "1s",
            "TimeLoop.TEnd": "80s",
            "TimeLoop.MaxTimeStepSize": "2s",
            "TimeLoop.CheckPointPeriod": "80s",
            "ModelParameters.FluxCapacitance": capacitance,
        }
        p = er.load(run(tmp_path, f"steady_C{capacitance}", phi, params))["p"]
        fields[capacitance] = p - p.mean()
    reference = fields[0.0]
    difference = np.abs(fields[0.0125] - reference).max() / (reference.max() - reference.min())
    print(f"steady state: relative pressure difference between C = 0.0125 and C = 0: {difference:.2e}")
    assert reference.max() - reference.min() > 0
    assert difference < 1e-7


if __name__ == "__main__":
    workdir = sys.argv[1] if len(sys.argv) > 1 else tempfile.mkdtemp(prefix="erosion_capacitance_")
    print("run directories in", workdir)
    test_relaxation(workdir)
    test_steady_state_independent_of_capacitance(workdir)
    print("all tests passed")
