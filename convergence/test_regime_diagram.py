# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later


import os

import numpy as np

import regime_diagram as rd


def test_the_disorder_has_unit_variance_and_the_given_correlation_length():
    cells, length = 400, 0.15
    field = rd.gaussian_random_field(cells, length, seed=3)
    assert field.shape == (cells + 1, cells + 1)
    assert abs(field.std() - 1.0) < 0.05
    lag = round(length / ((rd.UPPER - rd.LOWER) / cells))
    for a, b in ((field[:, lag:], field[:, :-lag]), (field[lag:], field[:-lag])):
        assert abs(np.mean(a * b) / field.var() - np.exp(-0.5)) < 0.05


def test_the_disorder_depends_on_the_seed_only():
    assert np.array_equal(rd.gaussian_random_field(50, 0.15, 1), rd.gaussian_random_field(50, 0.15, 1))
    assert not np.array_equal(rd.gaussian_random_field(50, 0.15, 1), rd.gaussian_random_field(50, 0.15, 2))


def test_the_initial_solidity_is_a_solid_fraction_around_its_mean():
    phi = rd.initial_solidity()
    assert phi.shape == (rd.CELLS + 1, rd.CELLS + 1)
    assert 0.0 < phi.min() and phi.max() < 1.0
    assert abs(phi.mean() - rd.MEAN_SOLIDITY) < 0.005
    assert abs(phi.std() / rd.STD_SOLIDITY - 1.0) < 0.1


def test_every_run_has_its_own_directory_and_every_tile_a_run():
    names = [name for name, _ in rd.runs()]
    assert len(set(names)) == len(names)
    tiles = {rd.tile_run(capacitance, rate) for capacitance in rd.CAPACITANCES for rate in rd.RATES}
    assert len(tiles) == len(rd.CAPACITANCES) * len(rd.RATES) and tiles <= set(names)


def test_the_threshold_diffuses_over_the_smoothing_length_within_its_relaxation_time():
    for _, params in rd.runs():
        rate = params["ModelParameters.FieldRelaxationRate"]
        assert params["ModelParameters.FieldDiffusivity"] == rd.SMOOTHING_LENGTH**2 * rate


def test_series_runs_have_no_capacitance_and_resolve_the_ramp():
    for name, params in rd.runs():
        if name.startswith("series"):
            assert params["ModelParameters.FluxCapacitance"] == 0.0
            assert params["TimeLoop.MaxTimeStepSize"] == f"{rd.SERIES_STEP}s"
            assert float(params["TimeLoop.TEnd"].rstrip("s")) >= 0.5 * rd.RAMP_UP_TIME
    fine = dict(rd.runs())[os.path.join("series", "kg1_t6")]
    assert fine["TimeLoop.CheckPointPeriod"] == fine["TimeLoop.MaxTimeStepSize"]


def test_tiles_end_after_capacitive_charging_and_threshold_relaxation():
    for capacitance in rd.CAPACITANCES:
        for rate in rd.RATES:
            name = rd.tile_run(capacitance, rate)
            params = dict(rd.runs())[name]
            t_end = float(params["TimeLoop.TEnd"].rstrip("s"))
            assert t_end >= 100.0 * max(1.0, capacitance)
            assert rate == 0 or rate * t_end >= 5.0
            if name.startswith("tiles"):
                assert float(params["TimeLoop.CheckPointPeriod"].rstrip("s")) * 40 == rd.end_time(capacitance, rate)


def test_long_tiles_repeat_their_map_run_to_a_later_checkpoint_and_come_last():
    params = dict(rd.runs())
    for (capacitance, rate), t_end in rd.LONG_TILES.items():
        long = params[rd.tile_run(capacitance, rate)]
        tile = params[os.path.join("tiles", rd.tile_name(capacitance, rate))]
        assert {key for key in tile if tile[key] != long[key]} == {"TimeLoop.TEnd"}
        period = float(tile["TimeLoop.CheckPointPeriod"].rstrip("s"))
        assert t_end > rd.end_time(capacitance, rate) and (t_end / period).is_integer()
    names = [name for name, _ in rd.runs()]
    assert names[len(names) - len(rd.LONG_TILES):] == [rd.tile_run(*key) for key in rd.LONG_TILES]


def test_early_runs_differ_from_their_tile_only_in_end_time_and_checkpoints():
    params = dict(rd.runs())
    for capacitance in rd.CAPACITANCES[1:]:
        for rate in rd.RATES:
            early = params[os.path.join("early", f"C{capacitance:g}_kg{rate:g}")]
            tile = params[rd.tile_run(capacitance, rate)]
            assert {key for key in tile if tile[key] != early[key]} == {"TimeLoop.TEnd", "TimeLoop.CheckPointPeriod"}
            assert float(early["TimeLoop.TEnd"].rstrip("s")) < float(tile["TimeLoop.TEnd"].rstrip("s"))


def test_bottom_row_runs_differ_only_in_the_relaxation_rate():
    bottom = [params for name, params in rd.runs() if name.startswith("bottom")]
    assert len(bottom) == len(rd.BOTTOM_RATES)
    for params in bottom:
        assert params["ModelParameters.FluxCapacitance"] == rd.CAPACITANCES[-1]
        assert {key for key in params if params[key] != bottom[0][key]} <= {
            "ModelParameters.FieldRelaxationRate", "ModelParameters.FieldDiffusivity"}
