# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

"""Every scenario of the driver script finds its files."""

from pathlib import Path

import pytest

from run_scenario import SCENARIOS, parameters

APP = Path(__file__).parent
FOLDERS = (APP, APP.parent / "data")
FILES = ("Grid.File", "BoundaryConditions.JsonObstacleFile")
STORED_SOLUTION = "Problem.ReadInitialSolutionFrom"


def stored_or_generated(path):
    return path.is_file() or path.with_suffix(".sh").is_file()


@pytest.mark.parametrize("name", SCENARIOS)
def test_the_files_of_a_scenario_or_their_scripts_exist(name):
    scenario = SCENARIOS[name]
    assert (APP / scenario["ParameterFile"]).is_file()
    for key in FILES:
        file = scenario["Parameters"].get(key)
        assert file is None or any(stored_or_generated(folder / Path(file).name) for folder in FOLDERS)


RESTARTED = [name for name, s in SCENARIOS.items() if STORED_SOLUTION in s["Parameters"]]


@pytest.mark.parametrize("name", RESTARTED)
def test_a_stored_solution_is_the_last_output_of_another_scenario(name):
    source, step = Path(SCENARIOS[name]["Parameters"][STORED_SOLUTION]).stem.rsplit("-", 1)
    run = SCENARIOS[source]["Parameters"]
    assert run["Problem.Name"] == source
    t_end, period = (float(run[f"TimeLoop.{key}"].rstrip("s")) for key in ("TEnd", "CheckPointPeriod"))
    assert int(step) * period == t_end


@pytest.mark.parametrize("num_processes, file", [(1, "3d_flow_q0.6-00010.vti"), (8, "3d_flow_q0.6-00010.pvti")])
def test_the_stored_solution_has_the_file_type_of_the_run(num_processes, file):
    assert parameters("3d_obstacle_ball", num_processes)[STORED_SOLUTION] == file
