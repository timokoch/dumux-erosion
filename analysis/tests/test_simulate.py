# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from eikonal import simulate
from eikonal.simulate import SCENARIOS, Scenario, command, end_time, output_times, run


def test_the_first_realisation_of_a_closed_surface_lives_in_the_unsuffixed_directory(
        tmp_path: Path) -> None:
    assert SCENARIOS["sphere"].run_dir(tmp_path, 0) == tmp_path / "sphere"
    assert SCENARIOS["sphere"].run_dir(tmp_path, 3) == tmp_path / "sphere_seed3"
    assert SCENARIOS["heart"].run_dir(tmp_path, 0) == tmp_path / "heart_seed0"
    assert SCENARIOS["erosion2d"].run_dir(tmp_path, 2) == tmp_path / "2d_seed2"
    assert SCENARIOS["early"].run_dir(tmp_path, 2) == tmp_path / "2d_early2"


def test_no_two_realisations_share_a_directory(tmp_path: Path) -> None:
    directories = [scenario.run_dir(tmp_path, seed) for scenario in SCENARIOS.values()
                   for seed in range(scenario.realisations)]
    assert len(set(directories)) == len(directories) == 43


def test_input_files_and_meshes_or_their_scripts_exist_in_the_repository() -> None:
    for scenario in SCENARIOS.values():
        assert (simulate.REPO / scenario.input_file).is_file()
        if scenario.mesh is not None:
            mesh = simulate.REPO / scenario.mesh
            assert mesh.is_file() or mesh.with_suffix(".sh").is_file()


def test_a_missing_mesh_is_reported_before_the_first_run(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
        capsys: pytest.CaptureFixture[str]) -> None:
    monkeypatch.setattr(simulate, "REPO", tmp_path)
    with pytest.raises(SystemExit):
        simulate.main([str(tmp_path), str(tmp_path / "runs"), "early", "heart"])
    assert "missing data/heart.msh" in capsys.readouterr().err
    assert not (tmp_path / "runs").exists()


def test_the_command_names_the_realisation_and_the_local_copies(tmp_path: Path) -> None:
    arguments, parameters = command(tmp_path / "run_erosion_2d_in_3d", SCENARIOS["torus"], 2)
    assert arguments[:2] == [str(tmp_path / "run_erosion_2d_in_3d"), "run_erosion_2d_in_3d.input"]
    assert parameters["Problem.Name"] == "torus"
    assert parameters["Problem.RandomSeed"] == "2"
    assert parameters["Grid.File"] == "torus.msh"
    passed = dict(zip(arguments[2::2], arguments[3::2]))
    assert passed == {f"-{key}": value for key, value in parameters.items()}


def test_the_end_time_falls_back_to_the_input_file() -> None:
    assert end_time(SCENARIOS["early"]) == 0.5
    assert end_time(SCENARIOS["erosion2d"]) == 50.0
    assert end_time(SCENARIOS["heart"]) == 80.0


def test_the_checkpoint_period_divides_the_run_into_the_checkpoints_the_analysis_reads() -> None:
    for name, checkpoints in {"sphere": 41, "torus": 41, "surface1": 41, "heart": 41,
                              "erosion2d": 101, "early": 6}.items():
        period = float(SCENARIOS[name].parameters["TimeLoop.CheckPointPeriod"].rstrip("s"))
        assert end_time(SCENARIOS[name]) / period + 1 == checkpoints


def test_untracked_hash_follows_untracked_content_only(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    def git(*args: str) -> None:
        subprocess.run(["git", "-C", str(tmp_path), *args], check=True, capture_output=True)

    monkeypatch.setattr(simulate, "REPO", tmp_path)
    git("init", "-q")
    (tmp_path / "tracked.txt").write_text("a")
    (tmp_path / ".gitignore").write_text("ignored/\n")
    git("add", "tracked.txt", ".gitignore")
    git("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "init")
    (tmp_path / "driver.py").write_text("SEED = 0\n")
    first = simulate.untracked_sha256()

    (tmp_path / "ignored").mkdir()
    (tmp_path / "ignored" / "cache.pyc").write_bytes(b"\0")
    (tmp_path / "tracked.txt").write_text("b")
    assert simulate.untracked_sha256() == first

    (tmp_path / "driver.py").write_text("SEED = 1\n")
    assert simulate.untracked_sha256() != first


def test_the_source_state_names_the_commit_only_in_a_git_clone(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    def git(*args: str) -> str:
        return subprocess.run(["git", "-C", str(tmp_path), *args], check=True, capture_output=True, text=True).stdout

    git("init", "-q")
    git("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "init", "--allow-empty")
    monkeypatch.setattr(simulate, "REPO", tmp_path)
    assert simulate.source_state()["commit"] == git("rev-parse", "HEAD").strip()

    archive = tmp_path / "archive"
    archive.mkdir()
    monkeypatch.setattr(simulate, "REPO", archive)
    assert set(simulate.source_state().values()) == {None}


def test_a_binary_older_than_its_sources_is_refused(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(simulate, "REPO", tmp_path)
    binary = tmp_path / "run"
    binary.write_text("")
    os.utime(binary, (0, 0))
    (tmp_path / "app").mkdir()
    (tmp_path / "app" / "model.hh").write_text("")
    with pytest.raises(RuntimeError, match="older than \\['model.hh'\\]"):
        simulate.provenance(binary, {})


SCRIPT = """#!/bin/sh
echo "$@" > arguments.txt
printf '<DataSet timestep="0.000000"/>\\n<DataSet timestep="%s"/>\\n' {last} > flat.pvd
echo "Simulation took 0.01 seconds"
exit {code}
"""


@pytest.mark.parametrize("code, last, ok", [(0, "2.000000", True), (0, "1.500000", False),
                                            (3, "2.000000", False)])
def test_a_run_is_recorded_and_clean_only_if_it_reached_its_end_time(
        tmp_path: Path, monkeypatch: pytest.MonkeyPatch, code: int, last: str, ok: bool) -> None:
    repo, app, runs = tmp_path / "repo", tmp_path / "build", tmp_path / "runs"
    (repo / "app").mkdir(parents=True)
    (repo / "app" / "flat.input").write_text("[TimeLoop]\nTEnd = 2.0s\n")
    app.mkdir()
    (app / "flat").write_text(SCRIPT.format(last=last, code=code))
    (app / "flat").chmod(0o755)
    monkeypatch.setattr(simulate, "REPO", repo)
    monkeypatch.setattr(simulate, "provenance",
                        lambda binary, parameters: {"parameters": parameters})
    scenario = Scenario("flat", "flat", "app/flat.input", None, 1, "flat{seed}", None,
                        {"TimeLoop.CheckPointPeriod": "2.0s"})

    record = run(app, runs, scenario, 4)
    assert record == json.loads((runs / "flat4" / "record.json").read_text())
    assert record["ok"] is ok
    assert record["exit_code"] == code
    assert record["last_output_time"] == float(last)
    assert output_times(runs / "flat4", "flat") == [0.0, float(last)]
    assert "-Problem.RandomSeed 4" in (runs / "flat4" / "arguments.txt").read_text()
    assert (runs / "flat4" / "flat.input").exists()

    (app / "flat").write_text(SCRIPT.format(last="0.000000", code=9))
    assert run(app, runs, scenario, 4)["ok"] is ok
    assert (run(app, runs, scenario, 4)["exit_code"] == code) is ok
