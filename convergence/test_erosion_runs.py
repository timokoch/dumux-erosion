# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later


import json
import subprocess
from pathlib import Path

import numpy as np
import pytest

import erosion_runs as er


def test_untracked_hash_follows_untracked_content_only(tmp_path):
    def git(*args):
        subprocess.run(["git", "-C", str(tmp_path), *args], check=True, capture_output=True)

    git("init", "-q")
    (tmp_path / "tracked.txt").write_text("a")
    (tmp_path / ".gitignore").write_text("ignored/\n")
    git("add", "tracked.txt", ".gitignore")
    git("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "init")
    (tmp_path / "driver.py").write_text("SEED = 0\n")
    first = er.untracked_sha256(str(tmp_path))

    (tmp_path / "ignored").mkdir()
    (tmp_path / "ignored" / "cache.pyc").write_bytes(b"\0")
    (tmp_path / "tracked.txt").write_text("b")
    assert er.untracked_sha256(str(tmp_path)) == first

    (tmp_path / "driver.py").write_text("SEED = 1\n")
    assert er.untracked_sha256(str(tmp_path)) != first
    (tmp_path / "driver.py").write_text("SEED = 0\n")
    assert er.untracked_sha256(str(tmp_path)) == first
    (tmp_path / "driver.py").rename(tmp_path / "other.py")
    assert er.untracked_sha256(str(tmp_path)) != first


def write_collection(run_dir, times):
    entries = "\n".join(f'    <DataSet timestep="{t:f}" group="" part="0" name="" file="erosion_2d-{k:05d}.vti"/>'
                        for k, t in enumerate(times))
    (run_dir / "erosion_2d.pvd").write_text(
        f'<?xml version="1.0"?>\n<VTKFile type="Collection" version="1.0">\n  <Collection>\n'
        f"{entries}\n  </Collection>\n</VTKFile>\n")


def test_a_run_whose_last_output_misses_the_end_time_has_not_reached_it(tmp_path):
    params = {"TimeLoop.TEnd": "62.0s"}
    write_collection(tmp_path, [1.55 * k for k in range(41)])
    assert er.last_output_time(tmp_path) == 62.0
    assert er.reached_end_time(tmp_path, params)
    write_collection(tmp_path, [1.55 * k for k in range(40)])
    assert er.last_output_time(tmp_path) == 60.45
    assert not er.reached_end_time(tmp_path, params)


def test_without_an_end_time_parameter_the_input_file_sets_it(tmp_path):
    write_collection(tmp_path, [0.0, er.end_time({})])
    assert er.reached_end_time(tmp_path, {})


def test_a_run_without_a_collection_has_not_reached_its_end_time(tmp_path):
    assert er.last_output_time(tmp_path) is None
    assert not er.reached_end_time(tmp_path, {"TimeLoop.TEnd": "1.0s"})


@pytest.mark.parametrize("exit_code, last_time", [(7, 1.0), (0, 0.5), (0, 1.0)])
def test_run_records_and_reports_failure(tmp_path, monkeypatch, exit_code, last_time):
    monkeypatch.setattr(er, "_provenance", lambda params: {"parameters": params})

    def simulate(command, *, cwd, stdout, stderr, env):
        stdout.write("Simulation took 0.01 seconds\n")
        er.write_vti(Path(cwd) / "erosion_2d-00000.vti", (0, 0), (1, 1),
                     {"phi": np.full((2, 2), 0.8)})
        write_collection(Path(cwd), [last_time])
        return subprocess.CompletedProcess(command, exit_code)

    monkeypatch.setattr(er.subprocess, "run", simulate)
    params = {"TimeLoop.TEnd": "1s"}
    ok = exit_code == 0 and last_time == 1.0
    if ok:
        assert er.run(tmp_path, params)["ok"]
    else:
        with pytest.raises(RuntimeError, match="simulation failed"):
            er.run(tmp_path, params)
    record = json.loads((tmp_path / "record.json").read_text())
    assert record["ok"] == ok
    assert record["exit_code"] == exit_code
    assert record["all_finite"]
