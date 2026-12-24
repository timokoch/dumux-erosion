# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later


import json
import os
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


def test_the_source_state_names_the_commit_only_in_a_git_clone(tmp_path):
    def git(*args):
        return subprocess.run(["git", "-C", str(tmp_path), *args], check=True, capture_output=True, text=True).stdout

    git("init", "-q")
    git("-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "init", "--allow-empty")
    assert er.source_state(str(tmp_path))["commit"] == git("rev-parse", "HEAD").strip()

    archive = tmp_path / "archive"
    archive.mkdir()
    assert set(er.source_state(str(archive)).values()) == {None}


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
    monkeypatch.setattr(er, "_provenance", lambda params, binary: {"parameters": params})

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


def test_run_starts_and_records_the_given_executable(tmp_path, monkeypatch):
    monkeypatch.setattr(er, "_provenance", lambda params, binary: {"parameters": params, "binary": binary})
    started = []

    def simulate(command, *, cwd, stdout, stderr, env):
        started.append((command[0], env["DUMUX_NUM_THREADS"], env["OPENBLAS_NUM_THREADS"], env["OMP_NUM_THREADS"]))
        stdout.write("Simulation took 0.01 seconds\n")
        er.write_vti(Path(cwd) / "erosion_2d-00000.vti", (0, 0), (1, 1), {"phi": np.full((2, 2), 0.8)})
        write_collection(Path(cwd), [1.0])
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(er.subprocess, "run", simulate)
    record = er.run(tmp_path, {"TimeLoop.TEnd": "1s"}, threads=3, binary="/opt/app/run_erosion_2d_mumps")
    assert started == [("/opt/app/run_erosion_2d_mumps", "3", "3", "1")]
    assert record["binary"] == "/opt/app/run_erosion_2d_mumps" and record["threads"] == 3


def test_the_record_names_the_host(tmp_path, monkeypatch):
    binary = tmp_path / "run_erosion_2d_mumps"
    binary.write_bytes(b"")
    monkeypatch.setattr(er, "_git", lambda *args, repo=None: "")
    monkeypatch.setattr(er.socket, "gethostname", lambda: "pollux")
    assert er._provenance({}, str(binary))["host"] == "pollux"


def test_a_binary_older_than_the_model_sources_is_refused(tmp_path):
    binary = tmp_path / "run_erosion_2d_mumps"
    binary.write_bytes(b"")
    os.utime(binary, (0, 0))
    with pytest.raises(RuntimeError, match="older than"):
        er._provenance({}, str(binary))
