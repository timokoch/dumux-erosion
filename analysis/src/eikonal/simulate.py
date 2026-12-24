# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the simulations the figures read, one directory per disorder realisation.

    python -m eikonal.simulate APP RUNS [SCENARIO ...] [--jobs N]

APP is the build directory of the executables, RUNS receives the run directories.
Input files and meshes are taken from the repository; data/heart.sh generates the cardiac
mesh. Every run writes record.json; realisations with a clean record are skipped.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import NamedTuple

REPO = Path(__file__).resolve().parents[3]
SURFACE_INPUT = "app/run_erosion_2d_in_3d.input"
FLAT_INPUT = "app/run_erosion_2d.input"


class Scenario(NamedTuple):
    """One geometry and forcing; ``name`` is the stem of its output files.

    The input file and the mesh are paths in the repository.
    """

    name: str
    executable: str
    input_file: str
    mesh: str | None
    realisations: int
    directory: str
    first_directory: str | None
    parameters: dict[str, str]

    def run_dir(self, root: Path, seed: int) -> Path:
        if seed == 0 and self.first_directory is not None:
            return root / self.first_directory
        return root / self.directory.format(seed=seed)


def _closed_surface(name: str, mesh: str, realisations: int) -> Scenario:
    return Scenario(name, "run_erosion_2d_in_3d", SURFACE_INPUT, mesh, realisations,
                    name + "_seed{seed}", name, {
                        "BoundaryConditions.Evaporation": "false",
                        "BoundaryConditions.RampUpTime": "10.0",
                        "BoundaryConditions.ObstacleType": "None",
                        "BoundaryConditions.FlowRate": "0.4",
                        "ModelParameters.CorrelationLength": "0.05",
                        "ModelParameters.FieldDiffusivity": "0.2",
                        "TimeLoop.CheckPointPeriod": "0.5s",
                        "TimeLoop.TEnd": "20.0s"})


SCENARIOS = {scenario.name: scenario for scenario in [
    _closed_surface("sphere", "app/sphere.msh", 11),
    _closed_surface("hyperbolic", "app/hyperbolic.msh", 4),
    _closed_surface("torus", "app/torus.msh", 4),
    Scenario("surface1", "run_erosion_2d_in_3d", SURFACE_INPUT, "app/surface.msh", 4,
             "surface1_seed{seed}", "surface1", {
                 "BoundaryConditions.Evaporation": "false",
                 "BoundaryConditions.RampUpTime": "10.0",
                 "BoundaryConditions.ObstacleType": "None",
                 "BoundaryConditions.FlowRate": "0.5",
                 "ModelParameters.CorrelationLength": "0.1",
                 "ModelParameters.FieldDiffusivity": "0.2",
                 "ModelParameters.InitialStddev": "0.2",
                 "LinearSolver.Iterations": "2000",
                 "TimeLoop.CheckPointPeriod": "0.5s",
                 "TimeLoop.TEnd": "20.0s"}),
    Scenario("heart", "run_erosion_2d_in_3d", SURFACE_INPUT, "data/heart.msh", 4,
             "heart_seed{seed}", None, {
                 "BoundaryConditions.Evaporation": "true",
                 "BoundaryConditions.PointSourcesStrength": "4 4",
                 "BoundaryConditions.PointSourcePositions":
                     "-14.6428 21.1399 37.5829 -23.9962 9.63808 23.1206",
                 "BoundaryConditions.RampUpTime": "40.0",
                 "BoundaryConditions.ObstacleType": "None",
                 "ModelParameters.CorrelationLength": "0.6",
                 "ModelParameters.FieldDiffusivity": "20.0",
                 "TimeLoop.CheckPointPeriod": "2.0s",
                 "TimeLoop.TEnd": "80.0s"}),
    Scenario("erosion2d", "run_erosion_2d", FLAT_INPUT, None, 8,
             "2d_seed{seed}", None, {"TimeLoop.CheckPointPeriod": "0.5s"}),
    Scenario("early", "run_erosion_2d", FLAT_INPUT, None, 8,
             "2d_early{seed}", None, {"TimeLoop.CheckPointPeriod": "0.1s",
                                       "TimeLoop.TEnd": "0.5s"}),
]}


def _git(*args: str) -> str:
    return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True,
                          check=True).stdout


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def untracked_sha256() -> str:
    """Hash of the names and contents of the untracked, non-ignored files of the repository."""
    digest = hashlib.sha256()
    names = _git("ls-files", "--others", "--exclude-standard", "-z").split("\0")
    for name in sorted(filter(None, names)):
        digest.update(f"{name}\0{_sha256(REPO / name)}\n".encode())
    return digest.hexdigest()


def source_state() -> dict[str, str | None]:
    """Commit and hashes of the changes to it; None for sources that are not a git clone, such as a release archive."""
    if not (REPO / ".git").exists():
        return {"commit": None, "uncommitted_diff_sha256": None, "untracked_sha256": None}
    return {"commit": _git("rev-parse", "HEAD").strip(),
            "uncommitted_diff_sha256": hashlib.sha256(_git("diff", "HEAD").encode()).hexdigest(),
            "untracked_sha256": untracked_sha256()}


def provenance(binary: Path, parameters: dict[str, str]) -> dict[str, object]:
    """Source state, binary and parameters of a run; refuses a binary older than its sources."""
    sources = [*(REPO / "app").glob("*.hh"), *(REPO / "app").glob("*.cc")]
    stale = [s.name for s in sources if s.stat().st_mtime > binary.stat().st_mtime]
    if stale:
        raise RuntimeError(f"{binary} is older than {stale}: rebuild before running")
    return {**source_state(),
            "binary": str(binary),
            "binary_sha256": _sha256(binary),
            "parameters": parameters,
            "started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}


def output_times(run_dir: Path, name: str) -> list[float]:
    collection = run_dir / f"{name}.pvd"
    if not collection.exists():
        return []
    return [float(t) for t in re.findall(r'timestep="([^"]+)"', collection.read_text())]


def end_time(scenario: Scenario) -> float:
    if "TimeLoop.TEnd" in scenario.parameters:
        return float(scenario.parameters["TimeLoop.TEnd"].rstrip("s"))
    match = re.search(r"^\s*TEnd\s*=\s*([0-9.eE+-]+)", (REPO / scenario.input_file).read_text(),
                      re.M)
    if match is None:
        raise ValueError(f"{scenario.input_file}: no end time")
    return float(match.group(1))


def command(binary: Path, scenario: Scenario, seed: int) -> tuple[list[str], dict[str, str]]:
    """Command line of one realisation, run next to its input file and mesh, and its parameters."""
    parameters = {"Problem.Name": scenario.name, "Problem.RandomSeed": str(seed),
                  **scenario.parameters}
    if scenario.mesh is not None:
        parameters["Grid.File"] = Path(scenario.mesh).name
    arguments = [str(binary), Path(scenario.input_file).name]
    for key, value in parameters.items():
        arguments += [f"-{key}", value]
    return arguments, parameters


def run(app: Path, root: Path, scenario: Scenario, seed: int) -> dict[str, object]:
    """Run one realisation in its directory and write record.json; returns the record."""
    run_dir = scenario.run_dir(root, seed)
    record_file = run_dir / "record.json"
    if record_file.exists() and json.loads(record_file.read_text())["ok"]:
        return json.loads(record_file.read_text())  # type: ignore[no-any-return]
    run_dir.mkdir(parents=True, exist_ok=True)
    for old in [*run_dir.glob(f"{scenario.name}-*.vt[ui]"), *run_dir.glob("*.pvd")]:
        old.unlink()
    for source in filter(None, (scenario.input_file, scenario.mesh)):
        shutil.copy(REPO / source, run_dir)
    arguments, parameters = command(app / scenario.executable, scenario, seed)
    record = provenance(app / scenario.executable, parameters)
    if scenario.mesh is not None:
        record["mesh_sha256"] = _sha256(run_dir / Path(scenario.mesh).name)
    with open(run_dir / "run.log", "w") as log:
        exit_code = subprocess.run(arguments, cwd=run_dir, stdout=log,
                                   stderr=subprocess.STDOUT).returncode

    times = output_times(run_dir, scenario.name)
    target = end_time(scenario)
    finished = "Simulation took" in (run_dir / "run.log").read_text(errors="replace")
    reached = bool(times) and abs(times[-1] - target) <= 1e-6 * max(1.0, target)
    record.update(exit_code=exit_code, finished=finished, num_output_files=len(times),
                  last_output_time=times[-1] if times else None, reached_end_time=reached,
                  ok=exit_code == 0 and finished and reached)
    record_file.write_text(json.dumps(record, indent=1))
    return record


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="eikonal.simulate", description=__doc__.split("\n")[0])
    parser.add_argument("app", type=Path, help="build directory holding the executables")
    parser.add_argument("runs", type=Path, help="directory receiving the run directories")
    parser.add_argument("scenarios", nargs="*", help=f"all by default; of {', '.join(SCENARIOS)}")
    parser.add_argument("--jobs", type=int, default=1, help="simulations run at the same time")
    args = parser.parse_args(argv)
    unknown = set(args.scenarios) - set(SCENARIOS)
    if unknown:
        parser.error(f"unknown scenarios: {', '.join(sorted(unknown))}")
    meshes = {SCENARIOS[name].mesh for name in (args.scenarios or SCENARIOS)}
    missing = sorted(mesh for mesh in meshes if mesh and not (REPO / mesh).is_file())
    if missing:
        parser.error(f"missing {', '.join(missing)}; data/heart.sh generates the cardiac mesh")

    cases = [(SCENARIOS[name], seed) for name in (args.scenarios or SCENARIOS)
             for seed in range(SCENARIOS[name].realisations)]

    def one(case: tuple[Scenario, int]) -> bool:
        scenario, seed = case
        record = run(args.app.resolve(), args.runs.resolve(), scenario, seed)
        print(scenario.run_dir(args.runs, seed), "ok" if record["ok"] else "FAILED", flush=True)
        return bool(record["ok"])

    with ThreadPoolExecutor(args.jobs) as pool:
        if not all(list(pool.map(one, cases))):
            raise SystemExit("some simulations failed; see their run.log and record.json")


if __name__ == "__main__":
    main()
