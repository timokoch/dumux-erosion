# SPDX-FileCopyrightText: Copyright © Timo Koch
# SPDX-License-Identifier: GPL-3.0-or-later

"""Run the 2D erosion executable, record provenance and validate output."""

import glob
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import time

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
APP_SOURCES = os.path.join(REPO, "app")
BINARY = os.path.join(REPO, "build-cmake", "app", "run_erosion_2d")
INPUT_FILE = os.path.join(APP_SOURCES, "run_erosion_2d.input")


def permeability(phi):
    porosity = np.maximum(1.0 - np.asarray(phi, dtype=float), 1e-2)
    return porosity**3 / (1.0 - porosity) ** 2


def write_vti(path, origin, spacing, fields):
    """Write nodal fields of shape (ny, nx) as raw appended image data."""
    ny, nx = next(iter(fields.values())).shape
    header = [
        '<VTKFile type="ImageData" version="2.2" byte_order="LittleEndian" header_type="UInt64">',
        f'  <ImageData WholeExtent="0 {nx - 1} 0 {ny - 1} 0 0" Origin="{origin[0]!r} {origin[1]!r} 0" '
        f'Spacing="{spacing[0]!r} {spacing[1]!r} 0" Direction="1 0 0 0 1 0 0 0 0">',
        f'    <Piece Extent="0 {nx - 1} 0 {ny - 1} 0 0">',
        "      <PointData>",
    ]
    blobs, offset = [], 0
    for name, values in fields.items():
        assert values.shape == (ny, nx)
        data = np.ascontiguousarray(values, dtype="<f8").tobytes()
        header.append(
            f'        <DataArray Name="{name}" type="Float64" NumberOfComponents="1" '
            f'format="appended" offset="{offset}"/>'
        )
        blobs.append(np.uint64(len(data)).tobytes() + data)
        offset += len(blobs[-1])
    header += ["      </PointData>", "    </Piece>", "  </ImageData>", '  <AppendedData encoding="raw">', "   _"]
    with open(path, "wb") as f:
        f.write("\n".join(header).encode())
        f.write(b"".join(blobs))
        f.write(b"\n  </AppendedData>\n</VTKFile>\n")


def read_vti(path):
    """Return the nodal Float64 fields as arrays of shape (ny, nx)."""
    raw = open(path, "rb").read()
    head_end = raw.index(b"<AppendedData")
    header = raw[:head_end].decode()
    assert b'encoding="raw"' in raw[head_end : head_end + 40], "expected raw appended data"
    start = raw.index(b"_", head_end) + 1
    extent = [int(v) for v in re.search(r'WholeExtent="([^"]+)"', header).group(1).split()]
    nx, ny = extent[1] + 1, extent[3] + 1
    fields = {}
    for name, offset in re.findall(r'<DataArray Name="(\w+)" type="Float64"[^>]*offset="(\d+)\s*"', header):
        o = start + int(offset)
        nbytes = int(np.frombuffer(raw, dtype="<u8", count=1, offset=o)[0])
        values = np.frombuffer(raw, dtype="<f8", count=nbytes // 8, offset=o + 8)
        if values.size == nx * ny:
            fields[name] = values.reshape(ny, nx)
    return fields


def _git(*args, repo=REPO):
    return subprocess.run(["git", "-C", repo, *args], capture_output=True, text=True, check=True).stdout


def untracked_sha256(repo=REPO):
    """Hash untracked, non-ignored file names and contents."""
    digest = hashlib.sha256()
    for name in sorted(filter(None, _git("ls-files", "--others", "--exclude-standard", "-z", repo=repo).split("\0"))):
        with open(os.path.join(repo, name), "rb") as f:
            digest.update(f"{name}\0{hashlib.sha256(f.read()).hexdigest()}\n".encode())
    return digest.hexdigest()


def source_state(repo=REPO):
    """Commit and hashes of the changes to it; None for sources that are not a git clone, such as a release archive."""
    if not os.path.exists(os.path.join(repo, ".git")):
        return {"commit": None, "uncommitted_diff_sha256": None, "untracked_sha256": None}
    return {
        "commit": _git("rev-parse", "HEAD", repo=repo).strip(),
        "uncommitted_diff_sha256": hashlib.sha256(_git("diff", "HEAD", repo=repo).encode()).hexdigest(),
        "untracked_sha256": untracked_sha256(repo),
    }


def _provenance(params, binary):
    sources = glob.glob(os.path.join(APP_SOURCES, "*.hh")) + glob.glob(os.path.join(APP_SOURCES, "*.cc"))
    stale = [os.path.basename(s) for s in sources if os.path.getmtime(s) > os.path.getmtime(binary)]
    if stale:
        raise RuntimeError(f"binary is older than {stale}: rebuild before running")
    return {
        **source_state(),
        "host": socket.gethostname(),
        "binary": binary,
        "binary_sha256": hashlib.sha256(open(binary, "rb").read()).hexdigest(),
        "parameters": params,
        "started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }


def output_files(run_dir):
    files = glob.glob(os.path.join(run_dir, "*-[0-9]*.vti"))
    return sorted(files, key=lambda f: int(re.search(r"-(\d+)\.vti$", f).group(1)))


def last_output_time(run_dir):
    collections = glob.glob(os.path.join(run_dir, "*.pvd"))
    if len(collections) != 1:
        return None
    times = re.findall(r'timestep="([^"]+)"', open(collections[0]).read())
    return float(times[-1]) if times else None


def end_time(params):
    if "TimeLoop.TEnd" in params:
        return float(str(params["TimeLoop.TEnd"]).rstrip("s"))
    return float(re.search(r"^\s*TEnd\s*=\s*([0-9.eE+-]+)", open(INPUT_FILE).read(), re.M).group(1))


def reached_end_time(run_dir, params):
    """Whether the last output is at the end time, to the six decimals the .pvd prints."""
    last = last_output_time(run_dir)
    return last is not None and abs(last - end_time(params)) <= 1e-6 * max(1.0, end_time(params))


def run(run_dir, params, initial_fields=None, origin=None, spacing=None, threads=1, binary=BINARY):
    """Run a 2D executable in run_dir and write record.json; returns the record."""
    os.makedirs(run_dir, exist_ok=True)
    for old in glob.glob(os.path.join(run_dir, "*.vti")) + glob.glob(os.path.join(run_dir, "*.pvd")):
        os.remove(old)
    shutil.copy(INPUT_FILE, run_dir)
    params = dict(params)
    if initial_fields is not None:
        write_vti(os.path.join(run_dir, "initial.vti"), origin, spacing, initial_fields)
        params["Problem.ReadInitialSolutionFrom"] = "initial.vti"
    record = _provenance(params, binary)
    record["threads"] = threads

    command = [binary, os.path.basename(INPUT_FILE)]
    for key, value in params.items():
        command += [f"-{key}", str(value)]
    env = dict(os.environ, OMP_NUM_THREADS="1", DUMUX_NUM_THREADS=str(threads),
               OPENBLAS_NUM_THREADS=str(threads), MKL_NUM_THREADS=str(threads))
    with open(os.path.join(run_dir, "run.log"), "w") as log:
        exit_code = subprocess.run(command, cwd=run_dir, stdout=log, stderr=subprocess.STDOUT, env=env).returncode

    log_text = open(os.path.join(run_dir, "run.log"), errors="replace").read().replace("\r", "\n")
    files = output_files(run_dir)
    finite = bool(files) and all(np.isfinite(v).all() for f in files for v in read_vti(f).values())
    record.update(
        exit_code=exit_code,
        finished="Simulation took" in log_text,
        time_step_retries=log_text.count("Retrying with time step"),
        all_finite=finite,
        num_output_files=len(files),
        last_output_time=last_output_time(run_dir),
        reached_end_time=reached_end_time(run_dir, params),
        wall_seconds=float(m.group(1)) if (m := re.search(r"Simulation took ([\d.eE+-]+) seconds", log_text)) else None,
    )
    record["ok"] = exit_code == 0 and record["finished"] and finite and record["reached_end_time"]
    with open(os.path.join(run_dir, "record.json"), "w") as f:
        json.dump(record, f, indent=1)
    if not record["ok"]:
        raise RuntimeError(f"{run_dir}: simulation failed; see run.log and record.json")
    return record


def load(run_dir, index=-1):
    """Fields of one output file; refuses runs without a clean record."""
    record = json.load(open(os.path.join(run_dir, "record.json")))
    if not record["ok"]:
        raise RuntimeError(f"{run_dir}: run record is not ok")
    return read_vti(output_files(run_dir)[index])
