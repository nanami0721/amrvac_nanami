#!/usr/bin/env python3
"""Run fixed-grid Yin–Yang CT with parallel HTC, with and without Hollweg."""

import argparse
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
PATCHES = ("yin", "yang")
DT = 1e-5


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def run(args, name, *, enabled=True, scale=1, steps=4, dt=DT, restart=None, total=False):
    directory = args.output / name
    directory.mkdir()
    params = (HERE / "amrvac.par").read_text()
    for key, value in dict(it_max=steps, domain_nx2=24 * scale, domain_nx3=72 * scale,
                           dtpar=f"{dt:.16e}").items():
        params, count = re.subn(rf"(?m)^( {key}=).*$", lambda match: match[1] + str(value), params)
        require(count == 1, f"unexpected number of {key} settings")
    params = params.replace("&mhd_list\n", f"&mhd_list\n mhd_hollweg_heat_flux={'T' if enabled else 'F'}\n")
    if total:
        params = params.replace(" mhd_internal_e=T", " mhd_internal_e=F")
    (directory / "amrvac.par").write_text(params)
    command = [*args.mpiexec, "-np", str(args.ranks), str(args.executable)]
    if restart is not None:
        command += ["-if", str(restart)]
    (directory / "command.sh").write_text(shlex.join(command) + "\n")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    with (directory / "run.log").open("w") as out, (directory / "run.err").open("w") as err:
        process = subprocess.run(command, cwd=directory, env=env, stdout=out, stderr=err, timeout=args.timeout)
    require(process.returncode == 0, f"{name}: MPI exited {process.returncode}. See {directory}")
    stderr_bytes = (directory / "run.err").stat().st_size
    require(stderr_bytes == 0, f"{name}: {stderr_bytes} runtime stderr bytes. See {directory}")
    finished = 0
    probes = {}
    normal = 0.0
    with (directory / "run.log").open() as stream:
        for line in stream:
            if line.lstrip().startswith("Finished AMRVAC"):
                finished += 1
            if line.startswith("CT HOLLWEG FACE"):
                _, _, _, patch, direction, count, rms, maximum = line.split()
                probes[f"{PATCHES[int(patch)-1]}_{direction}"] = dict(count=int(count), rms=float(rms),
                                                                     maximum=float(maximum))
            if line.startswith("CT HOLLWEG NORMAL"):
                normal = float(line.split()[-1])
    require(finished == 2, f"{name}: incomplete patch shutdown")
    if restart is None:
        require(len(probes) == 6 and normal > 1e-7, f"{name}: incomplete or degenerate CT probe")
    return directory, dict(stderr_bytes=stderr_bytes, probes=probes, staggered_normal_correction=normal)


def divergence(header, blocks):
    peak = 0.0
    nx = header["block_nx"]
    lower, upper = header["xmin"], header["xmax"]
    dphi = (upper[2] - lower[2]) / header["domain_nx"][2]
    for key, faces in blocks.items():
        start = (np.array(key[1:]) - 1) * nx
        radial_fraction = (start[0] + np.arange(nx[0] + 1)) / header["domain_nx"][0]
        polar_fraction = (start[1] + np.arange(nx[1] + 1)) / header["domain_nx"][1]
        r = lower[0] * (upper[0] / lower[0])**radial_fraction
        theta = lower[1] + (upper[1] - lower[1]) * polar_fraction
        dcos = np.cos(theta[:-1]) - np.cos(theta[1:])
        radial_integral = (np.diff(r**2) / 2)[:, None, None]
        area = (r[:, None, None]**2 * dcos[None, :, None] * dphi,
                radial_integral * np.sin(theta)[None, :, None] * dphi,
                radial_integral * np.diff(theta)[None, :, None])
        volume = np.diff(r**3)[:, None, None] * dcos[None, :, None] * (dphi / 3)
        flux = sum(np.diff(field * surface, axis=axis) for axis, (field, surface) in enumerate(zip(faces, area)))
        peak = max(peak, float(np.max(np.abs(flux / volume))))
    return peak


def read_pair(directory, iteration, reader, common, snapshot_tools, step=None):
    fluid, faces, divb = {}, {}, {}
    for patch in PATCHES:
        paths = sorted(directory.glob(f"shell_{patch}[0-9][0-9][0-9][0-9].dat"))
        require(paths, f"{directory}: no {patch} snapshots")
        path = paths[-1] if step is None else directory / f"shell_{patch}{step:04d}.dat"
        require(path.with_suffix(".dat.yy.complete").is_file(), f"{path}: missing pair completion marker")
        header, data = common.snapshot(reader, path, iteration)
        face_header, staggered = snapshot_tools.read_faces(reader, path)
        require(face_header["it"] == header["it"] and len(data) == len(staggered), f"{path}: face layout differs")
        fluid[patch] = (header, data)
        faces[patch] = (face_header, staggered)
        divb[patch] = divergence(face_header, staggered)
    times = [header["time"] for header, _ in fluid.values()]
    require(times[0] == times[1] and max(divb.values()) < 1e-10, f"{directory}: patch time or divergence failed {divb}")
    return fluid, faces, divb, times[0]


def differences(a, b, field=None):
    maxima = {}
    for patch in PATCHES:
        head, left = a[patch]
        other, right = b[patch]
        require(left.keys() == right.keys() and head["w_names"] == other["w_names"], f"{patch}: inconsistent data layout")
        index = slice(None) if field is None else field
        maxima[patch] = float(max(np.max(np.abs(left[key][..., index] - right[key][..., index])) for key in left))
    return maxima


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=lambda p: Path(p).resolve(strict=True))
    parser.add_argument("source", type=lambda p: Path(p).resolve(strict=True))
    parser.add_argument("output", type=lambda p: Path(p).resolve())
    parser.add_argument("--mpiexec", type=shlex.split, default=["mpirun"])
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--timeout", type=int, default=180)
    args = parser.parse_args()
    if args.ranks < 2 or args.ranks % 2:
        parser.error("Yin–Yang requires a positive even number of ranks")
    if args.source in args.executable.parents or args.source in args.output.parents or args.output == args.source:
        parser.error("build and run outside the source tree")
    args.output.mkdir(parents=True)

    tests = args.source / "tests/yinyang"
    common = load_module("hollweg_fixture", tests / "hollweg/run.py")
    reader = common.load_reader(args.source)
    snapshot_tools = load_module("ct_snapshots", tests / "sts/ct/snapshots.py")
    result = {}

    def save():
        (args.output / "results.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")

    def execute(name, **kwargs):
        directory, report = run(args, name, **kwargs)
        result[name] = report
        save()
        print(f"{name} completed with empty stderr", flush=True)
        return directory

    def pair(name, path, iteration, **kwargs):
        fluid, faces, divb, time = read_pair(path, iteration, reader, common, snapshot_tools, **kwargs)
        result[name].setdefault("snapshots", {})[iteration] = dict(time=time, max_abs_divb=divb)
        save()
        return fluid, faces, time

    def face_difference(a, b):
        return {p: snapshot_tools.difference([a[p]], [b[p]]) for p in PATCHES}

    disabled = execute("disabled", enabled=False)
    enabled = execute("enabled")
    off0, off_faces0, _ = pair("disabled", disabled, 0, step=0)
    on0, on_faces0, _ = pair("enabled", enabled, 0, step=0)
    off4, off_faces4, t_off = pair("disabled", disabled, 4)
    on4, on_faces4, t_on = pair("enabled", enabled, 4)
    require(t_off == t_on and math.isclose(t_on, 4 * DT, abs_tol=1e-15), "prescribed step schedule changed")
    require(max(differences(off0, on0).values()) == 0 and max(face_difference(off_faces0, on_faces0).values()) == 0,
            "Hollweg toggle changed initial state")
    q = on0["yin"][0]["w_names"].index("q")
    result["dynamics"] = dict(internal_energy_on_off=differences(off4, on4, 4), qpar_on_off=differences(off4, on4, q),
                              qpar_evolved=differences(on0, on4, q), htc_qpar_evolved=differences(off0, off4, q),
                              face_motion=face_difference(on_faces0, on_faces4),
                              htc_face_motion=face_difference(off_faces0, off_faces4))
    save()
    require(all(min(measure.values()) > 1e-8 for measure in result["dynamics"].values()),
            f"one or both patches lacked measurable dynamics {result['dynamics']}")

    fine = execute("angular_fine", scale=2, steps=1)
    pair("angular_fine", fine, 1)
    for patch in PATCHES:
        for axis in (2, 3):
            key = f"{patch}_{axis}"
            coarse = result["enabled"]["probes"][key]
            higher = result["angular_fine"]["probes"][key]
            require(higher["count"] > coarse["count"] > 0 and higher["rms"] < 0.6 * coarse["rms"],
                    f"{key}: seam error did not converge {coarse} -> {higher}")
            higher["order"] = math.log2(coarse["rms"] / higher["rms"])
    save()

    pair("enabled", enabled, 2, step=2)
    restart = execute("restart", restart=enabled / "shell_{patch}0002.dat")
    resumed, resumed_faces, tr = pair("restart", restart, 4)
    result["restart_difference"] = dict(cell=differences(on4, resumed), face=face_difference(on_faces4, resumed_faces))
    save()
    require(tr == t_on and max(maxima[p] for maxima in result["restart_difference"].values() for p in PATCHES) < 5e-11,
            f"restart differs from uninterrupted integration {result['restart_difference']}")

    adaptive = execute("adaptive", steps=2, dt=0)
    times = [pair("adaptive", adaptive, i, step=i)[2] for i in range(3)]
    require(times[0] == 0 and np.all(np.diff(times) > 0), "adaptive timestep failed to advance")
    total = execute("parallel_htc_total_energy", enabled=False, total=True, steps=2)
    total0, total_faces0, _ = pair("parallel_htc_total_energy", total, 0, step=0)
    total2, total_faces2, _ = pair("parallel_htc_total_energy", total, 2)
    result["parallel_htc_total_energy"]["qpar_evolved"] = differences(total0, total2, q)
    result["parallel_htc_total_energy"]["face_motion"] = face_difference(total_faces0, total_faces2)
    require(min(result["parallel_htc_total_energy"]["qpar_evolved"].values()) > 1e-8, "total energy HTC did not evolve")
    save()
    print(f"Passed Yin–Yang CT Hollweg. Results in {args.output / 'results.json'}", flush=True)


if __name__ == "__main__":
    main()
