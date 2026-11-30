#!/usr/bin/env python3
"""Check the Hollweg face flux, Yin–Yang seams, and finite-volume update."""

import argparse
import filecmp
import importlib.util
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
PATCHES = ("yin", "yang")


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def load_reader(source):
    path = source / "tools/python/amrvac_pytools/datfiles/reading/datfile_utilities.py"
    spec = importlib.util.spec_from_file_location("datfile_utilities", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(args, name, *, method="off", executable=None, explicit_off=False, angular_factor=1, radial_factor=1, steps=4, dt=1e-5):
    directory = args.output / name
    directory.mkdir()
    text = (HERE / "amrvac.par").read_text()
    text = text.replace(" it_max=4", f" it_max={steps}")
    text = text.replace(" domain_nx1=16", f" domain_nx1={16 * radial_factor}")
    text = text.replace(" domain_nx2=24", f" domain_nx2={24 * angular_factor}")
    text = text.replace(" domain_nx3=72", f" domain_nx3={72 * angular_factor}")
    if method != "off" or explicit_off:
        enabled = "F" if explicit_off or method == "localized-off" else "T"
        text = text.replace("&mhd_list\n", f"&mhd_list\n mhd_hollweg_heat_flux={enabled}\n")
    if method == "fixed-dt":
        text = text.replace(" dtpar=0.d0", f" dtpar={dt:.16e}")
    if method == "cfl-ltrac":
        text = text.replace("&mhd_list\n", "&mhd_list\n mhd_trac=T\n mhd_trac_type=2\n")
    (directory / "amrvac.par").write_text(text)
    command = [*args.mpiexec, "-np", str(args.ranks), str(executable or args.executable)]
    (directory / "command.sh").write_text(shlex.join(command) + "\n")
    mode = "localized" if method == "localized-off" else method
    env = dict(os.environ, AMRVAC_HOLLWEG_TEST=mode, AMRVAC_HOLLWEG_DT_CAP=f"{dt:.16e}", OMP_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
    with (directory / "run.log").open("w") as out, (directory / "run.err").open("w") as err:
        run_result = subprocess.run(command, cwd=directory, env=env, stdout=out, stderr=err, timeout=args.timeout)
    require(run_result.returncode == 0, f"{name} exited {run_result.returncode}. See {directory}")
    err_bytes = (directory / "run.err").stat().st_size
    require(err_bytes == 0, f"{name} wrote {err_bytes} bytes to stderr. See {directory}")
    with (directory / "run.log").open() as log:
        lines = [line.strip() for line in log if line.lstrip().startswith(("HOLLWEG SEAM", "Finished AMRVAC"))]
    require(sum(line.startswith("Finished AMRVAC") for line in lines) == 2, f"{name} incomplete shutdown")
    for patch in PATCHES:
        for i in range(steps + 1):
            path = directory / f"shell_{patch}{i:04d}.dat"
            require(path.with_suffix(".dat.yy.complete").is_file(), f"{name} missing paired checkpoint")
            require(path.stat().st_size > 0, f"{name} empty checkpoint")
    print(f"{name} passed, stderr {err_bytes} bytes", flush=True)
    return directory, lines


def snapshot(reader, path, iteration):
    with path.open("rb") as stream:
        head = reader.get_header(stream)
        levels, indices, offsets = reader.get_tree_info(stream)
        require(head["it"] == iteration and np.all(levels == 1), f"unexpected layout in {path}")
        shape = tuple(head["block_nx"])
        blocks = {}
        for index, offset in zip(indices, offsets):
            data = reader.get_single_block_data(stream, offset, (*shape, head["nw"]))
            require(np.isfinite(data).all(), f"nonfinite state in {path}, block {index}")
            require((data[..., 0] > 0).all() and (data[..., 4] > 0).all(), f"nonpositive state in {path}, block {index}")
            blocks[tuple(index)] = data
        return head, blocks


def volumes(head, key):
    # The fixture is geometrically stretched in r and uniform in theta and phi.
    start = (np.array(key) - 1) * head["block_nx"]
    face_fraction = [(start[d] + np.arange(head["block_nx"][d] + 1)) / head["domain_nx"][d]
                     for d in range(3)]
    radius = head["xmin"][0] * (head["xmax"][0] / head["xmin"][0])**face_fraction[0]
    theta = head["xmin"][1] + (head["xmax"][1] - head["xmin"][1]) * face_fraction[1]
    dphi = (head["xmax"][2] - head["xmin"][2]) / head["domain_nx"][2]
    volume = np.diff(radius**3)[:, None, None] / 3 * (-np.diff(np.cos(theta)))[None, :, None] * dphi
    return radius, volume


def conservation(reader, disabled, enabled, dt, radial_cells, profile_limit):
    results = {}
    for patch in PATCHES:
        file = f"shell_{patch}0001.dat"
        head, off = snapshot(reader, disabled / file, 1)
        other, on = snapshot(reader, enabled / file, 1)
        require(off.keys() == on.keys() and head["time"] == other["time"] == dt, f"{patch} snapshots differ")
        require(np.array_equal(head["domain_nx"], [radial_cells, 24, 72])
                and np.array_equal(head["domain_nx"], other["domain_nx"]), f"{patch} unexpected grid size")
        require(np.array_equal(head["xmin"], other["xmin"]) and np.array_equal(head["xmax"], other["xmax"])
                and head["xmin"][0] == 1 and head["xmax"][0] == 10, f"{patch} radial shell changed")
        budget = l1 = peak = leakage = reference_norm = difference_norm = 0.0
        for key, a in off.items():
            b = on[key]
            rad, vol = volumes(head, key)
            residual = (b[..., 4] - a[..., 4]) / dt
            v = np.where((rad > 3) & (rad < 7), 0.15 * np.sin(np.pi * (rad - 3) / 4)**4, 0)
            f = 1.5 * 1.05 * (1.2 / 2.3) * v * rad**2 / (rad**2 + 25)
            analytic = -np.diff(rad**2 * f) / (np.diff(rad**3) / 3)
            budget += np.sum(residual * vol)
            l1 += np.sum(np.abs(residual) * vol)
            peak = max(peak, np.max(np.abs(residual)))
            outside = (rad[1:] < 2) | (rad[:-1] > 9)
            leakage = max(leakage, np.max(np.abs(residual[outside]), initial=0))
            reference_norm += np.sum(analytic[:, None, None]**2 * vol)
            difference_norm += np.sum((residual - analytic[:, None, None])**2 * vol)
        require(peak > 1e-3, f"{patch} localized heat flux failed to move energy")
        budget_error = abs(budget) / l1
        profile_error = np.sqrt(difference_norm / reference_norm)
        require(budget_error < 5e-5, f"{patch} localized thermal-energy budget failed, relative error {budget_error}")
        require(profile_error < profile_limit, f"{patch} radial redistribution differs from the analytic divergence by {profile_error}")
        require(leakage < 2e-6 * peak, f"{patch} thermal-energy change leaked beyond the radial transport region")
        results[patch] = dict(relative_budget_error=budget_error, relative_profile_error=profile_error,
                              peak_energy_change_rate=peak, outside_peak_change_rate=leakage)
    return results


def seam(lines):
    matching = [line for line in lines if line.startswith("HOLLWEG SEAM")]
    require(len(matching) == 1, "expected one seam report with data from both patches")
    fields = matching[0].split()[2:]
    entries = [(int(fields[n]), float(fields[2 + n]), float(fields[4 + n])) for n in range(2)]
    return {patch: dict(count=data[0], rms=data[1], maximum=data[2]) for patch, data in zip(PATCHES, entries)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--baseline-exe", type=Path)
    parser.add_argument("--mpiexec", type=shlex.split, default=["mpirun"])
    parser.add_argument("--ranks", type=int, default=2)
    parser.add_argument("--timeout", type=int, default=120)
    parser.add_argument("--probe-only", action="store_true")
    args = parser.parse_args()
    args.executable = args.executable.resolve(strict=True)
    args.source = args.source.resolve(strict=True)
    args.output = args.output.resolve()
    if args.baseline_exe:
        args.baseline_exe = args.baseline_exe.resolve(strict=True)
    if args.source in args.output.parents or args.source in args.executable.parents or args.output == args.source:
        parser.error("build and run outside the source tree")
    if args.ranks < 2 or args.ranks % 2 != 0:
        parser.error("Yin–Yang requires a positive even number of ranks")
    args.output.mkdir(parents=True)
    report = {}

    if not args.probe_only and args.baseline_exe:
        baseline, _ = run(args, "baseline-off", executable=args.baseline_exe)
        for name, explicit in (("default-off", False), ("explicit-off", True)):
            disabled, _ = run(args, name, explicit_off=explicit)
            snapshots = sorted(baseline.glob("*.dat"))
            require(len(snapshots) == 10, "baseline does not contain five checkpoint pairs")
            for path in snapshots:
                require(filecmp.cmp(path, disabled / path.name, shallow=False),
                        f"{name} changed {path.name} with Hollweg disabled")
            report[name] = dict(bitwise_dat_matches=len(snapshots))

    _, low = run(args, "oblique-coarse", method="probe")
    _, high = run(args, "oblique-fine", method="probe", angular_factor=2, steps=2)
    report["seam_coarse"], report["seam_fine"] = seam(low), seam(high)
    for patch in PATCHES:
        a, b = report["seam_coarse"][patch], report["seam_fine"][patch]
        require(b["count"] > a["count"] > 0, f"{patch} seam sample count failed to grow")
        require(b["rms"] < 0.35 * a["rms"], f"{patch} seam RMS failed to converge, {a} -> {b}")
        b["rms_order"] = np.log2(a["rms"] / b["rms"])

    if not args.probe_only:
        reader = load_reader(args.source)
        for name, radial_cells, dt, profile_limit in (("coarse", 32, 1e-5, 0.45),
                                                       ("fine", 64, 1e-5, 0.20),
                                                       ("fine_half_dt", 64, 5e-6, 0.20)):
            options = dict(radial_factor=radial_cells // 16, steps=1, dt=dt)
            off, _ = run(args, f"localized-off-{name}", method="localized-off", **options)
            on, _ = run(args, f"localized-on-{name}", method="localized", **options)
            report[name] = conservation(reader, off, on, dt, radial_cells, profile_limit)
        report["radial_refinement"] = dict(coarse_cells=32, fine_cells=64, step=1e-5)
        for patch in PATCHES:
            coarse = report["coarse"][patch]["relative_profile_error"]
            fine = report["fine"][patch]["relative_profile_error"]
            half_step = report["fine_half_dt"][patch]["relative_profile_error"]
            require(fine < 0.7 * coarse, f"{patch} radial divergence failed to converge, {coarse} -> {fine}")
            require(abs(half_step - fine) < 0.05 * fine, f"{patch} profile error is sensitive to time step")
            report["radial_refinement"][patch] = dict(rms_order=np.log2(coarse / fine))
        fixed, _ = run(args, "fixed-dt", method="fixed-dt")
        report["fixed_dt_steps"] = {patch: snapshot(reader, fixed / f"shell_{patch}0004.dat", 4)[0]["time"]
                                    for patch in PATCHES}
        require(set(report["fixed_dt_steps"].values()) == {4e-5}, "fixed-dt GLM did not take four prescribed steps")
        cfl, _ = run(args, "cfl-ltrac", method="cfl-ltrac", dt=0)
        report["cfl_ltrac_times"] = {}
        for patch in PATCHES:
            times = [snapshot(reader, cfl / f"shell_{patch}{i:04d}.dat", i)[0]["time"] for i in range(5)]
            require(times[0] == 0 and np.all(np.diff(times) > 0), f"{patch} CFL times did not advance")
            report["cfl_ltrac_times"][patch] = times
        require(report["cfl_ltrac_times"]["yin"] == report["cfl_ltrac_times"]["yang"],
                "CFL and LTRAC patches disagree on accepted times")

    (args.output / "results.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
