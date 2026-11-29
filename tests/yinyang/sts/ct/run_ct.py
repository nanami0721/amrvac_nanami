#!/usr/bin/env python3
"""Run Yin–Yang CT conduction controls, time integrators, and restarts."""

import argparse
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import analyze
import run as common

import snapshots

require = common.require
EXPLICIT_DT = 5e-6


def params(settings):
    text = (HERE / "amrvac.par").read_text()
    for key, value in settings.items():
        text, count = re.subn(rf"(?m)^( {key}=).*$",
                              lambda match: match[1] + common.fortran(value), text)
        require(count == 1, f"unknown or repeated parameter {key}")
    return text


def ct_steps(log, sts_steps, name):
    history = []
    with log.open() as stream:
        for line in stream:
            if not line.startswith("CT STS "):
                continue
            _, _, it, divb, emf, stage_min, stage_max = line.split()
            history.append(dict(iteration=int(it), divb=float(divb), emf=float(emf),
                                stage_min=int(stage_min), stage_max=int(stage_max)))
    require(len(history) == len(sts_steps), f"{name}: CT history is incomplete")
    for row, thermal in zip(history, sts_steps):
        expected = 3 * (row["iteration"] - history[0]["iteration"])
        require(row["iteration"] == thermal["iteration"] and row["stage_min"] == row["stage_max"] == expected,
                f"{name}: CT RK stage schedule disagrees with accepted steps")
    require(max(row["divb"] for row in history) < 1e-10, f"{name}: finite-volume divergence grew")
    require(history[-1]["emf"] > 1e-12, f"{name}: CT EMFs were inactive")
    return history


class Suite:
    def __init__(self, args):
        self.args = args
        self.reader = analyze.reader(args.source)
        self.report = {}

    def save(self):
        (self.args.workdir / "results.json").write_text(json.dumps(self.report, indent=2, allow_nan=False) + "\n")

    def run(self, name, *, tc=True, internal=False, method=1, cycles=5, dt=3e-4, levels=1,
            start=-1, coarsen=-1, stop=180, restart=None):
        directory = self.args.workdir / name
        directory.mkdir()
        applications = 2
        text = params(dict(mhd_thermal_conduction=tc, sts_method=method, sts_ncycles=cycles,
                           refine_max_level=levels, it_max=stop))
        text = text.replace("&mhd_list\n", f"&mhd_list\n mhd_internal_e={common.fortran(internal)}\n")
        text += (f"\n&ct_sts_test\n test_dt={common.fortran(dt)}\n refine_start={start}\n"
                 f" coarsen_start={coarsen}\n/\n")
        (directory / "amrvac.par").write_text(text)

        command = [*self.args.mpiexec, "-np", str(self.args.ranks), str(self.args.executable)]
        if restart is not None:
            command += ["-if", str(restart)]
        (directory / "command.sh").write_text(shlex.join(command) + "\n")
        logs = directory
        launch_logs = directory
        if self.args.memory_guard is not None:
            logs = directory / "memory"
            launch_logs = directory / "launcher"
            launch_logs.mkdir()
            command = [sys.executable, str(self.args.memory_guard), "--out", str(logs),
                       "--limit-mib", str(self.args.memory_mib), "--timeout-seconds",
                       str(self.args.timeout), "--", *command]
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
        with (launch_logs / "command.log").open("w") as out, (launch_logs / "command.err").open("w") as err:
            process = subprocess.run(command, cwd=directory, env=env, stdout=out, stderr=err,
                                     timeout=self.args.timeout + (15 if self.args.memory_guard else 0))
        require(process.returncode == 0, f"{name}: MPI exited {process.returncode}. See {logs}")
        require((logs / "command.err").stat().st_size == 0, f"{name}: runtime stderr in {logs}")
        rows, finished, exchanges = common.read_steps(logs / "command.log")
        require(finished == 2 and len(rows) >= 2, f"{name}: incomplete MPI shutdown or step history")
        if tc:
            common.check_steps(rows, method, cycles, dt, False, applications)
            expected = {"level-one": 0, "mixed": 0}
            for row in rows[:-1]:
                expected["mixed" if any(row["fine"]) else "level-one"] += applications * (row["stages"] + 1)
            for label, count in expected.items():
                require(exchanges.get(label, [0, 0]) == [count, count],
                        f"{name}: {label} measured energy exchanges {exchanges.get(label)}, expected {count} on every rank")
        else:
            require(not exchanges, f"{name}: energy-only exchanges with conduction disabled")
        require(common.patch_log(directory / "sts_yin.log") == common.patch_log(directory / "sts_yang.log"),
                f"{name}: patch timestep histories disagree")
        ct_history = ct_steps(logs / "command.log", rows, name)
        initial, final = analyze.load(self.reader, directory, internal=internal, restart=restart)
        start_faces, end_faces = snapshots.load(self.reader, directory, restart)
        header = final[0][0]
        for saved, step in ((initial[0][0], rows[0]), (header, rows[-1])):
            require(saved["it"] == step["iteration"] and math.isclose(saved["time"], step["time"], abs_tol=1e-15),
                    f"{name}: snapshot timestep differs from accepted history")
        if stop == 180:
            require(math.isclose(header["time"], common.TIME, abs_tol=1e-10), f"{name}: target time missed")
        divb = [snapshots.divergence(data, analyze.state_axes) for data in (start_faces, end_faces)]
        require(max(divb) < 1e-10, f"{name}: independent DAT face-flux divergence {divb}")
        first, last = [analyze.integral(data, internal=internal) for data in (initial, final)]
        drift = last["energy"] / first["energy"] - 1
        require(abs(drift) < 2e-5, f"{name}: shell energy drift {drift}")
        self.report[name] = dict(steps=rows, ct=ct_history, dat_divb=divb, exchanges=exchanges,
                                 energy_drift=drift, max_stages=max(row.get("stages", 0) for row in rows),
                                 caps=sum(row.get("capped", False) for row in rows))
        self.save()
        print(f"{name} complete at iteration {header['it']}, t={header['time']:.8g}", flush=True)
        return initial, final, start_faces, end_faces

    def compare_integrators(self, layout, options):
        _, control, _, _ = self.run(f"{layout}_no_tc", tc=False, dt=1e-4, **options)
        initial, explicit, initial_faces, reference_faces = self.run(
            f"{layout}_explicit", cycles=1, dt=EXPLICIT_DT, **options
        )
        reference = self.report[f"{layout}_explicit"]
        require(reference["max_stages"] == 1 and reference["caps"] == 0,
                f"{layout}: reference is not the prescribed one-stage explicit step")
        signal = analyze.differences(control, explicit)
        require(signal["seam_max"] > 1e-4, f"{layout}: no measurable conduction signal at the seam")
        face_motion = snapshots.difference(initial_faces, reference_faces)
        require(face_motion > 1e-8, f"{layout}: reference magnetic faces did not evolve")
        self.report[f"{layout}_reference_signal"] = dict(temperature=signal, staggered_field_max=face_motion)
        if options:
            coverage = analyze.seam_coverage(initial)
            self.report["mixed_seam"] = coverage
            require(coverage[0][0] > 0 and coverage[1][1] > 0, f"missing bidirectional mixed-level seam: {coverage}")
        for method in (1, 2):
            for internal in (False, True):
                name = f"{layout}_sts{method}_{'internal' if internal else 'total'}"
                cycles = 4 if options else 5
                _, final, _, faces = self.run(name, method=method, internal=internal, cycles=cycles, **options)
                rows = self.report[name]["steps"]
                require(self.report[name]["max_stages"] > 1, f"{name}: no multistage conduction")
                if options:
                    require(any(row.get("capped") and row["fine"][0] > 0 and row["fine"][1] == 0
                                and row["limits"][1] > 1.5 * row["limits"][0] for row in rows),
                            f"{name}: no asymmetric multistage step cap")
                error = analyze.differences(final, explicit)
                error["staggered_field_max"] = snapshots.difference(faces, reference_faces)
                self.report[f"{name}_error"] = error
                self.save()
                require(error["rms"] < 3e-5 and error["seam_max"] < 2e-4
                        and error["staggered_field_max"] < 0.005 * face_motion,
                        f"{name}: disagreement with explicit reference {error}")

    def fixed(self):
        self.compare_integrators("fixed", {})

    def mixed(self):
        self.compare_integrators("mixed", dict(levels=2, start=0))

    def restart(self):
        plan = dict(levels=2, start=1, coarsen=4, dt=8e-5, cycles=3, internal=True)
        _, full, _, full_faces = self.run("regrid", **plan)
        _, checkpoint, _, _ = self.run("checkpoint", stop=3, **plan)
        require(any(key[0] > 1 for key in checkpoint[0][1]), "restart checkpoint has no fine Yin blocks")
        directory = self.args.workdir / "checkpoint"
        filename = sorted(directory.glob("sts_yin[0-9][0-9][0-9][0-9].dat"))[-1].name
        _, resumed, _, resumed_faces = self.run("resumed", restart=directory / filename.replace("_yin", "_{patch}"),
                                                **plan)
        rows = self.report["regrid"]["steps"]
        require(not any(rows[0]["fine"]) and not any(rows[-1]["fine"])
                and any(row["fine"][0] > 0 for row in rows[1:-1]), "dynamic regrid did not refine and coarsen")
        require(self.report["resumed"]["steps"][0]["iteration"] == 3, "incorrect restart iteration")
        error = analyze.differences(full, resumed, "state")
        error["staggered_field_max"] = snapshots.difference(full_faces, resumed_faces)
        self.report["restart_error"] = error
        self.save()
        require(max(error["max"], error["staggered_field_max"]) < 5e-11, f"restart discrepancy {error}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("executable", "source"):
        parser.add_argument(argument, type=lambda value: Path(value).resolve(strict=True))
    parser.add_argument("workdir", type=lambda value: Path(value).resolve())
    parser.add_argument("--group", choices=("fixed", "mixed", "restart"), action="append")
    parser.add_argument("--ranks", type=int, default=4)
    parser.add_argument("--mpiexec", type=shlex.split, default=["mpirun"])
    parser.add_argument("--timeout", type=float, default=480)
    parser.add_argument("--memory-guard", type=lambda value: Path(value).resolve(strict=True))
    parser.add_argument("--memory-mib", type=float, default=2048)
    args = parser.parse_args()
    if args.ranks < 2 or args.ranks % 2:
        parser.error("Yin–Yang requires an even number of MPI ranks")
    for directory in (args.source, HERE.parents[3]):
        if directory == args.workdir or directory in args.workdir.parents:
            parser.error("workdir must be outside the source tree")
    args.workdir.mkdir(parents=True, exist_ok=False)
    suite = Suite(args)
    for group in args.group or ("fixed", "mixed", "restart"):
        getattr(suite, group)()
    print(f"Passed CT STS regression. Results in {args.workdir / 'results.json'}", flush=True)


if __name__ == "__main__":
    main()
