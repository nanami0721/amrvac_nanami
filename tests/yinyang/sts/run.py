#!/usr/bin/env python3
"""Run the Yin–Yang GLM conduction regression in a fresh external directory."""

import argparse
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
import analyze

HERE = Path(__file__).resolve().parent
TIME = 4e-4
DT = 1e-4
TINY_DT = 1e-5
STS_DTPAR = 0.5


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def fortran(value):
    if isinstance(value, bool):
        return ".true." if value else ".false."
    if isinstance(value, float):
        return f"{value:.16e}".replace("e", "d")
    return str(value)


def parameters(settings):
    text = (HERE / "amrvac.par").read_text()
    for name, value in settings.items():
        assignment = re.compile(rf"(?m)^( {name}=).*$")
        text, count = assignment.subn(lambda match: match[1] + fortran(value), text)
        require(count == 1, f"unknown or repeated parameter {name}")
    return text


def read_steps(stdout):
    rows = []
    finished = 0
    exchanges = {}
    with stdout.open() as stream:
        for line in stream:
            if line.startswith("STS TEST "):
                _, _, iteration, time, dt, limit_yin, limit_yang, *counts = line.split()
                require(len(counts) == 4, f"invalid STS diagnostic in {stdout}")
                rows.append(dict(iteration=int(iteration), time=float(time), dt=float(dt),
                                 limits=[float(limit_yin), float(limit_yang)],
                                 fine=list(map(int, counts[:2])), trac=list(map(int, counts[2:]))))
            for label in ("level-one", "mixed"):
                prefix = f"Yin-Yang {label} STS energy exchanges min / max:"
                if line.startswith(prefix):
                    exchanges[label] = list(map(int, line.removeprefix(prefix).split()))
            finished += "Finished AMRVAC" in line
    return rows, finished, exchanges


def patch_log(path):
    with path.open() as stream:
        next(stream)
        return {int(line.split()[0]): tuple(map(float, line.split()[1:3]))
                for line in stream if line.strip()}


def check_steps(rows, method, maximum, dtpar, native, applications):
    if method == 1:
        if not native and maximum % 2 == 0:
            maximum -= 1
        factors = [1.0 if maximum == 1 else ((2 * maximum + 1)**2 - 9) / 16]
    elif not native and maximum == 1:
        factors = [1.0]
    else:
        end = maximum if native else maximum + 1
        factors = [1 / (1.5 - 0.5 * math.cos((2 * j - 1) * math.pi / (2 * maximum)))
                   for j in range(1, end)]
    cap_factor = sum(factors)
    for first, following in zip(rows, rows[1:]):
        require(following["iteration"] == first["iteration"] + 1, "iteration skipped")
        require(math.isclose(following["time"], first["time"] + first["dt"], abs_tol=1e-15),
                "accepted step and snapshot times disagree")
        trial = min(dtpar, TIME - first["time"])
        explicit_dt = STS_DTPAR / 3 * min(first["limits"])
        cap_dt = applications * cap_factor * explicit_dt
        accepted = min(trial, cap_dt)
        require(math.isclose(first["dt"], accepted, rel_tol=2e-7, abs_tol=1e-13),
                f"global STS limit mismatch at step {first['iteration']}: "
                f"accepted {first['dt']:.16g}, expected {accepted:.16g}, patch limits {first['limits']}")
        ratio = first["dt"] / (applications * explicit_dt)
        clamped = trial > cap_dt * (1 + 2e-7)
        if method == 1:
            raw = math.ceil(0.5 * (math.sqrt(9 + 16 * ratio) - 1) - 1e-12)
            cycles = maximum if clamped else 1 if ratio <= 1 else min(maximum, raw // 2 * 2 + 1)
        else:
            cycles = int(np.searchsorted(np.cumsum(factors), ratio - 1e-12)) + 1
        first.update(stages=cycles, capped=clamped)


class Suite:
    def __init__(self, args):
        self.args = args
        self.reader = analyze.reader(args.source)
        self.report = {}
        self.summary = args.workdir / "results.json"

    def save(self):
        self.summary.write_text(json.dumps(self.report, indent=2, allow_nan=False) + "\n")

    def run(self, name, *, native=False, radial=False, isothermal=False, internal=False, transition=False,
            ltrac=False, cooling=False, tc=True, levels=1, start=-1, coarsen=-1, refine_resolution=False,
            method=1, cycles=5, dt=DT, stop=180, restart=None, ranks=None):
        directory = self.args.workdir / name
        directory.mkdir()
        settings = dict(refine_max_level=levels, sts_method=method, sts_ncycles=cycles,
                        it_max=stop, mhd_thermal_conduction=tc, sourcetype_sts=0 if isothermal else 2)
        applications = 1 if isothermal else 2
        if native:
            settings.update(domain_nx3=64, xprobmin2=0.0, xprobmax2=0.5, xprobmin3=0.0, xprobmax3=1.0,
                            typeboundary_min2="8*'pole'", typeboundary_max2="8*'pole'",
                            typeboundary_min3="8*'periodic'", typeboundary_max3="8*'periodic'")
        if levels > 1:
            settings.update(domain_nx1=16)
        if refine_resolution:
            # The doubled mesh has 320 roots per patch with one rank per patch.
            settings.update(domain_nx1=16, domain_nx2=64, domain_nx3=160, max_blocks=352)
        if transition:
            settings.update(tc_k_para=0.0)
        text = parameters(settings)
        text = text.replace("&mhd_list\n", f"&mhd_list\n mhd_internal_e={fortran(internal)}\n"
                            f" mhd_trac={fortran(ltrac)}\n mhd_trac_type=2\n"
                            f" mhd_radiative_cooling={fortran(cooling)}\n")
        text += (f"\n&sts_test\n native={fortran(native)}\n radial={fortran(radial)}\n"
                 f" isothermal={fortran(isothermal)}\n transition={fortran(transition)}\n"
                 f" test_dt={fortran(dt)}\n refine_start={start}\n coarsen_start={coarsen}\n/\n")
        if cooling:
            text += "\n&rc_list\n coolcurve='JCcorona'\n tlow=0.01d0\n/\n"
        (directory / "amrvac.par").write_text(text)

        n = ranks or self.args.ranks
        command = [*self.args.mpiexec, "-np", str(n), str(self.args.executable)]
        if restart is not None:
            command += ["-if", str(restart)]
        (directory / "command.sh").write_text(shlex.join(command) + "\n")
        if self.args.memory_guard:
            logs = directory / "memory"
            command = [sys.executable, str(self.args.memory_guard), "--out", str(logs),
                       "--limit-mib", str(self.args.memory_mib), "--timeout-seconds",
                       str(self.args.timeout), "--", *command]
        else:
            logs = directory
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
        launch_logs = directory if not self.args.memory_guard else directory / "launcher"
        launch_logs.mkdir(exist_ok=True)
        with (launch_logs / "command.log").open("w") as out, (launch_logs / "command.err").open("w") as err:
            process = subprocess.run(command, cwd=directory, env=env, stdout=out, stderr=err,
                                     timeout=self.args.timeout + (15 if self.args.memory_guard else 0))
        require(process.returncode == 0, f"{name} exited {process.returncode}. See {logs}")
        rows, finished, exchanges = read_steps(logs / "command.log")
        require(finished == (1 if native else 2), f"{name} has incomplete MPI shutdown. See {logs}")
        require((logs / "command.err").stat().st_size == 0, f"{name} wrote to stderr. See {logs}")
        require(len(rows) >= 2, f"{name} has missing step diagnostics")
        if tc:
            check_steps(rows, method, cycles, dt, native, applications)
        if not native:
            if tc:
                expected = {label: 0 for label in ("level-one", "mixed")}
                for row in rows[:-1]:
                    expected["mixed" if any(row["fine"]) else "level-one"] += applications * (row["stages"] + 1)
                for label, count in expected.items():
                    require(exchanges.get(label, [0, 0]) == [count, count],
                            f"{name}: {label} measured exchanges {exchanges.get(label)}, expected {count} on every rank")
            else:
                require(not exchanges, f"{name}: STS energy exchanges with conduction disabled")
            first_log = patch_log(directory / "sts_yin.log")
            second_log = patch_log(directory / "sts_yang.log")
            require(first_log == second_log, f"{name} has different patch iteration/time/dt histories")
        initial, final = analyze.load(self.reader, directory, native, internal, restart)
        start_snapshot = initial[0][0]
        require(start_snapshot["it"] == rows[0]["iteration"]
                and math.isclose(start_snapshot["time"], rows[0]["time"], abs_tol=1e-15),
                f"{name} initial snapshot and time loop disagree")
        end = final[0][0]
        require(end["it"] == rows[-1]["iteration"] and math.isclose(end["time"], rows[-1]["time"], abs_tol=1e-15),
                f"{name} final snapshot and time loop disagree")
        if stop == 180:
            require(math.isclose(end["time"], TIME, abs_tol=1e-10), f"{name} missed the target time")
        budget_start = analyze.integral(initial, internal)
        budget_end = analyze.integral(final, internal)
        drift = {field: budget_end[field] / budget_start[field] - 1 for field in budget_start}
        self.report[name] = dict(steps=rows, initial=budget_start, final=budget_end, drift=drift,
                                 max_stages=max((row.get("stages", 0) for row in rows), default=0),
                                 caps=sum(row.get("capped", False) for row in rows), exchanges=exchanges)
        self.save()
        print(f"{name} complete at iteration {end['it']}, t={end['time']:.8g}", flush=True)
        return initial, final

    def compare(self, name, a, b, maximum, seam_max, reference=None):
        error = analyze.differences(a, b)
        if reference is not None:
            signal = analyze.differences(reference, b)
            require(signal["seam_max"] > 1e-4, f"{name}: reference did not conduct at the seam")
            error["reference_signal"] = signal
        self.report[name] = error
        self.save()
        require(error["rms"] < maximum and error["seam_max"] < seam_max,
                f"{name}: STS differs from reference beyond tolerance: {error}")

    def core(self):
        _, iso = self.run("isothermal", isothermal=True, stop=1)
        _, iso_control = self.run("isothermal_no_tc", isothermal=True, tc=False, stop=1)
        self.compare("isothermal_error", iso, iso_control, 1e-12, 1e-12)

        _, control = self.run("oblique_no_tc", tc=False)
        _, explicit = self.run("oblique_explicit", dt=TINY_DT, cycles=1)
        require(self.report["oblique_explicit"]["max_stages"] == 1, "explicit reference activated STS")
        for method, internal in ((1, False), (2, False), (1, True), (2, True)):
            name = f"oblique_sts{method}_{'internal' if internal else 'total'}"
            _, final = self.run(name, method=method, internal=internal, dt=3e-4)
            require(self.report[name]["max_stages"] > 1, f"{name} never used multiple stages")
            self.compare(f"{name}_error", final, explicit, 5e-6, 5e-5, control)
            require(abs(self.report[name]["drift"]["energy"]) < 3e-4, f"{name} energy drift")

    def amr(self):
        plan = dict(levels=2, start=0)
        initial, explicit = self.run("amr_explicit", dt=TINY_DT, cycles=1, **plan)
        require(self.report["amr_explicit"]["max_stages"] == 1 and self.report["amr_explicit"]["caps"] == 0,
                "mixed-level reference requires the prescribed single-stage step")
        coverage = analyze.seam_coverage(initial)
        self.report["amr_seam"] = coverage
        require(coverage[0][0] > 0 and coverage[1][1] > 0, f"mixed-level seam absent: {coverage}")
        for method, cycles in ((1, 4), (2, 4)):
            name = f"amr_sts{method}_capped"
            _, final = self.run(name, method=method, cycles=cycles, dt=2e-4, **plan)
            rows = self.report[name]["steps"]
            require(any(row.get("capped") and row["stages"] > 1 and row["fine"][0] > 0
                        and row["fine"][1] == 0 and row["limits"][1] > 1.5 * row["limits"][0]
                        for row in rows), f"{name} did not hit the asymmetric global stage limit")
            self.compare(f"{name}_error", final, explicit, 3e-5, 3e-4)
            require(abs(self.report[name]["drift"]["energy"]) < 3e-4, f"{name} energy drift")

        dynamic = dict(levels=2, start=1, coarsen=4, cycles=3, dt=8e-5, internal=True)
        _, full = self.run("amr_regrid", **dynamic)
        _, checkpoint = self.run("amr_checkpoint", stop=3, **dynamic)
        require(any(key[0] == 2 for key in checkpoint[0][1]), "restart checkpoint has no fine blocks")
        directory = self.args.workdir / "amr_checkpoint"
        filename = sorted(directory.glob("sts_yin[0-9][0-9][0-9][0-9].dat"))[-1].name
        _, resumed = self.run("amr_resumed", restart=directory / filename.replace("_yin", "_{patch}"), **dynamic)
        rows = self.report["amr_regrid"]["steps"]
        require(not any(rows[0]["fine"]) and any(row["fine"][0] for row in rows[1:-1])
                and not any(rows[-1]["fine"]), "refinement and coarsening schedule did not run")
        require(self.report["amr_resumed"]["steps"][0]["iteration"] == 3, "restart did not load the checkpoint")
        error = analyze.differences(full, resumed, "state")
        self.report["restart_error"] = error
        self.save()
        require(error["max"] < 5e-11, f"checkpoint continuation differs from uninterrupted run: {error}")

    def thermal(self):
        profiles = {}
        for fine in (False, True):
            tag = "fine" if fine else "coarse"
            plan = dict(transition=True, refine_resolution=fine)
            _, combined = self.run(f"thermal_{tag}", ltrac=True, cooling=True, **plan)
            _, no_cooling = self.run(f"thermal_{tag}_no_cooling", ltrac=True, **plan)
            _, no_trac = self.run(f"thermal_{tag}_no_ltrac", cooling=True, **plan)
            self.report[f"thermal_{tag}_ltrac"] = analyze.differences(combined, no_trac)
            require(self.report[f"thermal_{tag}_ltrac"]["max"] > 1e-7, f"{tag}: LTRAC had no effect")
            radiative_loss = self.report[f"thermal_{tag}_no_cooling"]["final"]["energy"] - self.report[f"thermal_{tag}"]["final"]["energy"]
            require(radiative_loss > 0.0, f"{tag}: net radiative loss absent")
            require(any(all(c > 0 for c in row["trac"]) for row in self.report[f"thermal_{tag}"]["steps"]),
                    f"{tag}: LTRAC cutoff never exceeded temperature in both patches")
            profiles[tag] = dict(radiative_loss=radiative_loss,
                                 final=analyze.radial_profile(combined, 8),
                                 cooling=analyze.radial_profile(no_cooling, 8))
        signals = [profiles[tag]["cooling"] - profiles[tag]["final"] for tag in ("coarse", "fine")]
        difference = np.max(np.abs(signals[0] - signals[1]))
        self.report["thermal_resolution"] = dict(coarse=signals[0].tolist(), fine=signals[1].tolist(),
                                                 max_loss_profile_difference=float(difference),
                                                 energy_losses=[profiles[tag]["radiative_loss"] for tag in ("coarse", "fine")])
        self.save()
        scale = max(np.max(np.abs(signal)) for signal in signals)
        require(difference < 0.4 * scale, f"radiative temperature change disagrees across resolutions: {difference}")
        coarse_loss, fine_loss = self.report["thermal_resolution"]["energy_losses"]
        require(abs(fine_loss - coarse_loss) < 0.25 * fine_loss, "radiative energy loss is not resolution-consistent")

    def resolution(self):
        initial, medium = self.run("resolution_medium")
        _, high = self.run("resolution_high", refine_resolution=True)
        metrics = [analyze.overlap_seam_jump(initial, result) for result in (medium, high)]
        drifts = [abs(self.report[f"resolution_{tag}"]["drift"]["energy"]) for tag in ("medium", "high")]
        self.report["resolution_comparison"] = dict(medium=metrics[0], high=metrics[1],
                                                   absolute_energy_drifts=drifts)
        self.save()
        require(metrics[1]["rms"] < metrics[0]["rms"],
                f"cross-patch temperature mismatch did not decrease: {metrics}")
        require(drifts[1] < drifts[0], f"shell energy drift did not decrease: {drifts}")

    def radial(self):
        y0, y = self.run("radial_yinyang", radial=True)
        n0, n = self.run("radial_native", native=True, radial=True)
        yy = analyze.radial_profile(y, 8) - analyze.radial_profile(y0, 8)
        nn = analyze.radial_profile(n, 8) - analyze.radial_profile(n0, 8)
        mismatch = float(np.max(np.abs(yy - nn)))
        self.report["radial_comparison"] = dict(max=mismatch, yin_yang=yy.tolist(), native=nn.tolist())
        self.save()
        require(np.max(np.abs(nn)) > 1e-4 and mismatch < 1e-6,
                f"Yin–Yang radial temperature change differs from spherical: {mismatch}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("executable", "source"):
        parser.add_argument(argument, type=lambda value: Path(value).resolve(strict=True))
    parser.add_argument("workdir", type=lambda value: Path(value).resolve())
    parser.add_argument("--group", choices=("core", "amr", "thermal", "radial", "resolution"), action="append")
    parser.add_argument("--ranks", type=int, default=4)
    parser.add_argument("--mpiexec", type=shlex.split, default=["mpirun"])
    parser.add_argument("--timeout", type=float, default=480)
    parser.add_argument("--memory-guard", type=lambda value: Path(value).resolve(strict=True))
    parser.add_argument("--memory-mib", type=float, default=2048)
    args = parser.parse_args()
    if args.ranks < 2 or args.ranks % 2:
        parser.error("Yin–Yang requires an even number of MPI ranks")
    for directory in (args.source, HERE.parents[2]):
        if directory == args.workdir or directory in args.workdir.parents:
            parser.error("workdir must be outside the source tree")
    args.workdir.mkdir(parents=True, exist_ok=False)
    suite = Suite(args)
    for group in args.group or ("core", "amr", "thermal", "radial", "resolution"):
        getattr(suite, group)()
    print(f"Passed STS regression. Results in {suite.summary}", flush=True)


if __name__ == "__main__":
    main()
