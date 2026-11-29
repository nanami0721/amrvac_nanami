#!/usr/bin/env python3
"""Run an isolated CT conduction step on fixed and mixed Yin–Yang meshes."""

import argparse
import itertools
import json
import os
from pathlib import Path
import shlex
import subprocess


FIELDS = (
    "base_leaves", "fine_leaves", "radial_ghosts", "radial_seam_ghosts",
    "seam_ghosts", "conduction_dt", "max_div_b", "active_energy_change",
    "radial_energy_change", "seam_energy_change",
)


def run(exe, launcher, case, directory, layout, representation, scheme):
    directory.mkdir()
    patches = {
        "fixed": ("fixed.par", "startup.par"),
        "startup-amr": ("startup.par",),
        "dynamic-amr": (),
    }[layout]
    inputs = ["amrvac.par", *patches]
    if representation == "internal":
        inputs.append("internal.par")
    if scheme == "chebyshev":
        inputs.append("alexiades.par")
    ranks = "2" if layout == "fixed" else "4"
    command = [*launcher, "-np", ranks, str(exe), "-i", *(str(case / name) for name in inputs)]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    with (directory / "run.log").open("w") as stdout, (directory / "run.err").open("w") as stderr:
        result = subprocess.run(command, cwd=directory, env=env, stdout=stdout, stderr=stderr, timeout=60)
    if result.returncode or (directory / "run.err").stat().st_size:
        raise RuntimeError(f"CT STS execution failed. See {directory}")
    rows = []
    exchanges = {}
    seam = "level-one" if layout == "fixed" else "mixed"
    with (directory / "run.log").open() as stdout:
        for line in stdout:
            if line.startswith("CT STS "):
                rows.append(line.split()[2:])
            for phase in ("level-one", "mixed"):
                if line.startswith(f"Yin-Yang {phase} STS energy exchanges"):
                    exchanges[phase] = tuple(map(int, line.split()[-2:]))
    if len(rows) != 1 or rows[0][0] != ("T" if representation == "internal" else "F"):
        raise RuntimeError(f"CT STS report missing or wrong representation. See {directory}")
    low, high = exchanges.get(seam, (0, 0))
    if low < 3 or low != high:
        raise RuntimeError(f"Expected multiple world-matched exchanges, got {low}/{high}. See {directory}")
    row = rows[0][1:]
    if len(row) != len(FIELDS):
        raise RuntimeError(f"Malformed CT STS report. See {directory}")
    values = [*map(int, row[:5]), *map(float, row[5:])]
    return dict(zip(FIELDS, values), exchanges=exchanges)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--mpiexec", default="mpirun", type=shlex.split)
    parser.add_argument("--skip-startup", action="store_true")
    args = parser.parse_args()
    case = Path(__file__).resolve().parent
    out = args.output.resolve()
    exe = args.executable.resolve(strict=True)
    if (case / "../../../../setup.pl").exists():
        source = case.parents[3]
        if source in (out, *out.parents) or source in exe.parents:
            parser.error("build and run outside the source tree")
    out.mkdir(parents=True)
    layouts = ("fixed", "dynamic-amr") if args.skip_startup else ("fixed", "startup-amr", "dynamic-amr")
    results = {}
    for layout, representation, scheme in itertools.product(layouts, ("total", "internal"), ("rkl2", "chebyshev")):
        name = "-".join((layout, representation, scheme))
        results[name] = run(exe, args.mpiexec, case, out / name, layout, representation, scheme)
        print(f"{name} passed", flush=True)
    (out / "results.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
