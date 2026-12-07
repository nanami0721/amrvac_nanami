#!/usr/bin/env python3
"""Run an OFF mixed-leaf native restart on a different MPI layout."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
import sys

from run import TESTS, parameters


def snapshot(case, patch, step):
    hits = [path for path in case.glob(f"off-amr_{patch}*.dat")
            if (marker := Path(f"{path}.yy.complete")).is_file()
            and int(marker.read_text().split()[0]) == step]
    if len(hits) != 1:
        raise RuntimeError(f"Expected a single completed {patch} checkpoint for step {step} in {case}")
    return hits[0]


def launch(args, case, config, ranks, restart=None):
    case.mkdir()
    (case / "amrvac.par").write_text(config)
    for path in args.inputs.iterdir():
        if path.name.endswith((".bin", "-layout.txt", "-geometry.txt")):
            (case / path.name).symlink_to(path)
    command = [args.mpi, "--oversubscribe", "-np", str(ranks), str(args.executable)]
    if restart is not None:
        files = [snapshot(restart, patch, args.step) for patch in ("yin", "yang")]
        names = {file.name.split(patch)[1] for patch, file in zip(("yin", "yang"), files)}
        if len(names) != 1:
            raise RuntimeError("Restart patch checkpoint indices disagree")
        command += ["-if", str(restart / ("off-amr_{patch}" + names.pop()))]
    guard = TESTS / "interface_transport/convergence/memory_guard.py"
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")
    with (case / "guard.log").open("w") as log:
        subprocess.run([sys.executable, str(guard), "--out", "memory", "--limit-mib", "3072",
                        "--timeout-seconds", "240", "--", *command], cwd=case, env=env,
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    if (case / "memory/command.err").stat().st_size:
        raise RuntimeError(f"Unexpected runtime stderr in {case}")
    if "Finished AMRVAC" not in (case / "memory/command.log").read_text():
        raise RuntimeError(f"AMRVAC failed to complete: {case}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--variant", type=int, choices=range(4), default=0)
    parser.add_argument("--step", type=int, choices=(1, 2), default=1)
    parser.add_argument("--modes", nargs="+", choices=("internal", "total"), default=("internal", "total"))
    parser.add_argument("--controls", action="store_true", help="Also run a 2-rank restart and a cold 4-rank run")
    parser.add_argument("--mpi", default="mpirun")
    args = parser.parse_args()
    args.executable = args.executable.resolve(strict=True)
    args.inputs = args.inputs.resolve(strict=True)
    args.output = args.output.resolve()
    if args.variant != 0 and "total" in args.modes:
        parser.error("Only Y0 supports the OFF total-energy fixture")
    source = TESTS.parents[1]
    if any(path == source or source in path.parents for path in (args.executable, args.inputs, args.output)):
        parser.error("Use external source-build, input, and result directories")
    meta = json.loads((args.inputs / "preparation.json").read_text())
    args.output.mkdir()
    for mode in args.modes:
        folder = args.output / mode
        folder.mkdir()
        config = parameters(meta, args.variant, "dynamic")
        config = config.replace(" off_audit=T", " off_audit=F\n off_restart_audit=T")
        config = re.sub(r"(?m)^ mhd_internal_e=T$", f" mhd_internal_e={'T' if mode == 'internal' else 'F'}", config)
        original = folder / "continuous-2"
        launch(args, original, config, 2)
        launch(args, folder / "restart-4", config, 4, original)
        if args.controls:
            launch(args, folder / "restart-2", config, 2, original)
            launch(args, folder / "continuous-4", config, 4)


if __name__ == "__main__":
    main()
