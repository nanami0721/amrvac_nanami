#!/usr/bin/env python3
"""Run fixed, mixed, and dynamically refined 0415 OFF wall cases."""
import argparse
import itertools
import json
import math
from pathlib import Path
import os
import re
import subprocess
import sys


HERE = Path(__file__).resolve().parent
WALL = HERE.parent
TESTS = WALL.parents[1]
LAYOUT = {"fixed": (0, 1, 3, 2), "mixed": (1, 3, 3, 2), "dynamic": (2, 3, 4, 4)}


def parameters(data, variant, layout, covariant=True):
    mode, level, stop, _ = LAYOUT[layout]
    q = data["qstretch_baselevel"]
    bounds = data.get("mesh_bounds", (1.8, 20, 42/360, 138/360, -140/360, 140/360))
    text = (WALL / "char_reference.par").read_text()
    text = text[:text.rindex("&off_init")]
    settings = {
        "base_filename": "'off-amr'", "ditsave_dat": "1", "it_max": str(stop),
        "max_blocks": "512", "refine_max_level": str(level),
        "qstretch_baselevel(1)": f"{q:.17g}",
    }
    for direction, cells in enumerate(data["root"], 1):
        settings[f"xprobmin{direction}"] = f"{bounds[2*direction-2]:.17g}"
        settings[f"xprobmax{direction}"] = f"{bounds[2*direction-1]:.17g}"
        settings[f"domain_nx{direction}"] = str(cells)
        settings[f"block_nx{direction}"] = str((6, 6, 8)[direction - 1])
    for name, value in settings.items():
        text, count = re.subn(rf"(?m)^\s*{re.escape(name)}=.*$", f" {name}={value}", text)
        if count != 1:
            raise ValueError(f"Missing or duplicate {name} in base configuration")
    cflag = "T" if covariant else "F"
    boundary = "char_reference" if variant == 3 else "legacy"
    stretch = "\n stretch_dim(1)='uni'" if q != 1 else ""
    text = (text.replace("&meshlist", f"&meshlist\n refine_criterion=1{stretch}")
            .replace("&methodlist", f"&methodlist\n yy_ct_covariant_seam_emf={cflag}")
            .replace("&mhd_list", f"&mhd_list\n mhd_b1_split=T\n mhd_uct_beta_blend={cflag}"))
    frozen = "0.d0" if layout == "fixed" else "0.35d0"
    return (text + f"&off_init\n variant={variant}\n wind_inner_bc='{boundary}'\n"
            f" off_amr=T\n off_layout={mode}\n frozen_fraction={frozen}\n off_audit=T\n/\n")


def run_case(payload, args, variant, layout):
    case = args.out / f"Y{variant}-{layout}"
    case.mkdir()
    config = parameters(payload, variant, layout, covariant=not args.ordinary)
    (case / "amrvac.par").write_text(config)
    for path in args.inputs.iterdir():
        if path.name.endswith((".bin", "-layout.txt", "-geometry.txt")):
            (case / path.name).symlink_to(path)
    guard = TESTS / "interface_transport/convergence/memory_guard.py"
    ranks = LAYOUT[layout][-1]
    limit_mib = 3072 if layout == "dynamic" else 2048
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")
    with (case / "guard.log").open("w") as log:
        subprocess.run(
            [sys.executable, str(guard), "--out", "memory", "--limit-mib", str(limit_mib), "--timeout-seconds", "240",
             "--", args.mpi, "--oversubscribe", "-np", str(ranks), str(args.executable)],
            cwd=case, env=env, stdout=log, stderr=subprocess.STDOUT, check=True,
        )
    if (case / "memory/command.err").stat().st_size:
        raise RuntimeError(f"Unexpected runtime stderr in {case}")
    rows = {}
    log = (case / "memory/command.log").read_text()
    for line in log.splitlines():
        if not line.startswith("OFF_AMR_WALL "):
            continue
        step, levels, *data = line.split()[1:]
        levels = int(levels)
        rows[int(step)] = {
            "wall_blocks_by_level": list(map(int, data[:levels])),
            "max_abs_wall_magnetic_flux_error": float(data[levels]),
            "max_abs_tangential_ghost_error": float(data[levels + 1]),
            "max_abs_final_ghost_velocity_error": float(data[levels + 2]),
            "max_abs_final_ghost_face_center_error": float(data[levels + 3]),
            "max_abs_radial_ghost_divergence": float(data[levels + 4]),
        }
    stop = LAYOUT[layout][2]
    if set(rows) != set(range(stop + 1)) or "Finished AMRVAC" not in log:
        raise AssertionError(f"Missing wall diagnostics in {case}")
    if layout == "mixed" and (not rows[0]["wall_blocks_by_level"][2] or not rows[0]["wall_blocks_by_level"][0]):
        raise AssertionError(f"Mixed Three-Level wall was not realized in {case}")
    if layout == "dynamic":
        counts = [rows[it]["wall_blocks_by_level"] for it in range(stop + 1)]
        if not (counts[0][1:]==[0,0] and counts[1][1]>0 and counts[2][2]>0 and counts[-1][1:]==[0,0]):
            raise AssertionError(f"Missing actual wall refinement and derefinement in {case}: {counts}")
    if variant == 3:
        char_counts = [int(line.split()[-2]) for line in log.splitlines() if line.lstrip().startswith("Y3 char_reference")]
        if not char_counts or max(char_counts) == 0:
            raise AssertionError(f"Missing characteristic faces in {case}")
    divb = [float(line.split()[-1]) for line in log.splitlines() if line.startswith("OFF_CT_ACTIVE_DIVB ")]
    if len(divb) != stop + 1 or any(not math.isfinite(x) or x > 1e-8 for x in divb):
        raise AssertionError(f"Active divergence check failed in {case}: {divb}")
    for step, value in enumerate(divb):
        rows[step]["max_abs_active_divergence"] = value
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("inputs", type=Path, help="External output directory produced by prepare.py")
    parser.add_argument("out", type=Path)
    parser.add_argument("--variants", type=int, choices=(0, 1, 2, 3), nargs="+", default=(0, 1, 2, 3))
    parser.add_argument("--layouts", choices=LAYOUT, nargs="+", default=list(LAYOUT))
    parser.add_argument("--ordinary", action="store_true")
    parser.add_argument("--mpi", default="mpirun")
    args = parser.parse_args()
    args.executable = args.executable.resolve(strict=True)
    args.inputs = args.inputs.resolve(strict=True)
    args.out = args.out.resolve()
    source = TESTS.parents[1]
    if any(source in path.parents or path == source for path in (args.out, args.executable, args.inputs)):
        parser.error("Use external source-build, input, and result directories")
    payload = json.loads((args.inputs / "preparation.json").read_text())
    if payload["root"] != [24, 24, 56]:
        parser.error("The wall smoke matrix uses a 24 × 24 × 56 aligned root geometry")
    if payload["level_count"] < max(LAYOUT[name][1] for name in args.layouts):
        parser.error("The input needs native face tables at all requested levels")
    args.out.mkdir()
    results = {}
    for layout, variant in itertools.product(args.layouts, args.variants):
        results[f"Y{variant}-{layout}"] = run_case(payload, args, variant, layout)
        (args.out / "results.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
