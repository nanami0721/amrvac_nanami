#!/usr/bin/env python3
"""Run and verify the manufactured Yin–Yang B1 CT-AMR transfer cases."""
import argparse
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
BLOCK = 4
# The fixture uses two ghost cells. The rank label follows the cell/face key.
FIRST_CELL = 3
FLUX_EPS = 5e-13


def read_records(case, family, phase, it, nkey):
    out = {}
    for path in sorted(case.glob(f"{family}-{phase}-{it}-rank-*.txt")):
        with path.open() as stream:
            for line in stream:
                if not line.strip() or line.startswith("#"):
                    continue
                row = line.split()
                key = tuple(map(int, row[:nkey]))
                if key in out:
                    raise AssertionError(f"Duplicate {family} key {key} in {case}")
                out[key] = (int(row[nkey]), *map(float, row[nkey + 1:]))
    if not out:
        raise AssertionError(f"Missing {family} {phase} {it} in {case}")
    return out


def face_lattice(record):
    out = {}
    for key, row in record.items():
        patch, level, radial, theta, phi, component, i, j, k = key
        index = tuple(BLOCK * (b - 1) + x - FIRST_CELL
                      for b, x in zip((radial, theta, phi), (i, j, k)))
        out[patch, level, component, *index] = tuple(row[1] * field for field in row[2:])
    return out


def check_parent_fluxes(coarse, fine, parents):
    fine_lattice = face_lattice(fine)
    max_error = [0.0, 0.0]
    nface = 0
    for key, row in coarse.items():
        patch, level, radial, theta, phi, component, i, j, k = key
        if key[:5] not in parents:
            continue
        ijk = tuple(BLOCK * (b - 1) + x - FIRST_CELL
                    for b, x in zip((radial, theta, phi), (i, j, k)))
        points = [(1,) if axis + 1 == component else (0, 1) for axis in range(3)]
        children = [
            fine_lattice[patch, level + 1, component, *tuple(2 * x + y for x, y in zip(ijk, offset))]
            for offset in itertools.product(*points)
        ]
        for index, col in enumerate((3, 4)):
            error = abs(row[1] * row[col] - sum(child[col - 2] for child in children))
            max_error[index] = max(max_error[index], error)
        nface += 1
    if not nface or max(max_error) > FLUX_EPS:
        raise AssertionError(f"Parent/child face flux mismatch: {nface} faces, {max_error}")
    return dict(faces=nface, frozen_error=max_error[0], total_error=max_error[1])


def max_field_difference(a, b, columns):
    if a.keys() != b.keys():
        raise AssertionError("Physical comparison requires matching leaf cells/faces")
    return [max(abs(a[key][col] - b[key][col]) for key in a) for col in columns]


def dynamic_result(case):
    start = read_records(case, "leaves", "initial", 0, 5)
    before = read_records(case, "leaves", "before", 1, 5)
    after = read_records(case, "leaves", "after", 1, 5)
    last = read_records(case, "leaves", "after", 4, 5)
    new_children = {key for key in after if key[1] == 2 and key not in before}
    parents = {(patch, level - 1, (i + 1) // 2, (j + 1) // 2, (k + 1) // 2)
               for patch, level, i, j, k in new_children}
    if not parents or set(start) != set(last) or any(key not in before for key in parents):
        raise AssertionError("Expected real L1 promotion, then restoration of those roots")
    if {key[0] for key in parents} != {0}:
        raise AssertionError("Expected asymmetric Yin-only promotion")
    moved_children = sum(
        after[key][0] != before[(key[0], key[1] - 1, *((i + 1) // 2 for i in key[2:]))][0]
        for key in new_children
    )
    moved_leaves = {key for key in before.keys() & after.keys() if before[key][0] != after[key][0]}
    if not moved_children or not moved_leaves:
        raise AssertionError("No measured owner change for promoted and existing leaves")
    coarse_donors = fine_donors = 0
    for path in case.glob("seam-rank-*.txt"):
        for line in path.read_text().splitlines():
            if line.startswith("#"):
                continue
            row = line.split()
            level, low, high = int(row[1]), int(row[-2]), int(row[-1])
            coarse_donors += low < level
            fine_donors += high > level
    if not coarse_donors or not fine_donors:
        raise AssertionError("Both donor directions must occur across the CT seam")
    faces_before = read_records(case, "faces", "before", 1, 9)
    faces_after = read_records(case, "faces", "after", 1, 9)
    coarse_faces = read_records(case, "faces", "after", 4, 9)
    fine_faces = read_records(case, "faces", "before", 4, 9)
    cells_before = read_records(case, "cells", "before", 1, 8)
    cell_after = read_records(case, "cells", "after", 1, 8)
    pressure_min = min(row[6] for row in cell_after.values())
    divmax = max(abs(row[13]) for row in cell_after.values())
    if not math.isfinite(pressure_min) or pressure_min < 0.95 or divmax > 5e-10:
        raise AssertionError(f"Unphysical post-regrid pressure or divergence in {case}: {pressure_min=}, {divmax=}")
    pure_faces = {key for key in faces_before if key[:5] in moved_leaves}
    pure_cells = {key for key in cells_before if key[:5] in moved_leaves}
    cell_error = max(max(abs(cells_before[k][j] - cell_after[k][j]) for j in (7, *range(14, 23)))
                     for k in pure_cells)
    face_error = max(max(abs(faces_before[k][j] - faces_after[k][j]) for j in (2, 3)) for k in pure_faces)
    if max(cell_error, face_error) > 1e-14:
        raise AssertionError(f"Migrated native values changed beyond roundoff: {cell_error=}, {face_error=}")
    return {
        "parent_count": len(parents),
        "new_child_count": len(new_children),
        "promoted_children_moved": moved_children,
        "existing_leaves_moved": len(moved_leaves),
        "cross_patch_mixed_face_requests": coarse_donors + fine_donors,
        "cross_patch_coarse_to_fine_face_requests": coarse_donors,
        "cross_patch_fine_to_coarse_face_requests": fine_donors,
        "promoted": check_parent_fluxes(faces_before, faces_after, parents),
        "derefined": check_parent_fluxes(coarse_faces, fine_faces, parents),
        "max_abs_post_regrid_divergence": divmax,
        "min_post_regrid_pressure": pressure_min,
        "max_unchanged_moved_cell_difference": cell_error,
        "max_unchanged_moved_face_difference": face_error,
    }


def read_flags(case):
    flags = {1: {}, 2: {}}
    for file in case.glob("flags-rank-*.txt"):
        for line in file.read_text().splitlines():
            row = line.split()
            phase = int(row[0])
            if phase not in flags:
                continue
            key = tuple(map(int, row[2:7]))
            flags[phase][key] = (row[8], row[9], float(row[10]))
    return flags


def refresh_result(case, mode):
    flags = read_flags(case)
    if not flags[1] or flags[1].keys() != flags[2].keys():
        raise AssertionError("Missing matched before/after real refresh flags")
    marked = sum(v[0] == "T" for v in flags[1].values())
    if marked in (0, len(flags[1])):
        raise AssertionError(f"Indicator threshold must mark a proper subset of leaves, marked {marked}/{len(flags[1])}")
    if any(flags[1][key][:2] != flags[2][key][:2] for key in flags[1]):
        raise AssertionError("Lohner refine/derefine flags changed across the refresh")
    indicator_error = max(abs(flags[1][key][2] - flags[2][key][2]) for key in flags[1])
    before = read_records(case, "cells", "refresh-before", 0, 8)
    after = read_records(case, "cells", "refresh-after", 0, 8)
    before_split = max(abs(x) for row in before.values() for x in row[17:20])
    after_split = max(abs(x) for row in after.values() for x in row[17:20])
    after_frozen = max(abs(x) for row in after.values() for x in row[14:17])
    comparison = max_field_difference(before, after, (6, 8, 9, 10, 11, 12))
    initial_frozen = max(abs(x) for row in before.values() for x in row[14:17])
    if mode in ("evolved", "mixed"):
        if before_split <= 0.1 or after_frozen <= 0.1 or after_split != 0.0:
            raise AssertionError(f"Unobserved physical refresh: {before_split=}, {after_split=}, {after_frozen=}")
        if (mode == "mixed") != (initial_frozen > 0.1):
            raise AssertionError(f"Unexpected initial frozen field in {mode}: {initial_frozen}")
        log = (case / "memory" / "command.log").read_text()
        if "B1_SPLIT_REFRESH it=0" not in log:
            raise AssertionError("The production refresh did not report the global transition")
    elif mode == "frozen" and (before_split != 0.0 or initial_frozen <= 0.1):
        raise AssertionError("Fixture did not initialize the fully frozen state")
    if max(*comparison, indicator_error) > 2e-12:
        raise AssertionError(f"Physical state or criterion changed during the refresh: {comparison=}, {indicator_error=}")
    return dict(refined=marked, unmarked=len(flags[1]) - marked,
                max_physical_difference=max(comparison), max_current_indicator_difference=indicator_error,
                initial_evolved_max=before_split, initial_frozen_max=initial_frozen, refreshed_frozen_max=after_frozen)


def check_estimator_against_control(case, control):
    base = read_flags(control)
    proposed = read_flags(case)
    for phase in (1, 2):
        if base[phase].keys() != proposed[phase].keys():
            raise AssertionError("Before/after refresh flag locations differ from unsplit")
        for key, (refine, coarsen, criterion) in base[phase].items():
            p_refine, p_coarsen, p_criterion = proposed[phase][key]
            if (refine, coarsen) != (p_refine, p_coarsen) or abs(criterion - p_criterion) > 2e-12:
                raise AssertionError(f"Unsplit versus split flags or current disagree for {key}")
    if read_records(case, "leaves", "after", 1, 5).keys() != read_records(control, "leaves", "after", 1, 5).keys():
        raise AssertionError("Resulting physical refinement differs from unsplit")


def run_case(exe, out, name, config, ranks, mpi):
    case = out / name
    case.mkdir()
    (case / "amrvac.par").write_text(config)
    guard = HERE.parent / "interface_transport" / "convergence" / "memory_guard.py"
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", BLIS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with (case / "guard.log").open("w") as log:
        subprocess.run(
            [sys.executable, str(guard), "--out", "memory", "--limit-mib", "1024",
             "--timeout-seconds", "180", "--", mpi, "--oversubscribe", "-np", str(ranks), str(exe)],
            cwd=case, env=env, stdout=log, stderr=subprocess.STDOUT, check=True,
        )
    if (case / "memory" / "command.err").stat().st_size:
        raise RuntimeError(f"Unexpected runtime stderr in {case}")
    return case


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("executable", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--mpi", default="mpirun")
    selection = cli.add_mutually_exclusive_group()
    selection.add_argument("--dynamic-only", action="store_true")
    selection.add_argument("--indicators-only", action="store_true")
    cli.add_argument("--execute-only", action="store_true",
                     help="Write guarded raw outputs without running the numerical acceptance checks")
    args = cli.parse_args()
    exe = args.executable.resolve(strict=True)
    out = args.output.resolve()
    source = HERE.parents[2]
    if source in out.parents or source in exe.parents:
        cli.error("Build and run outside the source tree")
    out.mkdir()
    base = (HERE / "amrvac.par").read_text()
    results = {}

    def check_and_write(case, function):
        if not args.execute_only:
            results[case.name] = function(case)
            (out / "summary.json").write_text(json.dumps(results, indent=2) + "\n")

    if not args.indicators_only:
        for internal in (False, True):
            formulation = "internal" if internal else "total"
            thermodynamics = f"mhd_internal_e={'T' if internal else 'F'}"
            for mode, fraction in (("unsplit", 0), ("evolved", 0), ("mixed", 0.35), ("frozen", 1)):
                name = f"{formulation}-{mode}"
                method = f"mhd_b1_split={'F' if mode == 'unsplit' else 'T'}"
                par = base.replace("&mhd_list", f"&mhd_list\n {method}\n {thermodynamics}")
                par = par.replace("frozen_fraction=0.0d0", f"frozen_fraction={fraction:.8f}")
                case = run_case(exe, out, name, par, 4, args.mpi)
                check_and_write(case, dynamic_result)
                if mode != "unsplit" and not args.execute_only:
                    control = out / f"{formulation}-unsplit"
                    a = read_records(control, "cells", "after", 4, 8)
                    b = read_records(case, "cells", "after", 4, 8)
                    errors = max_field_difference(a, b, (6, 8, 9, 10, 11))
                    tolerance = (5e-7, 5e-7, 2e-6, 2e-6, 2e-6)
                    if any(error > limit for error, limit in zip(errors, tolerance)):
                        raise AssertionError(f"Split and unsplit physical states disagree: {errors}")
                    results[name]["vs_unsplit_max_abs_p_E_B"] = errors
                    (out / "summary.json").write_text(json.dumps(results, indent=2) + "\n")

    if not args.indicators_only:
        for internal, split in itertools.product((False, True), repeat=2):
            formulation = "internal" if internal else "total"
            case_mode = "rebase" if split else "unsplit"
            name = f"{formulation}-immediate-refresh-{case_mode}"
            method = f"mhd_b1_split={'T' if split else 'F'}"
            thermodynamics = f"mhd_internal_e={'T' if internal else 'F'}"
            par = base.replace("&mhd_list", f"&mhd_list\n {method}\n {thermodynamics}")
            par = par.replace("layout=0", "layout=3\n field_scale=30.d0")
            par = par.replace("dtpar=1.d-5", "dtpar=1.d-8").replace("it_max=5", "it_max=5\n dtmin=1.d-12")
            case = run_case(exe, out, name, par, 4, args.mpi)
            check_and_write(case, dynamic_result)
            if split and not args.execute_only:
                before = read_records(case, "faces", "before", 1, 9)
                if any(row[2] != 0.0 for row in before.values()) or max(abs(row[3]) for row in before.values()) < 0.1:
                    raise AssertionError("Real refresh did not leave ws=0 immediately before promotion")
                control = out / f"{formulation}-immediate-refresh-unsplit"
                a = read_records(control, "cells", "after", 4, 8)
                b = read_records(case, "cells", "after", 4, 8)
                errors = max_field_difference(a, b, (6, 8, 9, 10, 11))
                if max(errors) > 2e-6:
                    raise AssertionError(f"Immediate refresh changed the physical state: {errors}")
                results[name].update(max_evolved_face_before_promotion=0.0, vs_unsplit_max_abs_p_E_B=errors)
                (out / "summary.json").write_text(json.dumps(results, indent=2) + "\n")
    if args.dynamic_only:
        return
    indicators = [(order, weight) for order in (2, 3) for weight in (5, 6, 9)] + [(1, 9)]
    # Case-tuned thresholds avoid saturating either Lohner variant. A separate
    # case applies the normalized current directly in usr_refine_grid.
    thresholds = {(2, 5): 0.5, (2, 6): 0.55, (2, 9): 0.905,
                  (3, 5): 0.7, (3, 6): 0.65, (3, 9): 1.2}
    internal_energy_thresholds = {2: 0.06, 3: 0.115}
    for internal, (criterion, weight) in itertools.product((False, True), indicators):
        formulation = "internal" if internal else "total"
        thermodynamics = f"mhd_internal_e={'T' if internal else 'F'}"
        name = f"{formulation}-indicator-{criterion}-{weight}"
        for mode, fraction in (("unsplit", 0), ("evolved", 0), ("mixed", 0.35), ("frozen", 1)):
            method = f"mhd_b1_split={'F' if mode == 'unsplit' else 'T'}"
            par = base.replace("&mhd_list", f"&mhd_list\n {method}\n {thermodynamics}")
            par = par.replace("frozen_fraction=0.0d0", f"frozen_fraction={fraction:.8f}")
            if criterion > 1:
                threshold = thresholds[criterion, weight]
                if internal and weight == 5:
                    threshold = internal_energy_thresholds[criterion]
                par = par.replace("refine_criterion=1", f"refine_criterion={criterion}\n"
                                  f" refine_threshold=20*{threshold:.6f}\n"
                                  f" w_refine_weight=9*0.d0\n w_refine_weight({weight})=1.d0")
                if weight == 9:
                    par = par.replace("&meshlist", "&meshlist\n amr_wavefilter=20*0.1d0")
            par = par.replace("it_max=5", "it_max=1\n dtmin=1.d-12").replace("dtpar=1.d-5", "dtpar=1.d-8")
            par = par.replace("max_blocks=256", "max_blocks=768")
            layout = 2 if criterion == 1 else 1
            par = par.replace("layout=0", f"layout={layout}\n field_scale=30.d0\n current_threshold=2.d0\n write_raw=F")
            case = run_case(exe, out, f"{name}-{mode}", par, 2, args.mpi)
            check_and_write(case, lambda path: refresh_result(path, mode))
            if not args.execute_only and mode != "unsplit":
                check_estimator_against_control(case, out / f"{name}-unsplit")


if __name__ == "__main__":
    main()
