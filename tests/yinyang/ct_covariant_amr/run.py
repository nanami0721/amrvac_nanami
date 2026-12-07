#!/usr/bin/env python3
"""Run stretched native edge-integral and beta-active loop checks externally."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
TESTS = HERE.parent
GUARD = TESTS / "interface_transport/convergence/memory_guard.py"
MODES = {
    "ordinary": (False, False),
    "covariant": (True, False),
    "covariant-beta": (True, True),
}
RADIAL = (1.18, 1.32)
AZIMUTH = tuple(turn * math.tau for turn in (0.165, 0.225))


def run_case(out, executable, mpi, name, config, ranks=2, limit=2048):
    case = out / name
    case.mkdir()
    (case / "amrvac.par").write_text(config)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")
    with (case / "guard.log").open("w") as log:
        subprocess.run(
            [sys.executable, str(GUARD), "--out", "memory", "--limit-mib", str(limit),
             "--timeout-seconds", "240", "--", mpi, "--oversubscribe", "-np", str(ranks),
             str(executable)],
            cwd=case, env=env, stdout=log, stderr=subprocess.STDOUT, check=True,
        )
    if (case / "memory/command.err").stat().st_size:
        raise RuntimeError(f"Unexpected runtime stderr in {case}")
    if "Finished AMRVAC" not in (case / "memory/command.log").read_text():
        raise RuntimeError(f"Incomplete run in {case}")
    return case


def records(directory, prefix, nkey):
    result = {}
    for file in directory.glob(prefix + "-rank-*.txt"):
        for line in file.read_text().splitlines():
            if line.startswith("#"):
                continue
            row = line.split()
            key = tuple(map(int, row[:nkey]))
            if key in result:
                raise AssertionError(f"Duplicate global key {key} in {directory}")
            result[key] = tuple(map(float, row[nkey:]))
    if not result:
        raise AssertionError(f"No {prefix} records in {directory}")
    return result


def coincident_edges(edges):
    results = {}
    for component in (1, 3):
        error = []
        for (patch, level, c, *idx), row in edges.items():
            if level != 1 or c != component:
                continue
            fine = [2 * n + 1 for n in idx]
            children = []
            for offset in (0, 1):
                fine[c - 1] = 2 * idx[c - 1] + offset
                children.append(edges.get((patch, 2, c, *fine)))
            if all(child is not None for child in children):
                error.append(abs(row[-2] - sum(child[-2] for child in children)))
        results[str(component)] = dict(count=len(error), max_error=max(error, default=0.0))
    return results


def report_edges(case, mixed):
    edges = records(case, "edges", 6)
    report = {
        "edges": len(edges),
        "mixed_donor_level_edges": sum(row[0] != row[1] for row in edges.values()),
        "coincident": coincident_edges(edges),
    }
    theta = next(iter(edges.values()))[3]
    common_area = 0.5 * (RADIAL[1] ** 2 - RADIAL[0] ** 2) * math.sin(theta) * (AZIMUTH[1] - AZIMUTH[0])
    for patch in (0, 1):
        name = ("fine_to_coarse", "coarse_to_fine")[patch] if mixed else f"same_level_patch_{patch}"
        area = curl_error = line_error = curl_peak = 0.0
        count = shifted = 0
        for (p, level, c, i, j, k), er in edges.items():
            if p != patch or c != 1:
                continue
            faces = [er, edges.get((p, level, 1, i, j, k - 1)),
                     edges.get((p, level, 3, i, j, k)), edges.get((p, level, 3, i - 1, j, k))]
            if any(edge is None for edge in faces):
                continue
            ep = faces[2]
            r, theta, dr = er[2], er[3], er[5]
            phi, dphi = ep[4], ep[5]
            lo, hi = max(r - dr / 2, RADIAL[0]), min(r + dr / 2, RADIAL[1])
            plo, phi_hi = max(phi - dphi / 2, AZIMUTH[0]), min(phi + dphi / 2, AZIMUTH[1])
            if hi <= lo or phi_hi <= plo:
                continue
            clipped = 0.5 * (hi - lo) * (hi + lo) * math.sin(theta) * (phi_hi - plo)
            native_area = r * dr * math.sin(theta) * dphi
            delta = [edge[-2] - edge[-1] for edge in faces]
            rate = (delta[0] - delta[1] - delta[2] + delta[3]) / native_area
            length = (dr, dr, (r + dr / 2) * math.sin(theta) * dphi,
                      (r - dr / 2) * math.sin(theta) * dphi)
            line_error += clipped * sum((error / side) ** 2 for error, side in zip(delta, length)) / 4
            curl_error += clipped * rate ** 2
            curl_peak = max(curl_peak, abs(rate))
            area += clipped
            count += 1
            shifted += sum((edge[0] > level if patch == 0 else edge[1] < level) for edge in faces)
        if not count or not math.isclose(area, common_area, abs_tol=2e-13, rel_tol=2e-12):
            raise AssertionError(f"Wrong physical area in {case} {name}: {area} versus {common_area}")
        if mixed and not shifted:
            raise AssertionError(f"No actual cross-level donor in {case} {name}")
        report[name] = dict(area=area, faces=count, crossed_edge_samples=shifted,
                            line_rms=math.sqrt(line_error / area), curl_rms=math.sqrt(curl_error / area),
                            curl_peak=curl_peak)
    if mixed and case.name.startswith("covariant"):
        if not report["mixed_donor_level_edges"]:
            raise AssertionError(f"Missing edge integrating through mixed-level donors in {case}")
        for component, result in report["coincident"].items():
            if not result["count"] or result["max_error"] > 1e-12:
                raise AssertionError(f"Incorrect oriented coarse/child sum in {case}, component {component}: {result}")
    return report


def analytic_parameters(width, covariant, same):
    config = (HERE / "amrvac.par").read_text()
    for prefix, base in (("block_nx", (4, 4, 4)), ("domain_nx", (8, 12, 32))):
        for axis, old in enumerate(base, 1):
            config = config.replace(f"{prefix}{axis}={old}", f"{prefix}{axis}={old * width // 4}")
    if not covariant:
        config = config.replace("covariant_seam_emf=T", "covariant_seam_emf=F").replace("covariant=T", "covariant=F")
    if same:
        config = config.replace("matched=F", "matched=T")
        if same == "fixed":
            config = config.replace("refine_max_level=2", "refine_max_level=1")
    return config


def run_analytic(out, executable, mpi):
    cases = []
    for width in (4, 8, 16):
        for mode, covariant in (("ordinary", False), ("covariant", True)):
            cases.append((f"{mode}-width{width}-np2", width, covariant, False, 2))
    cases.extend([
        ("covariant-width8-np4", 8, True, False, 4),
        ("covariant-same-amr-np2", 4, True, "amr", 2),
        ("covariant-same-fixed-np2", 4, True, "fixed", 2),
    ])
    result = {}
    for name, width, covariant, same, ranks in cases:
        config = analytic_parameters(width, covariant, same)
        case = run_case(out, executable, mpi, name, config, ranks=ranks, limit=3072)
        result[name] = report_edges(case, mixed=not same)
        (out / "analytic.json").write_text(json.dumps(result, indent=2) + "\n")
    for label in ("fine_to_coarse", "coarse_to_fine"):
        for key in ("line_rms", "curl_rms"):
            errors = [result[f"covariant-width{width}-np2"][label][key] for width in (4, 8, 16)]
            if not errors[0] > errors[1] > errors[2]:
                raise AssertionError(f"Unexpected {label} {key} convergence: {errors}")
        for key, value in result["covariant-width8-np2"][label].items():
            repeated = result["covariant-width8-np4"][label][key]
            if not math.isclose(value, repeated, abs_tol=2e-13, rel_tol=2e-11):
                raise AssertionError(f"Rank layout changed {label} {key}: {value} versus {repeated}")
    for patch in (0, 1):
        label = f"same_level_patch_{patch}"
        for key in ("area", "line_rms", "curl_rms"):
            a = result["covariant-same-amr-np2"][label][key]
            b = result["covariant-same-fixed-np2"][label][key]
            if not math.isclose(a, b, abs_tol=2e-12, rel_tol=2e-10):
                raise AssertionError(f"Same-level adaptive versus fixed {key}: {a} versus {b}")


def loop_parameters(direction, covariant, beta):
    config = (TESTS / "ct_preflight/amrvac.par").read_text()
    cflag = "T" if covariant else "F"
    bflag = "T" if beta else "F"
    return (
        config.replace("&methodlist", f"&methodlist\n ct_stage_split=T\n yy_ct_experimental=T\n yy_ct_covariant_seam_emf={cflag}")
        .replace("tvdlf", "hll").replace("it_max=5", "it_max=60").replace("ditsave_dat=5", "ditsave_dat=60")
        .replace("&paramlist", "&paramlist\n dtpar=0.01d0")
        .replace("&meshlist", "&meshlist\n max_blocks=256\n stretch_dim(1)='uni'\n qstretch_baselevel(1)=1.04d0")
        .replace("refine_max_level=1", "refine_max_level=2")
        .replace("block_nx1=8", "block_nx1=4").replace("domain_nx1=16", "domain_nx1=8")
        .replace("domain_nx3=48", "domain_nx3=32")
        .replace("&mhd_list", f"&mhd_list\n mhd_b1_split=T\n mhd_internal_e=T\n mhd_uct_beta_blend={bflag}")
        + f"\n&transport_test\n direction={direction}\n refined_patches=2\n seam_diagnostics=T\n"
          " guide=0.2d0\n gas_pressure=2.d-4\n amplitude=0.01d0\n/\n"
    )


def check_stage_trace(case):
    raw = records(case, "seam-emf", 7)
    if {key[0] for key in raw} != {1, 2, 3}:
        raise AssertionError(f"Missing real SSPRK3 seam traces in {case}")
    counts = {}
    for stage in (1, 2, 3):
        selected = [(key, row) for key, row in raw.items() if key[0] == stage]
        if {key[2] for key, row in selected} != {1, 2}:
            raise AssertionError(f"Missing mixed receiver levels in stage {stage}")
        change = max(abs(row[4] - row[5]) for key, row in selected)
        if change <= 1e-13:
            raise AssertionError(f"No measured runtime seam transfer in stage {stage}")
        for key, row in selected:
            axis = key[3] - 1
            lo, hi = row[6:9], row[9:12]
            if any(not math.isfinite(value) for value in row) or hi[axis] <= lo[axis]:
                raise AssertionError(f"Invalid trace for {key}")
            if any(lo[d] != hi[d] for d in range(3) if d != axis):
                raise AssertionError(f"Non-coordinate seam edge for {key}")
        counts[str(stage)] = dict(edges=len(selected), largest_integral_change=change)
    return counts


def run_loops(out, executable, mpi):
    result = {}
    for direction in (-1, 1):
        dirs = {}
        for mode, (covariant, beta) in MODES.items():
            name = f"loop-{direction:+}-{mode}"
            config = loop_parameters(direction, covariant, beta)
            case = run_case(out, executable, mpi, name, config)
            dirs[mode] = case
            row = (case / "transport-history.txt").read_text().splitlines()
            last = list(map(float, row[-1].split()))
            if last[0] != 60 or abs(last[1] - 0.6) > 1e-12:
                raise AssertionError(f"Incomplete loop travel in {case}")
            seam = [line.split()[1:] for line in (case / "memory/command.log").read_text().splitlines()
                    if line.startswith("CT_SEAM_VELOCITY_RMS ")]
            active_divergence = max(float(line.split()[2]) for line in row)
            if active_divergence > 1e-10:
                raise AssertionError(f"Non-solenoidal active CT field in {case}")
            initial = list(map(float, row[0].split()))
            fractions = [point[-2] / point[-1] for point in (initial, last)]
            if abs(fractions[1] - fractions[0]) < 0.25:
                raise AssertionError(f"Loop support did not cross the seam in {case}: {fractions}")
            result[name] = dict(active_divergence=active_divergence,
                                loop_error=math.sqrt(last[15] / last[16]),
                                reference_loop_yin_fraction=fractions,
                                seam_area=float(seam[-1][2]), seam_velocity_rms=float(seam[-1][3]),
                                stages=check_stage_trace(case))
        before = records(dirs["covariant"], "edge-integral", 9)
        after = records(dirs["covariant-beta"], "edge-integral", 9)
        if before.keys() != after.keys():
            raise AssertionError("Inconsistent native edge sets in the beta comparison")
        active = [key for key in before if 0.005 < before[key][0] < 0.02]
        beta_delta = max((abs(before[key][1] - after[key][1]) for key in active), default=0)
        if not active or beta_delta <= 1e-13 or any(before[key][0] != after[key][0] for key in before):
            raise AssertionError("Expected a nonzero beta effect at the same primitive stage state")
        result[f"loop-{direction:+}-covariant-beta"].update(
            first_stage_transition_edges=len(active), first_stage_edge_change=beta_delta,
        )
        (out / "loops.json").write_text(json.dumps(result, indent=2) + "\n")


def run_beta_limits(out, executable, mpi):
    result = {}
    for region, pressure in (("low", "2.d-5"), ("high", "2.d-3")):
        rows = {}
        for beta in (False, True):
            name = f"beta-{region}-{'on' if beta else 'off'}"
            config = loop_parameters(1, True, beta)
            config = config.replace("it_max=60", "it_max=1").replace("gas_pressure=2.d-4", f"gas_pressure={pressure}")
            case = run_case(out, executable, mpi, name, config)
            rows[beta] = records(case, "edge-integral", 9)
            check_stage_trace(case)
        initial, blended = rows[False], rows[True]
        if initial.keys() != blended.keys() or any(initial[k][0] != blended[k][0] for k in initial):
            raise AssertionError(f"Stage primitives changed in the {region} beta comparison")
        beta_range = [min(v[0] for v in initial.values()), max(v[0] for v in initial.values())]
        delta = max(abs(initial[k][1] - blended[k][1]) for k in initial)
        if region == "low" and (beta_range[1] > 0.005 or delta > 2e-15):
            raise AssertionError(f"Low beta should retain the B1-only edge jump: {beta_range}, {delta}")
        if region == "high" and (beta_range[0] < 0.02 or delta <= 1e-13):
            raise AssertionError(f"High beta should use the nonpotential total jump: {beta_range}, {delta}")
        result[region] = dict(beta_range=beta_range, first_stage_edge_change=delta)
        (out / "beta-limits.json").write_text(json.dumps(result, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--analytic", type=Path, help="Externally built ct_covariant_amr executable")
    parser.add_argument("--loop", type=Path, help="Externally built modified ct_transport executable")
    parser.add_argument("--mpi", default="mpirun")
    parser.add_argument("--beta-limits-only", action="store_true", help="Only run the low/high beta one-step controls")
    args = parser.parse_args()
    args.out = args.out.resolve()
    executables = [path.resolve(strict=True) for path in (args.analytic, args.loop) if path is not None]
    if not executables:
        parser.error("Choose --analytic, --loop, or both")
    source = HERE.parents[2]
    if any(source in path.parents or path == source for path in [args.out, *executables]):
        parser.error("Build and run outside the source tree")
    args.out.mkdir()
    if args.analytic:
        run_analytic(args.out, args.analytic.resolve(), args.mpi)
    if args.loop:
        if not args.beta_limits_only:
            run_loops(args.out, args.loop.resolve(), args.mpi)
        run_beta_limits(args.out, args.loop.resolve(), args.mpi)


if __name__ == "__main__":
    main()
