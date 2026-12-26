#!/usr/bin/env python3
"""Run and audit the common-energy H–He cases in a fresh external directory."""

import argparse
from bisect import bisect_right
import cmath
from dataclasses import dataclass, replace
import json
import math
import os
import re
from pathlib import Path
import shlex
import subprocess
import sys
from time import perf_counter
from typing import Optional

from verify import Case as PrescribedCase
from verify import Failure, GRAVITY, KB, LENGTH, MP, TEMPERATURE, TIME, VELOCITY
from verify import check, close, par_file as prescribed_parameters, read_csv


@dataclass(frozen=True)
class Case(PrescribedCase):
    seconds: float = 0.4
    conduction: str = "off"
    wall: str = "adiabatic"
    cooling: bool = False
    heating: str = "off"
    max_dt: float = 0.0
    sample_dt: float = 0.1
    density_amp: float = 1e-5
    temperature_amp: float = 0.0
    dt_factor: float = 1.0
    density_scale: float = 1.0
    fixed_left: float = 0.0
    fixed_right: float = 0.0
    sts_dtpar: Optional[float] = None

    @property
    def density_unit(self):
        return self.density_scale * super().density_unit

    def parameters(self):
        params = prescribed_parameters(replace(self, time=self.seconds / TIME, dt=-1.0))
        if self.boundary == "sealed":
            params = params.replace("'symm','asymm','symm','asymm'", "'symm','asymm','symm','asymm','symm'")
        else:
            params = params.replace("4*'periodic'", "5*'periodic'")
        params = params.replace("&hhe_list\n", "&hhe_list\n hhe_energy=.true.\n hhe_probe_write=.false.\n")
        params = params.replace("&hhe_case\n", f"""&hhe_case
 density_amp={self.density_amp:.17e}
 temperature_amp={self.temperature_amp:.17e}
 phase2_max_dt={self.max_dt:.17e}
 phase2_sample_dt={self.sample_dt:.17e}
 phase2_dt_factor={self.dt_factor:.17e}
""")
        params += f"""&hhe_heat_list
 hhe_conduction='{self.conduction}'
 hhe_wall='{self.wall}'
 hhe_t_left={self.fixed_left or self.t_base:.17e}
 hhe_t_right={self.fixed_right or self.t_base + self.gradient * LENGTH:.17e}
 hhe_cooling={logical(self.cooling)}
 hhe_heating='{self.heating}'
/
"""
        if self.sts_dtpar is not None:
            sts_dtpar = f"{self.sts_dtpar:.16e}".replace("e", "d")
            params += f"&sts_list\n sts_dtpar={sts_dtpar}\n/\n"
        return params


def logical(value):
    return ".true." if value else ".false."


def mass_fraction(ratio):
    return 4 * ratio / (1 + 4 * ratio)


def initial_case(problem, **kwargs):
    return Case(model="two_ion", problem=problem, **kwargs)


def column(**kwargs):
    defaults = dict(
        gravity=GRAVITY, gradient=0.03, thermal=True,
        balance="uniform_y", boundary="sealed",
    )
    return initial_case("hydrostatic", **(defaults | kwargs))


def test_cases():
    homogeneous = initial_case("homogeneous", transport="none")
    cooling = replace(homogeneous, seconds=1.0, cooling=True, max_dt=0.0005, sample_dt=0.02)
    adiabatic_decay = initial_case(
        "adiabatic_mode", y=0.0, boundary="sealed", thermal=True,
        seconds=0.2, temperature_amp=1e-4, conduction="explicit", sample_dt=0.01,
    )
    steady_wall = initial_case(
        "conduction_steady", y=0.0, boundary="sealed", thermal=True,
        seconds=0.2, gradient=0.03, conduction="explicit", wall="fixed", sample_dt=0.01,
    )
    warm_walls = replace(
        steady_wall, problem="homogeneous", gradient=0.0,
        fixed_left=1.003e6, fixed_right=1.003e6, sample_dt=1e-8, seconds=0.05,
    )
    smoke = {
        "drag": replace(homogeneous, transport="constant_nu", nu=10.0, w=0.02),
        "differential_work": replace(homogeneous, transport="constant_nu", nu=10.0, w=0.02, force=250.0),
        "acoustic": initial_case("acoustic", transport="constant_nu", nu=500.0, seconds=1.0),
        "equilibrium": initial_case("equilibrium", gravity=GRAVITY, balance="diffusive", boundary="sealed"),
        "contact": initial_case("contact", transport="constant_nu", nu=5000.0, u=0.2),
        "adiabatic_mode": adiabatic_decay,
        "steady_fixed": steady_wall,
        "warm_walls_explicit": warm_walls,
        "warm_walls_explicit_refined": replace(warm_walls, dt_factor=0.125),
        "warm_walls_sts": replace(warm_walls, conduction="sts", max_dt=0.0005),
        "warm_walls_sts_refined": replace(warm_walls, conduction="sts", max_dt=0.000125, sts_dtpar=0.125),
        "cool_r08": cooling,
        "cool_r12": replace(cooling, y=mass_fraction(0.12)),
        "balance_uniform": replace(cooling, heating="initial_cooling"),
    }
    main = {}
    long = {}
    for wall in ("adiabatic", "fixed"):
        c = column(wall=wall)
        for method in ("explicit", "sts"):
            cap = 0.006 if method == "sts" else 0.0
            smoke[f"{wall}_{method}_short"] = replace(
                c, conduction=method, seconds=0.4, sample_dt=0.01, max_dt=cap,
            )
            main[f"{wall}_{method}_40"] = replace(c, conduction=method, seconds=40, max_dt=cap)
        main[f"{wall}_sts_40_unrestricted"] = replace(main[f"{wall}_sts_40"], max_dt=0.0)
        main[f"{wall}_explicit_40_half"] = replace(main[f"{wall}_explicit_40"], dt_factor=0.5)
        main[f"{wall}_sts_40_half"] = replace(main[f"{wall}_sts_40"], max_dt=0.003)
        for nx in (32, 128):
            main[f"{wall}_sts_40_n{nx}"] = replace(main[f"{wall}_sts_40"], nx=nx)
        long[f"{wall}_sts_200"] = replace(c, conduction="sts", seconds=200, max_dt=0.006)
        long[f"{wall}_sts_200_heat"] = replace(
            long[f"{wall}_sts_200"], cooling=True, heating="initial_cooling",
        )
    for label, scale in (("weak", 0.25), ("strong", 4.0)):
        for method in ("explicit", "sts"):
            main[f"fixed_{label}_{method}_2"] = column(
                wall="fixed", seconds=2.0, conduction=method, density_scale=scale,
            )
    return {"smoke": smoke, "main": main, "long": long}


@dataclass
class Result:
    path: Path
    case: Case
    state: list
    wall_seconds: float

    @property
    def first(self):
        return self.state[0]

    @property
    def last(self):
        return self.state[-1]

    def profile(self, row):
        suffix = f"{int(row['it']):08d}_*.csv"
        files = sorted(self.path.glob(f"test_energy_profile_{suffix}"))
        check(bool(files), f"{self.path.name}: missing profile {suffix}")
        cells = sorted((r for f in files for r in read_csv(f)), key=lambda r: r["x"])
        check(len(cells) == self.case.nx, f"{self.path.name}: expected {self.case.nx} cells in {suffix}")
        close("profile volume", math.fsum(r["volume"] for r in cells), 1.0, absolute=2e-13)
        for i, cell in enumerate(cells):
            close("profile center", cell["x"], (i+0.5)/self.case.nx, absolute=2e-13)
        return cells


SUM_FIELDS = {
    "mass_p": "rho_p", "mass_a": "rho_a", "energy": "energy", "potential_energy": "potential_energy",
    "temperature_integral_K": "temperature_K", "w_integral_code": "drift_code",
}

BUDGET_FIELDS = ("he_mid", "he_relative_mid", "wall_heat_left", "wall_heat_right", "heating", "cooling", "extra_work")


def kinetic(c):
    return 0.5 * (c["mom_p"] * c["u_p_code"] + c["mom_a"] * c["u_a_code"])


def sum_cells(cells, key):
    return math.fsum(c[key] * c["volume"] for c in cells)


def energy_in(row):
    return math.fsum(row[key] for key in ("wall_heat_left", "wall_heat_right", "heating", "extra_work")) - row["cooling"]


def energy_with_potential(row):
    return row["energy"] + row["potential_energy"]


def metrics(result):
    case = result.case
    first, last = result.first, result.last
    thermal = first["energy"] - first["kinetic_energy"]
    check(len(result.state) >= 2, f"{result.path.name}: missing time evolution")
    close("end time in s", last["time_s"], case.seconds, absolute=2e-10)
    baseline = energy_with_potential(first) - energy_in(first)
    e_residual = max(abs(energy_with_potential(r) - energy_in(r) - baseline) / thermal for r in result.state)
    dp = max(abs(r["mass_p"] - first["mass_p"]) / first["mass_p"] for r in result.state)
    da = max(abs(r["mass_a"] - first["mass_a"]) / (first["mass_a"] or 1.0) for r in result.state)

    profiles = [r for r in result.state if r["profile"]]
    for row in profiles:
        cells = result.profile(row)
        for state_key, field in SUM_FIELDS.items():
            close(f"{result.path.name} sampled {state_key}", sum_cells(cells, field), row[state_key],
                  rel=5e-13, absolute=2e-13)
        close("sampled kinetic energy", math.fsum(kinetic(c) * c["volume"] for c in cells),
              row["kinetic_energy"], rel=5e-13, absolute=2e-13)
        close("sampled half-column He", sum_cells((c for c in cells if c["x"] < 0.5), "rho_a"),
              row["he_left_half"], rel=5e-13, absolute=2e-13)
        for c in cells:
            press = (2.0 / 3.0) * (c["energy"] - kinetic(c))
            temperature = press * MP * VELOCITY**2 / ((2*c["rho_p"] + 0.75*c["rho_a"]) * KB)
            close("independent cell temperature", c["temperature_K"], temperature, rel=5e-13)

    mid_error = None
    if case.boundary == "sealed":
        mid_error = max(abs((r["he_left_half"] - first["he_left_half"]) -
                            (r["he_wall_left"] - r["he_mid"])) for r in result.state)
    wall_mass = max(abs(r[k]) for r in result.state for k in (
        "mass_wall_left", "mass_wall_right", "he_wall_left", "he_wall_right",
    ))
    wall_heat = max(abs(r[k]) for r in result.state for k in ("wall_heat_left", "wall_heat_right"))
    lower = min(r["T_min_K"] for r in result.state)
    e_min = min(r["eint_min"] for r in result.state)
    stage_min = last["sts_min_K"] if last["sts_stages"] else None
    floor = max(abs(r["radiation_limited"]) for r in result.state)
    cap = max(r["cap_count"] for r in result.state)
    cells0, cells1 = result.profile(first), result.profile(last)

    def ratio(cell):
        return cell["rho_a"] / (4 * cell["rho_p"])

    errors = []
    if max(dp, da) > 1e-10:
        errors.append(f"species mass residuals {dp:g}, {da:g}")
    if e_residual > 1e-8:
        errors.append(f"energy residual {e_residual:g}")
    if mid_error is not None and mid_error > 1e-10 * (first["mass_a"] or first["mass_p"]):
        errors.append(f"midpoint/half-column He residual {mid_error:g}")
    if case.boundary == "sealed" and wall_mass:
        errors.append(f"nonzero individually sealed wall mass integrals {wall_mass:g}")
    if case.wall == "adiabatic" and wall_heat:
        errors.append(f"nonzero individually adiabatic wall integrals {wall_heat:g}")
    if lower <= 0 or e_min <= 0 or (stage_min is not None and stage_min <= 0) or floor or cap:
        errors.append(f"temperature/thermal energy/stage temperature {lower:g}/{e_min:g}/{stage_min}, floors/caps {floor:g}/{cap:g}")
    if case.conduction == "sts" and not last["sts_stages"]:
        errors.append("missing STS stage statistics")
    return {
        "errors": errors, "steps": int(last["it"] - first["it"]), "wall_seconds": result.wall_seconds,
        "min_dt_s": last["min_dt_s"], "max_dt_s": last["max_dt_s"],
        "mean_dt_s": (last["time_s"]-first["time_s"]) / (last["it"]-first["it"]),
        "relative_energy_residual": e_residual, "relative_mass_p_residual": dp,
        "relative_mass_a_residual": da, "half_He_absolute_residual": mid_error,
        "T_min_K": lower, "T_stage_min_K": stage_min, "eint_min": e_min,
        "wall_mass_absolute": wall_mass, "cap_count": int(cap), "radiation_limited": floor,
        "sts_cycles": int(last["sts_cycles"]), "sts_stages": int(last["sts_stages"]),
        "He_mid_fraction": last["he_mid"] / first["mass_a"] if first["mass_a"] else None,
        "He_relative_mid_fraction": last["he_relative_mid"] / first["mass_a"] if first["mass_a"] else None,
        "HeH_at_ends_initial": [ratio(cells0[0]), ratio(cells0[-1])],
        "HeH_at_ends_final": [ratio(cells1[0]), ratio(cells1[-1])],
        "T_at_ends_K": [cells1[0]["temperature_K"], cells1[-1]["temperature_K"]],
        "bulk_run_clock_s": [first["time_s"], last["time_s"]],
        **{key: last[key] for key in BUDGET_FIELDS},
    }


class Runner:
    def __init__(self, args):
        self.args = args
        self.output = args.output.resolve()
        self.binary = args.binary.resolve() if args.binary else None
        self.environment = dict(os.environ)
        for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
            self.environment[var] = "1"

    def run(self, name, case, checkpoint=None, reject=False, prescribed=False):
        target = self.output / name
        target.mkdir()
        params = case.parameters()
        if self.args.raw_face_fluxes:
            params = params.replace("hhe_probe_write=.false.", "hhe_probe_write=.true.")
        if prescribed:
            params = prescribed_parameters(replace(case, time=case.seconds / TIME, dt=0.001))
        (target / "amrvac.par").write_text(params)
        binary = str(self.binary) if self.binary else "/path/to/amrvac"
        command = [self.args.mpiexec, "-n", str(case.ranks), binary, "-i", "amrvac.par"]
        if checkpoint is not None:
            command.extend(("-if", os.path.relpath(checkpoint, target)))
        thread_exports = " ".join(f"{k}=1" for k in (
            "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS",
        ))
        script = target / "command.sh"
        script.write_text(f'#!/bin/sh\nset -eu\ncd -- "$(dirname -- "$0")"\n'
                          f'env {thread_exports} {shlex.join(command)} > run.log 2>&1\n')
        script.chmod(0o755)
        if self.args.prepare:
            return None
        print(f"RUN {name}", flush=True)
        start = perf_counter()
        with (target / "run.log").open("w") as log:
            proc = subprocess.run(command, cwd=target, stdout=log, stderr=subprocess.STDOUT,
                                  env=self.environment, timeout=self.args.timeout)
        elapsed = perf_counter() - start
        if reject:
            log = (target / "run.log").read_text()
            check(proc.returncode != 0 and "HHe restart" in log and "mismatch" in log,
                  f"{name}: expected mode rejection, see {target / 'run.log'}")
            return None
        check(proc.returncode == 0, f"{name}: exited {proc.returncode}, see {target / 'run.log'}")
        if prescribed:
            return None
        state = list(read_csv(target / "test_energy_state.csv"))
        return Result(target, case, state, elapsed)


def record_check(errors, passed, message):
    if not passed:
        errors.append(message)


def integrate_history(rows, field, endpoint_weight):
    return math.fsum((b["time_s"] - a["time_s"]) * ((1-endpoint_weight)*a[field] + endpoint_weight*b[field]) / TIME
                     for a, b in zip(rows, rows[1:]))


def dere_corona_near_1mk(temperature):
    # Native Dere_corona table values bracketing the temperatures of these tests.
    # The entries are log10(erg cm^3 s^-1), so subtract 13 for W m^3.
    t = math.log10(temperature)
    grid = ((5.95, -21.40120949), (6.0, -21.40450378), (6.05, -21.42250820))
    a, b = grid[:2] if t <= 6.0 else grid[1:]
    check(a[0] <= t <= b[0], "cooling test outside its independent reference table interval")
    return 10**(a[1] + (t - a[0]) * (b[1] - a[1]) / (b[0] - a[0]) - 13)


def cooling_reference(case, temperature, elapsed):
    ratio = case.y / (4 * (1 - case.y))
    p = 1e15
    a = ratio * p
    heat_capacity = 1.5 * KB * (2 * p + 3 * a)
    coefficient = (p + 2 * a) * p / heat_capacity

    def rate(t):
        return -coefficient * dere_corona_near_1mk(t)

    num = 1000
    dt = elapsed / num
    for _ in range(num):
        temperature += dt * rate(temperature + 0.5 * dt * rate(temperature))
    return temperature


def line_mode(cells):
    return 2 * sum((c["rho_p"] + c["rho_a"] - 1) * c["volume"] * cmath.exp(-2j * math.pi * c["x"])
                   for c in cells)


def controls(name, result, errors):
    case = result.case
    a, b = result.first, result.last
    initial, final = result.profile(a), result.profile(b)
    out = {}
    if name in ("drag", "differential_work"):
        duration = b["time_s"] - a["time_s"]
        terminal = case.force / (case.nu * VELOCITY)
        drift_theory = terminal + (case.w - terminal) * math.exp(-case.nu * duration)
        c = a["mass_p"] * a["mass_a"] / (a["mass_p"] + a["mass_a"])
        displacement = terminal * duration + (case.w - terminal) * (-math.expm1(-case.nu * duration)) / case.nu
        work = c * case.force * displacement / VELOCITY
        expected_flux = c * displacement / TIME
        thermal_gain = (b["energy"] - b["kinetic_energy"]) - (a["energy"] - a["kinetic_energy"])
        drift_error = abs(b["w_integral_code"] - drift_theory)
        momentum_error = abs(b["momentum"] - a["momentum"])
        work_error = abs(b["extra_work"] - work)
        heat_error = abs(thermal_gain - (a["kinetic_energy"] - b["kinetic_energy"] + work))
        flux_error = abs(b["he_relative_mid"] - expected_flux)
        record_check(errors, max(drift_error, momentum_error, work_error, heat_error, flux_error) < 5e-12,
                     "uniform relaxation disagrees with analytic drift, force work, He flux, momentum or heat")
        out.update(analytic_end_drift_code=drift_theory, drift_error_code=drift_error, work_error_code=work_error,
                   heatization_error_code=heat_error, momentum_error_code=momentum_error, he_flux_error_code=flux_error)
    if name == "acoustic":
        cs = math.sqrt((5 / 3) * (2 - 1.25 * case.y) * KB * TEMPERATURE / MP)
        dispersion = line_mode(final) / line_mode(initial)
        analytic_phase = -2 * math.pi * cs * case.seconds / LENGTH
        phase_error = abs(cmath.phase(dispersion * cmath.exp(-1j * analytic_phase)))
        amplitude_error = abs(abs(dispersion) - 1)
        record_check(errors, phase_error < 0.04 and amplitude_error < 0.04, "linear acoustic phase or amplitude")
        out.update(analytic_phase_rad=analytic_phase, phase_error_rad=phase_error, amplitude_error_fraction=amplitude_error)
    if name == "equilibrium":
        rho_diff = max(abs(c[k] - d[k]) for c, d in zip(initial, final) for k in ("rho_p", "rho_a"))
        temperature_diff = max(abs(c["temperature_K"] - d["temperature_K"]) for c, d in zip(initial, final))
        record_check(errors, max(rho_diff, b["w_max_code"], b["u_max_code"]) < 1e-10 and temperature_diff < 1e-4,
                     "diffusive equilibrium moved or changed temperature")
        out.update(density_change_max_code=rho_diff, temperature_change_K=temperature_diff)
    if name in ("contact", "steady_fixed"):
        temperature_diff = max(abs(c["temperature_K"] - d["temperature_K"]) for c, d in zip(initial, final))
        tolerance = 100.0 if name == "contact" else 10.0
        record_check(errors, temperature_diff < tolerance, f"{name} temperature changed by {temperature_diff:g} K")
        out["temperature_change_K"] = temperature_diff
        if name == "steady_fixed":
            for side in ("left", "right"):
                out[f"wall_heat_{side}"] = b[f"wall_heat_{side}"]
            cancellation = abs(b["wall_heat_left"] + b["wall_heat_right"]) / abs(b["wall_heat_right"])
            record_check(errors, cancellation < 1e-3, "steady T^7/2 did not balance wall heat")
            out["wall_flux_cancellation_fraction"] = cancellation
    if name == "adiabatic_mode":
        # Use the small-amplitude pure-H K04 conductivity measured at the
        # initial midpoint, then solve the independent centered heat stencil.
        c = initial[len(initial)//2]
        proton_density = c["rho_p"] * case.density_unit / MP
        cv = 3 * KB * proton_density
        diffusivity = -c["q_T_W_m2"] / (cv * c["grad_T_K_m"])
        discrete_decay = 4 * diffusivity * (case.nx / LENGTH)**2 * math.sin(math.pi / (2 * case.nx))**2
        analytic = math.exp(-discrete_decay * case.seconds)
        measured = b["temperature_mode_K"] / a["temperature_mode_K"]
        error = abs(measured - analytic)
        record_check(errors, error < 0.01 and 0 < measured < 1, "pure H adiabatic first-mode decay")
        out.update(analytic_amplitude_fraction=analytic, measured_amplitude_fraction=measured, diffusivity_m2_s=diffusivity)
    if name.startswith("warm_walls"):
        explicit = case.conduction == "explicit"
        enforce_quadrature = name != "warm_walls_sts"
        tolerance = 1e-10 if explicit else 0.01
        out["snapshot_quadrature_enforced"] = enforce_quadrature
        if explicit:
            record_check(errors, len(result.state)==round(b["it"]-a["it"])+1, "wall control lost an accepted step")
        else:
            applications, stages = b["sts_cycles"], b["sts_stages"]
            record_check(errors, applications > 0 and stages >= 3*applications,
                         "warm-wall STS averaged fewer than three RKL2 stages per application")
            out["mean_stages_per_application"] = stages / applications if applications else None
        for side in ("left", "right"):
            integral = integrate_history(result.state, f"wall_rate_{side}", 0.0 if explicit else 0.5)
            actual = b[f"wall_heat_{side}"]
            error = abs(actual - integral) / actual if actual > 0 else math.inf
            record_check(errors, actual > 0, f"warm walls {side} did not heat the column")
            record_check(errors, not enforce_quadrature or error <= tolerance,
                         f"warm walls {side}: independent snapshot quadrature differs by {error:.3g}")
            out[f"wall_{side}_snapshot_quadrature_relative_error"] = error
            out[f"wall_{side}_snapshot_quadrature_tolerance"] = tolerance
            out[f"wall_{side}_snapshot_quadrature_exceeds_tolerance"] = error > tolerance
            out[f"wall_{side}_integrated_from_saved_power_code"] = integral
            out[f"wall_{side}_discrete_heat_code"] = actual
    if name in ("cool_r08", "cool_r12", "balance_uniform"):
        expected = TEMPERATURE if case.heating != "off" else cooling_reference(case, TEMPERATURE, case.seconds)
        err = max(abs(b["T_min_K"] - expected), abs(b["T_max_K"] - expected))
        record_check(errors, err < (0.1 if case.heating != "off" else 0.5), "uniform temperature vs fixed Dere reference")
        r = case.y / (4 * (1 - case.y))
        rate = (1 + 2 * r) * 1e30 * dere_corona_near_1mk(TEMPERATURE)
        initial_loss_si = a["cooling_rate"] * case.density_unit * VELOCITY**2 / TIME
        record_check(errors, abs(initial_loss_si / rate - 1) < 1e-10, "initial loss vs Dere n_e n_p")
        if case.heating != "off":
            record_check(errors, abs(b["heating"] - b["cooling"]) < 2e-11 and b["cooling"] > 0,
                         "equal uniform fixed heating/cooling powers")
        out.update(reference_end_temperature_K=expected, temperature_error_K=err, initial_cooling_rate_W_m3=initial_loss_si)
    if case.heating == "initial_cooling":
        record_check(errors, abs(a["heating_rate"] - a["cooling_rate"]) < 2e-12,
                     "fixed background heat does not match initial loss")
        added = a["heating_rate"] * (b["time_s"] - a["time_s"]) / TIME
        record_check(errors, abs(added - b["heating"]) < 2e-10, "fixed heat power changed")
    if case.seconds >= 200.0:
        late = next(row for row in result.state if abs(row["time_s"]-180.0) < 1e-8 and row["profile"])
        scale = a["mass_a"]
        out.update(
            late_He_net_fraction=(b["he_mid"] - late["he_mid"]) / scale,
            late_He_relative_fraction=(b["he_relative_mid"] - late["he_relative_mid"]) / scale,
            late_He_relative_rate_per_s=(b["he_relative_mid"] - late["he_relative_mid"]) / (20 * scale),
        )
        last_profile = result.profile(late)
        out["late_temperature_change_K"] = max(abs(c["temperature_K"]-d["temperature_K"])
                                               for c, d in zip(last_profile, final))
        out["late_HeH_change_max"] = max(abs(c["rho_a"]/(4*c["rho_p"])-d["rho_a"]/(4*d["rho_p"]))
                                         for c, d in zip(last_profile, final))
    return out


def interpolated(rows, times, time, key):
    i = bisect_right(times, time) - 1
    if i < 0:
        return rows[0][key]
    if i + 1 == len(times):
        return rows[-1][key]
    a, b = rows[i], rows[i+1]
    blend = (time-a["time_s"]) / (b["time_s"]-a["time_s"])
    return a[key] + blend * (b[key]-a[key])


def differences(ref, other, key):
    ref_times = [row["time_s"] for row in ref.state]
    other_times = [row["time_s"] for row in other.state]
    sample_times = set(ref_times) | set(other_times)
    return max(abs(interpolated(ref.state, ref_times, t, key) -
                   interpolated(other.state, other_times, t, key)) for t in sample_times)


def compare_pair(ref, other, failures, grid_only=False, enforce=True):
    label = f"{other.path.name} vs {ref.path.name}"
    exceedances = []
    out = {"enforced": enforce, "exploratory": not enforce, "threshold_exceedances": exceedances}
    for key in ("he_mid", "he_relative_mid", "wall_heat_left", "wall_heat_right"):
        if grid_only and key != "he_relative_mid":
            continue
        err = differences(ref, other, key)
        reference = max(abs(row[key]) for row in ref.state)
        rel = 0.05 if grid_only else 0.01
        # Use the absolute tolerance for limiting He signals only.
        absolute = 1e-6 * ref.first["mass_a"] if key.startswith("he_") else 0.0
        tolerance = max(rel*reference, absolute)
        if err > tolerance:
            message = f"{label} {key} curve difference {err:g} > {tolerance:g}"
            exceedances.append(message)
            if enforce:
                failures.append(message)
        out[key] = {"maximum_difference": err, "tolerance": tolerance, "peak_reference": reference}
        out[key]["end_difference"] = other.last[key] - ref.last[key]

    if grid_only:
        # Report physical wall-adjacent cells separately. Midpoints differ
        # between meshes, so extrapolate the nearest two cell centers to each end.
        def end_values(cells, fn):
            return tuple(1.5*fn(cells[i]) - 0.5*fn(cells[j]) for i, j in ((0,1), (-1,-2)))

        a, b = ref.profile(ref.last), other.profile(other.last)
        for key, fn in (("temperature_K", lambda c: c["temperature_K"]),
                        ("HeH", lambda c: c["rho_a"] / (4 * c["rho_p"]))):
            out[f"extrapolated_wall_{key}_difference"] = tuple(y-x for x, y in zip(end_values(a, fn), end_values(b, fn)))
    else:
        a_profiles = {round(row["time_s"], 8): row for row in ref.state if row["profile"]}
        b_profiles = {round(row["time_s"], 8): row for row in other.state if row["profile"]}
        common_times = sorted(a_profiles.keys() & b_profiles.keys())
        record_check(failures, a_profiles.keys() == b_profiles.keys() and len(common_times) >= 2,
                     f"{label}: unmatched saved profiles")
        max_terr = 0.0
        per_time = []
        for t in common_times:
            a, b = ref.profile(a_profiles[t]), other.profile(b_profiles[t])
            err = max(abs(x["temperature_K"]-y["temperature_K"]) for x, y in zip(a,b))
            drift_difference = max(abs(x["drift_code"]-y["drift_code"])*VELOCITY for x, y in zip(a,b))
            max_terr = max(max_terr, err)
            per_time.append(dict(time_s=t, temperature_max_difference_K=err, drift_max_difference_m_s=drift_difference))
        if max_terr > 1000.0:
            message = f"{label}: temperature profile difference {max_terr:g} K > 1000 K"
            exceedances.append(message)
            if enforce:
                failures.append(message)
        out.update(T_profile_max_difference_K=max_terr, matched_profiles=per_time)
    if ref.wall_seconds > 0 and other.wall_seconds > 0:
        out["wall_seconds_ratio_other_to_ref"] = other.wall_seconds / ref.wall_seconds
    out["final_relative_He_integral_change"] = other.last["he_relative_mid"] - ref.last["he_relative_mid"]
    return out


def compare_results(results, failures):
    out = {}
    for wall in ("adiabatic", "fixed"):
        pairs = (
            (f"{wall}_explicit_short", f"{wall}_sts_short", False),
            (f"{wall}_explicit_40_half", f"{wall}_explicit_40", False),
            (f"{wall}_explicit_40_half", f"{wall}_sts_40", False),
            (f"{wall}_explicit_40_half", f"{wall}_sts_40_half", False),
            (f"{wall}_sts_40_half", f"{wall}_sts_40", False),
            (f"{wall}_sts_40", f"{wall}_sts_40_n32", True),
            (f"{wall}_sts_40_n128", f"{wall}_sts_40", True),
        )
        for first, second, grid_only in pairs:
            if first in results and second in results:
                out[f"{second} vs {first}"] = compare_pair(
                    results[first], results[second], failures, grid_only, enforce=not second.endswith("_n32"),
                )
        first, second = f"{wall}_explicit_40_half", f"{wall}_sts_40_unrestricted"
        if first in results and second in results:
            out[f"{second} vs {first}"] = compare_pair(results[first], results[second], failures, enforce=False)
    for strength in ("weak", "strong"):
        explicit, sts = f"fixed_{strength}_explicit_2", f"fixed_{strength}_sts_2"
        if explicit in results and sts in results:
            out[f"{sts} vs {explicit}"] = compare_pair(results[explicit], results[sts], failures)
    for suffix, enforce in (("", False), ("_refined", True)):
        first, second = "warm_walls_explicit"+suffix, "warm_walls_sts"+suffix
        if first in results and second in results:
            out[f"{second} vs {first}"] = compare_pair(results[first], results[second], failures, enforce=enforce)
    if "cool_r08" in results and "cool_r12" in results:
        a, b = results["cool_r08"], results["cool_r12"]
        source = [(1 + 2*r)*1e30*dere_corona_near_1mk(TEMPERATURE) for r in (0.08, 0.12)]
        expected_power = source[1] / source[0] - 1
        expected_cooling = (1+2*0.12)/(1+2*0.08) * (2+3*0.08)/(2+3*0.12) - 1
        observed_source = ((b.first["cooling_rate"] * b.case.density_unit) /
                           (a.first["cooling_rate"] * a.case.density_unit)) - 1
        observed_temperature = (TEMPERATURE-b.last["temperature_integral_K"]) / (
                                TEMPERATURE-a.last["temperature_integral_K"])-1
        record_check(failures, abs(observed_source-expected_power)<1e-10 and
                     abs(observed_temperature-expected_cooling)<2e-4, "initial He abundance cooling response")
        out["cooling abundance change"] = dict(
            initial_radiative_fraction=observed_source, cooling_rate_fraction_from_temperature=observed_temperature,
            expected_initial_radiative_fraction=expected_power,
            expected_initial_cooling_rate_fraction=expected_cooling,
        )
    return out


def final_snapshot(path):
    snapshots = sorted(path.glob("test[0-9][0-9][0-9][0-9].dat"))
    check(snapshots, f"no checkpoints in {path}")
    return snapshots[-1]


def compare_identical_state(label, a, b, failures):
    diff = max(abs(cell_a[key]-cell_b[key]) for cell_a, cell_b in zip(a.profile(a.last), b.profile(b.last))
               for key in ("rho_p", "rho_a", "mom_p", "mom_a", "energy"))
    record_check(failures, diff < 2e-10, f"{label}: max difference {diff:g} code units")
    return diff


def run_regressions(runner, results, reports, failures):
    control = column(conduction="sts", wall="fixed", seconds=0.4, cooling=True,
                     heating="initial_cooling", max_dt=0.003125, sample_dt=0.02)
    try:
        ref = runner.run("restart_full", control)
        mpi = runner.run("restart_mpi2", replace(control, ranks=2))
        part = runner.run("restart_checkpoint", replace(control, seconds=0.2))
        energy_snapshot = final_snapshot(part.path)
        resume = runner.run("restart_resumed_mpi2", replace(control, ranks=2), checkpoint=energy_snapshot)
        runner.run("restart_energy_to_prescribed_reject", control, checkpoint=energy_snapshot,
                   reject=True, prescribed=True)
        runner.run("restart_prescribed_checkpoint", replace(control, seconds=0.2), prescribed=True)
        runner.run("restart_prescribed_to_energy_reject", control, reject=True,
                   checkpoint=final_snapshot(runner.output / "restart_prescribed_checkpoint"))
        for result in (ref, mpi, part, resume):
            name = result.path.name
            results[name] = result
            reports[name] = metrics(result)
            failures.extend(f"{name}: {error}" for error in reports[name]["errors"])
        close("restart clock", resume.first["time_s"], 0.2, absolute=1e-11)
        comparison = {
            "serial_vs_mpi_max_cell_diff": compare_identical_state("1 vs 2 ranks", ref, mpi, failures),
            "one_shot_vs_restart_max_cell_diff": compare_identical_state("one-shot vs restart", ref, resume, failures),
            "split_integral_error": {},
        }
        for field in BUDGET_FIELDS:
            diff = abs(ref.last[field] - (part.last[field] + resume.last[field]))
            record_check(failures, diff < 2e-10, f"restart cumulative {field}: difference {diff:g}")
            comparison["split_integral_error"][field] = diff
        reports["MPI and restart"] = comparison
    except (Failure, OSError, ValueError, KeyError, subprocess.TimeoutExpired) as error:
        failures.append(f"Phase 2 restart regression: {error}")

    command = [sys.executable, "-B", str(Path(__file__).with_name("verify.py")),
               "--binary", str(runner.binary), "--output", str(runner.output / "phase1"),
               "--mpiexec", runner.args.mpiexec]
    try:
        with (runner.output / "phase1.log").open("w") as log:
            old = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT,
                                 env=runner.environment, timeout=runner.args.timeout)
        record_check(failures, old.returncode == 0, "Phase 1 regression failed, see phase1.log")
        reports["Phase 1 regression"] = dict(exit_code=old.returncode, command=shlex.join(command))
    except (OSError, subprocess.TimeoutExpired) as error:
        failures.append(f"Phase 1 regression: {error}")


def plot_results(output, results):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
    columns = {name: r for name, r in results.items()
               if r.case.problem == "hydrostatic" and r.case.seconds in (40, 200) and r.case.nx == 64 and
               r.case.dt_factor == 1.0}
    if not columns:
        columns = {name: r for name, r in results.items() if r.case.problem == "hydrostatic"}
    for name, r in columns.items():
        t = [row["time_s"] for row in r.state]
        start = r.first["mass_a"]
        axes[0,0].plot(t, [100*row["he_mid"]/start for row in r.state], label=name)
        axes[0,1].plot(t, [100*row["he_relative_mid"]/start for row in r.state], label=name)
        initial, final = r.profile(r.first), r.profile(r.last)
        x = [row["x"] * LENGTH / 1e6 for row in final]
        axes[1,0].plot(x, [row["temperature_K"]/1e6 for row in final], label=name)
        axes[1,1].plot(x, [100*((b["rho_a"]/b["rho_p"])/(a["rho_a"]/a["rho_p"])-1)
                         for a,b in zip(initial,final)], label=name)
    if not columns:
        plt.close(fig)
        return
    for ax, y in zip(axes.flat, ("He net transfer (%)", "He relative transfer (%)",
                                "Final temperature (MK)", "Final change in He/H (%)")):
        ax.set_ylabel(y)
        ax.grid(alpha=0.25)
    for ax in axes[0,:]:
        ax.set_xlabel("Time (s)")
    for ax in axes[1,:]:
        ax.set_xlabel("Position (Mm)")
    axes[0,0].legend(fontsize="small")
    fig.savefig(output / "columns.png", dpi=160)
    plt.close(fig)



def read_saved_result(path, case):
    case_log = (path / "run.log").read_text()
    seconds = re.search(r"Total timeloop took\s*:\s*(\d+(?:\.\d+)?)", case_log)
    clock = float(seconds[1]) if seconds else 0.0
    return Result(path, case, list(read_csv(path / "test_energy_state.csv")), clock)


def list_case_names(groups):
    return [name for cases in groups.values() for name in cases]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, help="1D executable built with this mod_usr.t")
    parser.add_argument("--output", type=Path, help="fresh directory outside the source tree")
    parser.add_argument("--read-runs", type=Path, help="audit existing runs without invoking AMRVAC")
    parser.add_argument("--suite", choices=("smoke", "main", "long", "regress", "all"), default="smoke")
    parser.add_argument("--case", action="append", help="run a named case, repeatable")
    parser.add_argument("--prepare", action="store_true", help="write parameters and launch scripts only")
    parser.add_argument("--list", action="store_true", help="list cases")
    parser.add_argument("--raw-face-fluxes", action="store_true", help="export one row per selected face and step in addition to integrals")
    parser.add_argument("--mpiexec", default="mpirun")
    parser.add_argument("--ranks", type=int, choices=(1, 2), default=1)
    parser.add_argument("--timeout", type=float, default=3600.0, help="seconds per run")
    parser.add_argument("--plots", action="store_true", help="plot computed runs, requires matplotlib")
    args = parser.parse_args()
    groups = test_cases()
    all_cases = {name: c for cases in groups.values() for name, c in cases.items()}
    if args.list:
        for name, cases in groups.items():
            print(f"{name}: {' '.join(cases)}")
        return 0
    if not args.output:
        parser.error("specify a fresh --output directory")
    if args.prepare and args.read_runs:
        parser.error("choose --prepare or --read-runs")
    if not (args.prepare or args.read_runs) and (not args.binary or not os.access(args.binary, os.X_OK)):
        parser.error("specify --binary pointing to an executable, --prepare, or --read-runs")
    if args.case and any(name not in all_cases for name in args.case):
        parser.error(f"unknown case; choose among {' '.join(list_case_names(groups))}")
    if args.case:
        cases = {name: all_cases[name] for name in args.case}
    elif args.suite == "all":
        cases = all_cases
    else:
        cases = groups.get(args.suite, {})
    runner = Runner(args)
    runner.output.mkdir(parents=True, exist_ok=False)
    results = {}
    reports = {}
    failures = []
    for name, case in cases.items():
        try:
            result = (read_saved_result(args.read_runs / name, case) if args.read_runs else
                      runner.run(name, replace(case, ranks=args.ranks)))
            if result is None:
                continue
            results[name] = result
            report = metrics(result)
            report["controls"] = controls(name, result, report["errors"])
            reports[name] = report
            failures.extend(f"{name}: {error}" for error in report["errors"])
            print(f"{'FAIL' if report['errors'] else 'PASS'} {name} "
                  f"E={report['relative_energy_residual']:.3g}, "
                  f"steps={report['steps']}, wall={report['wall_seconds']:.3g} s", flush=True)
        except (Failure, OSError, ValueError, KeyError, subprocess.TimeoutExpired) as error:
            failures.append(f"{name}: {error}")
            print(f"FAIL {failures[-1]}", file=sys.stderr, flush=True)
        save_summary(runner.output, reports, {}, failures)
    if not args.prepare:
        comparisons = compare_results(results, failures)
        if not args.read_runs and not args.case and args.suite in ("regress", "all"):
            run_regressions(runner, results, reports, failures)
        if args.plots and results:
            try:
                plot_results(runner.output, results)
            except ImportError as error:
                failures.append(f"plotting requires matplotlib: {error}")
        save_summary(runner.output, reports, comparisons, failures)
    for error in failures:
        print(f"FAIL {error}", file=sys.stderr)
    return int(bool(failures))


def save_summary(output, reports, comparisons, failures):
    (output / "summary.json").write_text(
        json.dumps(dict(cases=reports, comparisons=comparisons, failures=failures),
                   indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    raise SystemExit(main())
