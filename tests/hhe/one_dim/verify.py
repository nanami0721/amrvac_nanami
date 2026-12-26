#!/usr/bin/env python3
"""Build-independent MPI-AMRVAC H-He acceptance checks. Uses the standard library."""
import argparse
import cmath
import csv
from dataclasses import dataclass, replace
import math
import os
from pathlib import Path
import subprocess
import sys


MP = 1.67262192369e-27
ME = 9.1093837015e-31
KB = 1.380649e-23
QE = 1.602176634e-19
EPS0 = 8.8541878128e-12
WAVE = 2 * math.pi
LENGTH = 1e6
VELOCITY = 1e5
TIME = LENGTH / VELOCITY
TEMPERATURE = 1e6
GRAVITY = -274.0
Y_REFERENCE = 0.32 / 1.32
D_CODE = 0.02


class Failure(RuntimeError):
    pass


@dataclass(frozen=True)
class Case:
    model: str
    problem: str
    y: float = Y_REFERENCE
    nx: int = 64
    ranks: int = 1
    time: float = 0.125
    dt: float = 0.001
    u: float = 0.0
    w: float = 0.0
    gravity: float = 0.0  # SI
    force: float = 0.0  # Differential acceleration, SI
    gradient: float = 0.0  # SI
    thermal: bool = False
    transport: str = "coulomb"
    nu: float = 0.0  # SI
    balance: str = "none"
    boundary: str = "periodic"
    all_faces: bool = False

    @property
    def t_base(self):
        return TEMPERATURE - 0.5 * LENGTH * self.gradient

    @property
    def potential(self):
        return -self.gravity * LENGTH * MP / (KB * self.t_base)

    @property
    def density_unit(self):
        middle = 1.0
        cs_factor = 2 - 1.25 * self.y
        contrast = self.gradient * LENGTH / self.t_base
        if self.problem == "hydrostatic":
            if contrast:
                middle = (1 + 0.5 * contrast) ** (-1 - self.potential / (contrast * cs_factor))
            else:
                middle = math.exp(-0.5 * self.potential / cs_factor)
        return MP * 1e15 / ((1 - self.y) * middle)


@dataclass(frozen=True)
class Result:
    path: Path
    case: Case
    state: list
    faces: dict

    def flux(self, position, key):
        return math.fsum(row["dt"] * row[key] for row in self.faces[position])

    def profile(self, last=True):
        it = int(self.state[-1 if last else 0]["it"])
        files = sorted(self.path.glob(f"test_profile_{it:06d}_*.csv"))
        check(len(files) == self.case.ranks, f"{self.path}: missing profiles at iteration {it}")
        cells = sorted((row for f in files for row in read_csv(f)), key=lambda row: row["x"])
        check(len(cells) == self.case.nx, f"{self.path}: profile cell count")
        return cells


def check(condition, detail):
    if not condition:
        raise Failure(detail)


def close(label, value, expected, *, rel=0.0, absolute=0.0):
    check(
        math.isclose(value, expected, rel_tol=rel, abs_tol=absolute),
        f"{label}: {value:.12g}, expected {expected:.12g} (rtol={rel:g}, atol={absolute:g})",
    )


def read_csv(path):
    with path.open(newline="") as handle:
        for raw in csv.DictReader(handle, skipinitialspace=True):
            row = {key.strip(): float(value) for key, value in raw.items()}
            check(all(math.isfinite(value) for value in row.values()), f"Non-finite diagnostic in {path}")
            yield row


def par_file(c):
    size = 4 if c.model == "two_ion" else 3
    if c.boundary == "sealed":
        boundary = ",".join(repr(kind) for kind in ("symm", "asymm", "symm", "asymm")[:size])
    else:
        boundary = f"{size}*'{c.boundary}'"
    block = math.gcd(c.nx // 2, 16)
    if block < 4:
        raise Failure("Choose an even grid divisible by eight")
    probe_walls = ".true." if c.boundary == "sealed" else ".false."
    thermal = ".true." if c.thermal else ".false."
    probe_all = ".true." if c.all_faces else ".false."
    fixed_y = c.y if c.problem == "sine" else -1.0
    return f"""&filelist
 base_filename='test'
 autoconvert=.false.
/
&stoplist
 time_max={c.time:.17e}
 dtmin=1.0e-15
 final_dt_reduction=.true.
/
&methodlist
 time_stepper='onestep'
 time_integrator='Forward_Euler'
 flux_scheme=20*'hll'
 limiter=20*'minmod'
/
&boundlist
 typeboundary_min1={boundary}
 typeboundary_max1={boundary}
/
&meshlist
 refine_max_level=1
 block_nx1={block}
 domain_nx1={c.nx}
 xprobmin1=0.0
 xprobmax1=1.0
/
&paramlist
 courantpar=0.4
 dtpar={c.dt:.17e}
 slowsteps=0
/
&hhe_list
 hhe_model='{c.model}'
 hhe_length_unit={LENGTH:.17e}
 hhe_density_unit={c.density_unit:.17e}
 hhe_velocity_unit={VELOCITY:.17e}
 hhe_temperature={c.t_base:.17e}
 hhe_temperature_gradient={c.gradient:.17e}
 hhe_gravity={c.gravity:.17e}
 hhe_delta_acceleration={c.force:.17e}
 hhe_thermal_force={thermal}
 hhe_transport='{c.transport}'
 hhe_diffusivity={D_CODE * LENGTH**2 / TIME:.17e}
 hhe_collision_frequency={c.nu:.17e}
 hhe_balance='{c.balance}'
 hhe_reference_density=1.0
 hhe_reference_y={c.y:.17e}
 hhe_probe_face=0.5
 hhe_probe_boundaries={probe_walls}
 hhe_probe_all_faces={probe_all}
 hhe_fixed_eos_y={fixed_y:.17e}
/
&hhe_case
 problem='{c.problem}'
 abundance={c.y:.17e}
 bulk_speed={c.u:.17e}
 tracer_amp={min(0.025, 0.2*c.y, 0.2*(1-c.y)):.17e}
 drift={c.w:.17e}
 potential={c.potential:.17e}
 temp_contrast={c.gradient*LENGTH/c.t_base:.17e}
 case_density_unit={c.density_unit:.17e}
 case_temperature={c.t_base:.17e}
/
"""


class Runner:
    def __init__(self, binary, output, mpiexec):
        self.binary = binary
        self.output = output
        self.mpiexec = mpiexec

    def run(self, name, case, checkpoint=None, incompatible=False):
        target = self.output / name
        target.mkdir(parents=True, exist_ok=False)
        (target / "amrvac.par").write_text(par_file(case))
        command = [self.mpiexec, "-n", str(case.ranks), str(self.binary)]
        if checkpoint is not None:
            command.extend(["-if", os.path.relpath(checkpoint, start=target)])
        environment = dict(os.environ)
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                    "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
            environment[key] = "1"
        with (target / "run.log").open("w") as logfile:
            run = subprocess.run(
                command, cwd=target, stdout=logfile, stderr=subprocess.STDOUT,
                env=environment, timeout=120,
            )
        if incompatible:
            log = (target / "run.log").read_text()
            check(run.returncode != 0 and "HHe restart physics/model mismatch" in log,
                  f"{target}: expected restart physics/model rejection, see run.log")
            print("PASS", name)
            return None
        check(run.returncode == 0, f"{target}: MPI-AMRVAC exited with {run.returncode}, see run.log")
        state = list(read_csv(target / "test_state.csv"))
        check(len(state) >= 2, f"{target}: missing initial/advanced state")
        for row in state:
            check(min(row["rho_p_min"], row["rho_a_min"]) > 0,
                  f"{target}: nonpositive species density at iteration {row['it']:g}")
            check(row["cap_count"] == 0,
                  f"{target}: donor cap activated by iteration {row['it']:g}")
        close(f"{target} final time", state[-1]["time"], case.time, absolute=1e-12)
        faces = {}
        for filename in sorted(target.glob("test_hheflux_*.csv")):
            for row in read_csv(filename):
                check(row["cap_active"] == 0, f"{target}: active flux cap in a smooth validation case")
                x = round(row["x"], 12)
                faces.setdefault(x, []).append(row)
        for rows in faces.values():
            rows.sort(key=lambda row: row["time"])
        for x in ((0.0, 0.5, 1.0) if case.boundary == "sealed" else (0.5,)):
            rows = faces.get(x, [])
            check(len(rows) == len(state) - 1,
                  f"{target}: expected one updated flux at x={x} per accepted step, got {len(rows)}")
            for row, begin, end in zip(rows, state, state[1:]):
                close(f"{target} x={x} probe time", row["time"], begin["time"], absolute=2e-12)
                close(f"{target} x={x} probe dt", row["dt"], end["time"] - begin["time"], absolute=2e-12)
        result = Result(target, case, state, faces)
        if case.boundary == "sealed":
            verify_sealed(result)
        else:
            verify_conservation(result)
        return result


def verify_conservation(result):
    start = result.state[0]
    for row in result.state[1:]:
        for key in ("mass", "he"):
            close(f"{result.path.name} integrated {key}", row[key], start[key], absolute=2e-12)


def verify_sealed(result):
    verify_conservation(result)
    for x in (0.0, 1.0):
        for row in result.faces[x]:
            for key in ("he_flux", "mass_flux", "he_relative_flux"):
                close(f"{result.path.name} wall {key}", row[key], 0.0, absolute=2e-13)
    carried = 0.0
    initial_he_left = result.state[0]["he_left"]
    middle = result.faces[0.5]
    lower = result.faces[0.0]
    for n, row in enumerate(result.state[1:]):
        carried += middle[n]["dt"] * (lower[n]["he_flux"] - middle[n]["he_flux"])
        close(f"{result.path.name} left He mass budget", row["he_left"] - initial_he_left,
              carried, absolute=2e-12)


def compression(runner, c, label):
    c = replace(c, problem="compression", u=0.35,
                transport="constant_nu" if c.model == "two_ion" else "none", nu=2e7)
    result = runner.run(label, c)
    tol = 2e-7 if c.model == "two_ion" else 5e-13
    check(max(row["y_error"] for row in result.state) < tol,
          f"{label}: uniform Y perturbed during transport")
    for row in result.faces[0.5]:
        close(f"{label} mass-consistent He flux", row["he_flux"],
              c.y * row["mass_flux"], absolute=tol)
    check(abs(result.state[-1]["rho2"] - result.state[0]["rho2"]) > 1e-5,
          f"{label}: density variance did not change during compressible flow")
    close(f"{label} total momentum", result.state[-1]["momentum"], result.state[0]["momentum"],
          absolute=2e-12)
    print(f"PASS {label} max |Y-Y0|={max(row['y_error'] for row in result.state):.3e}")
    return result


def sine(runner, c, label, *, moving, diffusion, adaptive=False):
    u = 0.35 if moving else 0.0
    d = D_CODE if diffusion else 0.0
    dt = min(c.dt, 0.2 / c.nx, 0.2 / (D_CODE * c.nx**2))
    c = replace(c, problem="sine", time=0.5, dt=-1.0 if adaptive else dt, u=u,
                transport="constant_d" if diffusion else "none")
    result = runner.run(label, c)
    first, last = result.state[0], result.state[-1]
    a0 = complex(first["sin_y"], first["cos_y"])
    a = complex(last["sin_y"], last["cos_y"]) / a0
    analytic = cmath.exp(complex(-d * WAVE**2 * c.time, -WAVE * u * c.time))
    dfit = -math.log(abs(a)) / (WAVE**2 * c.time)
    phase_error = abs(cmath.phase(a / analytic))
    if adaptive:
        largest_dt = max(row["dt"] for row in result.faces[0.5])
        check(2 * D_CODE * c.nx**2 * largest_dt <= 1.0 + 1e-12,
              f"{label}: adaptive step exceeds the explicit diffusion stability limit")
    for row in result.profile():
        close(f"{label} frozen density", row["rho_p"] + row["rho_a"], 1.0, absolute=2e-12)
        close(f"{label} frozen velocity", row["mom_p"] + row["mom_a"], u, absolute=2e-12)
    if not moving and not diffusion:
        close(f"{label} static numerical diffusivity", dfit, 0.0, absolute=1e-12)
    if moving and not diffusion:
        check(abs(dfit) < 0.1 * D_CODE, f"{label}: numerical diffusion {dfit} exceeds 10% of D")
    check(phase_error < 0.06, f"{label}: phase error {phase_error} radians")
    check(abs(dfit - d) < 0.12 * D_CODE, f"{label}: fitted D={dfit}, expected {d}")
    error = abs(a - analytic)
    print(f"PASS {label} D_fit={dfit:.8g} phase_error={phase_error:.3e} mode_error={error:.3e}")
    return error


def freefall(runner, c, label):
    c = replace(c, problem="homogeneous", gravity=GRAVITY)
    result = runner.run(label, c)
    for row in result.state:
        target_u = GRAVITY * TIME * row["time"] / VELOCITY
        close(f"{label} momentum", row["momentum"], row["mass"] * target_u, absolute=2e-12)
        close(f"{label} differential motion", row["w_max"], 0.0, absolute=2e-12)
        close(f"{label} uniform Y", row["y_error"], 0.0, absolute=2e-12)
    for row in result.faces[0.5]:
        close(f"{label} relative flux", row["he_relative_flux"], 0.0, absolute=2e-12)
    print(f"PASS {label} u_end={result.state[-1]['momentum'] * VELOCITY:.8g} m/s")
    return result


def equilibrium(runner, c, label):
    c = replace(c, problem="equilibrium", gravity=GRAVITY, boundary="sealed",
                balance="diffusive", all_faces=True)
    result = runner.run(label, c)
    check(len(result.faces) == c.nx + 1, f"{label}: missing equilibrium face diagnostics")
    peak = max(abs(row["w_mean"]) for face in result.faces.values() for row in face)
    u_max = max(row["u_max"] for row in result.state)
    w_max = max(peak, max(row["w_max"] for row in result.state))
    # A 100 m/s separation target permits less than 1 m/s of spurious motion.
    check(max(u_max, w_max) * VELOCITY < 1.0,
          f"{label}: equilibrium u={u_max * VELOCITY} m/s, w={w_max * VELOCITY} m/s")
    first, last = result.profile(last=False), result.profile()
    error = max(abs(b[key] - a[key]) for a, b in zip(first, last)
                for key in ("rho_p", "rho_a"))
    check(error < 2e-6, f"{label}: equilibrium density drift {error}")
    print(f"PASS {label} max |u|={u_max * VELOCITY:.3e} m/s max |w|={w_max * VELOCITY:.3e} m/s")
    return result


def force_reference(c):
    """Independent midpoint projection for the initially uniform abundance column."""
    y = c.y
    r = y / (4 * (1 - y))
    f = 2 * r / (1 + 2 * r)
    rho = MP * 1e15 / (1 - y)
    concentration = rho * y * (1 - y)
    f_pressure = (y - 3 * r / (2 + 3 * r)) * rho * c.gravity
    if c.transport == "constant_nu":
        resistance = c.nu * concentration
        f_thermal = 0
    elif c.thermal:
        check(abs(y - Y_REFERENCE) < 1e-12, "K04 numeric reference requires r=0.08")
        resistance = 7.137e-13
        f_thermal = 4.985e-9 * c.gradient
    else:
        np = 1e15
        na, ne = r * np, (1 + 2 * r) * np
        coefficient = (4 * math.sqrt(2 * math.pi) / 3 * 20
                       * (QE**2 / (4 * math.pi * EPS0))**2 / (KB * TEMPERATURE)**1.5)
        kpa = coefficient * np * na * math.sqrt(MP * (4 / 5)) * 4
        kpe = coefficient * np * ne * math.sqrt(MP * ME / (MP + ME))
        kae = coefficient * na * ne * math.sqrt(4 * MP * ME / (4 * MP + ME)) * 4
        resistance = kpa + f*f*kpe + (1-f)**2*kae
        f_thermal = 0
    return (f_pressure + f_thermal) / resistance / VELOCITY, concentration / resistance / TIME


def hydro(runner, c, label, *, gradient=0.0, thermal=False, gravity=GRAVITY,
          checkpoint=None, incompatible=False):
    c = replace(c, problem="hydrostatic", gravity=gravity, boundary="sealed",
                balance="uniform_y", gradient=gradient, thermal=thermal)
    result = runner.run(label, c, checkpoint, incompatible)
    if incompatible:
        return None
    flux = result.flux(0.5, "he_relative_flux")
    net = result.flux(0.5, "he_flux")
    terminal, tau = force_reference(c)
    if terminal == 0.0:
        close(f"{label} constant-pressure relative flux", flux, 0.0, absolute=2e-12)
        close(f"{label} constant-pressure net flux", net, 0.0, absolute=2e-12)
    else:
        check(flux * terminal > 0, f"{label}: incorrect cumulative drift sign ({flux})")
        check(net * terminal > 0, f"{label}: incorrect cumulative net He crossing ({net})")
    if checkpoint is None:
        first = result.faces[0.5][0]
        factor = 1.0 if c.model == "diffusion" else mean_development(first["dt"] / tau)
        close(f"{label} local initial drift", first["w_mean"], terminal * factor,
              rel=0.05, absolute=5e-8)
    print(f"PASS {label} relative integral={flux:+.8e} net integral={net:+.8e} "
          f"initial step-mean w={result.faces[0.5][0]['w_mean'] * VELOCITY:+.6g} m/s")
    return result


def mean_development(z):
    # 1 - (1-exp(-z))/z, with cancellation avoided at small z.
    if z < 1e-4:
        return z * (0.5 - z * (1/6 - z/24))
    return 1 + math.expm1(-z) / z


def drag(runner, c, label, *, z, force, w):
    # For fixed dt, z is the ratio of the fluid timestep to the drift relaxation time.
    c = replace(c, problem="homogeneous", time=c.dt, force=force, w=w,
                transport="constant_nu", nu=z / (c.dt * TIME))
    result = runner.run(label, c)
    nu = c.nu * TIME
    terminal = force * TIME / (VELOCITY * nu)
    for row in result.state[1:]:
        t = row["time"]
        start_w = w if c.model == "two_ion" else 0.0
        expected_w = start_w * math.exp(-nu*t) - terminal * math.expm1(-nu*t)
        close(f"{label} total momentum", row["momentum"], 0.0, absolute=2e-12)
        if c.model == "two_ion":
            close(f"{label} final cell drift", row["w_mean"], expected_w, rel=3e-10, absolute=2e-14)
    concentration = c.y * (1 - c.y)
    for row in result.faces[0.5]:
        if c.model == "two_ion":
            prev_w = terminal + (w - terminal) * math.exp(-nu * row["time"])
            step_z = nu * row["dt"]
            predicted = prev_w * (-math.expm1(-step_z) / step_z) + terminal * mean_development(step_z)
        else:
            predicted = terminal
        close(f"{label} used step-mean drift", row["w_mean"], predicted, rel=3e-10, absolute=2e-14)
        for key in ("he_flux", "he_relative_flux"):
            close(f"{label} used {key}", row[key], concentration * predicted,
                  rel=3e-10, absolute=2e-14)
    moved = result.flux(0.5, "he_relative_flux")
    print(f"PASS {label} nu dt={z:g}, integral={moved:+.8e}")
    return result


def compare_runs(label, a, b, *, relative_tolerance, absolute_tolerance=2e-12):
    for v in ("he_relative_flux", "he_flux"):
        close(f"{label} integrated {v}", b.flux(0.5, v), a.flux(0.5, v),
              rel=relative_tolerance, absolute=absolute_tolerance)
    for cell_a, cell_b in zip(a.profile(), b.profile()):
        for key in ("x", "rho_p", "rho_a", "mom_p", "mom_a"):
            close(f"{label} profile {key}", cell_b[key], cell_a[key], absolute=absolute_tolerance)


def thermal_suite(runner, c, prefix):
    isothermal = hydro(runner, c, f"{prefix}_thermal_+0", thermal=True)
    hydro(runner, c, f"{prefix}_thermal_-0.03", gradient=-0.03, thermal=True)
    pure_drag = hydro(runner, c, f"{prefix}_pure_drag_gravity")
    key = "he_relative_flux"
    check(abs(isothermal.flux(0.5, key)) > abs(pure_drag.flux(0.5, key)),
          f"{prefix}: K04 drift feedback at zero gradient must reduce effective resistance")
    hydro(runner, c, f"{prefix}_constant_p_pure_drag", gradient=0.03, gravity=0.0)
    hydro(runner, c, f"{prefix}_constant_p_thermal_only", gradient=0.03, gravity=0.0, thermal=True)
    resolutions = (c.nx // 2, c.nx, c.nx * 2)
    coarse, middle, fine = [
        hydro(runner, replace(c, nx=n, dt=min(c.dt, 0.14 / n)),
              f"{prefix}_thermal_positive_{n}", gradient=0.03, thermal=True)
        for n in resolutions
    ]
    close(f"{prefix} finest-grid cumulative relative flux", fine.flux(0.5, key),
          middle.flux(0.5, key), rel=0.05)
    dt_reduction = hydro(runner, replace(fine.case, dt=fine.case.dt / 2),
                         f"{prefix}_thermal_positive_{fine.case.nx}_half_dt",
                         gradient=0.03, thermal=True)
    close(f"{prefix} halved-step cumulative relative flux", dt_reduction.flux(0.5, key),
          fine.flux(0.5, key), rel=0.05)
    mpi = hydro(runner, replace(fine.case, ranks=3 - fine.case.ranks),
                f"{prefix}_thermal_positive_{fine.case.nx}_mpi",
                gradient=0.03, thermal=True)
    compare_runs(prefix + " MPI 1/2", fine, mpi, relative_tolerance=2e-9)
    print(f"PASS {prefix} thermal convergence "
          f"j_int={[r.flux(0.5, key) for r in (coarse, middle, fine, dt_reduction)]}")


def restart_suite(runner, c, prefix):
    step = 2 ** math.floor(math.log2(min(c.dt, 0.14 / c.nx)))
    full_time = max(0.0625, min(c.time, 0.125))
    half_time = math.floor(full_time / (2 * step)) * step
    full_time = 2 * half_time
    c = replace(c, dt=step, time=full_time)
    full = hydro(runner, c, prefix + "_full")
    part = hydro(runner, replace(c, time=half_time), prefix + "_checkpoint")
    files = sorted(part.path.glob("test[0-9][0-9][0-9][0-9].dat"))
    check(files, f"{part.path}: no restart snapshot")
    checkpoint = files[-1]
    restarted = hydro(runner, replace(c, ranks=3-c.ranks), prefix + "_resumed", checkpoint=checkpoint)
    close(prefix + " restart clock", restarted.state[0]["time"], half_time, absolute=1e-13)
    for key in ("mass_flux", "he_flux", "he_relative_flux"):
        end_integral = part.flux(0.5, key) + restarted.flux(0.5, key)
        close(prefix + " split restart cumulative " + key, end_integral,
              full.flux(0.5, key), absolute=2e-12)
    for a, b in zip(full.profile(), restarted.profile()):
        for key in ("x", "rho_p", "rho_a", "mom_p", "mom_a"):
            close(prefix + " restart " + key, a[key], b[key], absolute=2e-12)
    other = "diffusion" if c.model == "two_ion" else "two_ion"
    hydro(runner, replace(c, model=other), prefix + "_wrong_mode",
          checkpoint=checkpoint, incompatible=True)
    print("PASS", prefix, "split restart with changed MPI rank count")


def drag_suite(runner, c, prefix):
    # Code-unit differential acceleration is 0.03. The force density supplied
    # to the two ions has equal magnitude C*F and opposite signs.
    force = 0.03 * VELOCITY / TIME
    c = replace(c, dt=min(c.dt, 0.1 / c.nx))
    if c.model == "two_ion":
        drag(runner, c, prefix + "_pure_drag", z=1.0, force=0.0, w=0.02)
        for z in (1e-3, 1.0, 1e3, 1e6):
            drag(runner, c, f"{prefix}_force_z{z:g}", z=z, force=force, w=0.0)
    for z in (1e3, 1e6):
        # The diffusion closure is also checked independently in drag().
        if c.model == "diffusion":
            drag(runner, c, f"{prefix}_steady_z{z:g}", z=z, force=force, w=0.0)
        else:
            two = drag(runner, c, f"{prefix}_relax_z{z:g}", z=z, force=-force, w=0.0)
            diff = drag(runner, replace(c, model="diffusion"), f"{prefix}_limit_z{z:g}",
                        z=z, force=-force, w=0.0)
            key = "he_relative_flux"
            close(f"{prefix} strong-collision first-order cumulative flux {z:g}",
                  two.flux(0.5, key), diff.flux(0.5, key), rel=0.002, absolute=1e-15)
    if c.model == "two_ion":
        c = replace(c, transport="constant_nu", nu=1e4)
        two = hydro(runner, c, prefix + "_strong_column")
        diff = hydro(runner, replace(c, model="diffusion"), prefix + "_strong_column_limit")
        close(f"{prefix} spatially varying strong-collision cumulative relative flux",
              two.flux(0.5, "he_relative_flux"), diff.flux(0.5, "he_relative_flux"), rel=0.05)


def sine_suite(runner, c, prefix):
    for moving in (False, True):
        tag = "moving" if moving else "static"
        for diffusion in (False, True):
            transport = "D" if diffusion else "D0"
            errors = [
                sine(runner, replace(c, nx=n), f"{prefix}_{tag}_{transport}_{n}",
                     moving=moving, diffusion=diffusion)
                for n in (c.nx // 2, c.nx, c.nx * 2)
            ]
            # The static D=0 case remains constant through every update.
            if diffusion or moving:
                check(errors[2] < 0.85 * errors[0], f"{prefix} {tag} {transport}: grid errors {errors}")
    n = 2 * c.nx
    sine(runner, replace(c, nx=n, dt=min(c.dt, 0.2 / (D_CODE*n*n)) / 2),
         f"{prefix}_moving_D_{n}_half_dt", moving=True, diffusion=True)
    sine(runner, replace(c, nx=n), f"{prefix}_moving_D_{n}_adaptive",
         moving=True, diffusion=True, adaptive=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", required=True, type=Path, help="1D executable built with mod_usr.t")
    parser.add_argument("--output", required=True, type=Path, help="fresh directory for inputs and results")
    parser.add_argument("--mpiexec", default="mpirun")
    parser.add_argument("--case", default="all",
                        choices=("all", "compression", "sine", "freefall", "equilibrium",
                                 "settling", "thermal", "drag", "restart"))
    parser.add_argument("--model", default="both", choices=("both", "diffusion", "two_ion"))
    parser.add_argument("--nx", type=int, default=64, help="nominal grid, multiple of 16")
    parser.add_argument("--ranks", type=int, default=1, choices=(1, 2))
    parser.add_argument("--dt", type=float, default=0.001, help="nominal step in code units")
    parser.add_argument("--y", type=float, default=Y_REFERENCE, help="initial or base He mass fraction")
    args = parser.parse_args()
    if args.nx < 32 or args.nx % 16:
        parser.error("--nx must be at least 32 and divisible by 16")
    if not 0 < args.y < 1 or not 0 < args.dt <= 0.14 / args.nx:
        parser.error("Require 0 < --y < 1 and 0 < --dt <= 0.14/--nx")
    if args.case in ("all", "thermal") and not math.isclose(args.y, Y_REFERENCE, abs_tol=1e-12):
        parser.error("K04 thermal acceptance uses r=0.08, giving Y=0.32/1.32")
    if args.case == "sine" and args.model == "two_ion":
        parser.error("Prescribed constant-D sine is a diffusion-mode operator test")
    binary = args.binary.resolve()
    if not binary.is_file() or not os.access(binary, os.X_OK):
        parser.error(f"Executable unavailable at {binary}")
    runner = Runner(binary, args.output.resolve(), args.mpiexec)
    models = ("diffusion", "two_ion") if args.model == "both" else (args.model,)
    try:
        runner.output.mkdir(parents=True, exist_ok=False)
        for model in models:
            c = Case(model=model, problem="", y=args.y, nx=args.nx, ranks=args.ranks, dt=args.dt)
            if args.case in ("all", "compression"):
                compression(runner, c, model + "_compression")
            if args.case in ("all", "sine") and model == "diffusion":
                sine_suite(runner, c, model + "_sine")
            if args.case in ("all", "freefall"):
                freefall(runner, c, model + "_freefall")
            if args.case in ("all", "equilibrium"):
                equilibrium(runner, c, model + "_equilibrium")
                if args.case == "all":
                    equilibrium(runner, replace(c, y=4e-6), model + "_equilibrium_trace")
            if args.case in ("all", "settling"):
                hydro(runner, c, model + "_settling")
                if args.case == "all":
                    hydro(runner, replace(c, y=4e-4), model + "_settling_trace")
            if args.case in ("all", "thermal"):
                thermal_suite(runner, c, model)
            if args.case in ("all", "drag"):
                drag_suite(runner, c, model)
            if args.case in ("all", "restart"):
                restart_suite(runner, c, model + "_restart")
    except (Failure, OSError, ValueError, KeyError, subprocess.TimeoutExpired) as error:
        print(f"FAIL {error}", file=sys.stderr)
        return 1
    print(f"All requested H-He checks passed. Run directory {runner.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
