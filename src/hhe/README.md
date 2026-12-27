# One-dimensional H–He transport

Use `setup.pl -d=1 -v=1`, import `mod_hhe` in the problem module, select
Cartesian coordinates, and call `hhe_activate()` from `usr_init`.
The default closure uses `time_stepper='onestep'` and
`time_integrator='Forward_Euler'`. The [dynamic heat fluxes](#dynamic-heat-fluxes)
use adaptive SSPRK3 and require periodic boundaries.
Set `refine_max_level=1`, `limiter='minmod'`, and
`flux_scheme='hll'` or `'tvdlf'`. Use the global timestep with
`courantpar <= 0.5` and the default FV options. Periodicity applies to all
flux variables. Sealed ends use symmetric density, antisymmetric
momentum, and symmetric total energy when that variable is active.
The alternative is user-defined ghosts for all flux variables. The
numerical H and He fluxes are both zero. The wall momentum flux retains
thermal pressure.

## State, units, and forces

`hhe_model`, `hhe_energy` and `hhe_two_temperature` in `&hhe_list` select the state layout at startup.

| Model | Conserved variables | Primitive variables | Public slot indices |
| --- | --- | --- | --- |
| `diffusion` | `rho, m1, rhoa` | `rho, v1, rhoa` | `rho_, mom_, rho_a_` |
| `two_ion`, `hhe_energy=.false.` (default) | `rhop, mp, rhoa, ma` | `rhop, vp, rhoa, va` | `rho_p_, mom_p_, rho_a_, mom_a_` |
| `two_ion`, `hhe_energy=.true.` | `rhop, mp, rhoa, ma, e` | `rhop, vp, rhoa, va, p` | `rho_p_, mom_p_, rho_a_, mom_a_, e_` |
| Same with `hhe_two_temperature=.true.` | append `ee` | append `pe` | append `ee_` |

Here `rhop` and `rhoa` are proton and alpha mass densities. The electron
number density is $n_e=n_p+2n_\alpha$. The electron velocity is
$u_e=(n_pu_p+2n_\alpha u_\alpha)/n_e$ from zero parallel current.
Electrons have negligible inertia. In the default common-temperature model the total pressure is
$p=k_B T(2n_p+3n_\alpha)$. Thus $c_T^2=(k_B T/m_p)(2-5Y/4)$ for a
fixed mixture at He mass fraction $Y$. The two-ion Riemann solver uses
a conservative bound on the coupled ion/electron pressure speeds.

The length, mass-density, and velocity scales are `hhe_length_unit`
[m], `hhe_density_unit` [kg m⁻³], and `hhe_velocity_unit` [m s⁻¹].
They default to 1. Pressure is in units of $\rho_0 v_0^2$ and time in
units of $L_0/v_0$. `hhe_temperature` [K] sets the reference temperature
at coordinate zero and `hhe_temperature_gradient` [K m⁻¹] sets a linear
reference profile. With prescribed temperature, the dynamics evaluate
this profile at centers and faces. Periodic domains require a constant
reference temperature and admit spatially varying evolved temperature.
`hhe_gravity` and `hhe_delta_acceleration` are in m s⁻². Gravity acts
on the total mass and the differential acceleration acts as equal and
opposite forces of magnitude $C\,\Delta a$, where
$C=\rho Y(1-Y)$. Restart snapshots identify the model, variable layout
and normalization, which must match the new run. The common-energy
snapshot physics name is `hhe_two_ion_e`.

The Coulomb and K04 closures assume a fully ionized mixture, linearized
drag and fast local equilibration of the heat-flow moments.
Check that the local relative drift is subthermal
and the collision mean free path is small compared with the temperature
and density scale lengths in physical applications. The terminal model
also requires the drift relaxation time to be short compared with the
flow evolution time.

## Flux and source update

For $w=u_\alpha-u_p$, the relative He mass flux is $Cw$ and the H
correction has the opposite sign. The diffusion solver uses the
upwind face mass fraction times the numerical total mass flux plus
$Cw$. It computes $w$ from the local terminal balance of the projected
species pressure gradient, differential force, and Coulomb drag.
The projection uses $(-Y,1-Y,2n_\alpha/n_e-Y)$ on $(p,\alpha,e)$;
common gravity cancels in this projection. A hydrostatic pressure
gradient can drive separation. `hhe_thermal_force=.true.` uses the K04
heat-flux moments, adding the gradient force and modifying the effective
relative friction by the heat flux proportional to $w$.

The two-ion update evolves both momenta. Its conservative fluxes
contain $p_p+(1-f)p_e$ and $p_\alpha+fp_e$, where
$f=2n_\alpha/n_e$. The paired source terms $-p_e\partial_s f$ and
$+p_e\partial_s f$ complete the electron-pressure contribution. They
sum to zero, leaving one electron pressure in the total momentum
flux. The cell update freezes the relative impulse of the FV step and
integrates the resulting scalar forced drag equation exactly for
frozen coefficients, while keeping the summed momentum from the FV
and gravity update. The face predictor for continuity uses the
matching frozen-pressure and external-force step mean. For a
relaxation rate $\nu$ and step $h$, the starting velocity enters the
endpoint with weight $e^{-\nu h}$ and the step mean with weight
$(1-e^{-\nu h})/(\nu h)$. The face update also retains the residual of
the relative HLL/TVDLF flux over the centered instantaneous drift,
weighted by $e^{-\nu h}$. This numerical blend retains the weak-drag
Riemann transport and removes its composition diffusion at leading
order in the strong-drag limit. The overall time integration is first
order.

`hhe_balance='diffusive'` uses the analytic isothermal finite-abundance
static column with vanishing relative force. The solver reconstructs
perturbations around this reference, differences its face pressures
in gravity, and removes its discrete relative pressure residual.
`hhe_balance='uniform_y'` supports the total pressure of a
uniform-composition hydrostatic column for the linear temperature
profile. The relative pressure force remains active for sedimentation
and thermal-force tests. `hhe_reference_density` and
`hhe_reference_y` specify the reference density in code units and the
He mass fraction at coordinate zero. `hhe_reference_state` evaluates
its ion densities at a code coordinate.

## Evolved common energy

Initialize primitive slot `e_` with the total pressure in code units
and call `phys_to_conserved` to store
$E=\tfrac12(\rho_pu_p^2+\rho_\alpha u_\alpha^2)+\tfrac32p$.
`hhe_thermodynamics` provides SI number densities and the pressure
from the reference temperature for initial conditions.
`hhe_state_temperature(wcell)` returns kelvin from a conserved
cell. The pressure perturbation relative to the reference column
is limited along with the species-density perturbations.

The energy flux carries both ion kinetic energies and the enthalpy
$\tfrac52\sum_{j=p,\alpha,e}p_j u_j$. The numerical correction to
the ion mass flux also corrects the advective momentum and energy
fluxes. The electron enthalpy follows the ion charge flux.
The characteristic-speed bounds extend the range of the two ion
velocities by $2\sqrt{k_BT/m_p}$ on each side. Adaptive steps also
limit the explicitly transported relative enthalpy and drift heat.

Drag converts relative kinetic energy to heat at fixed total energy.
The imposed difference in acceleration supplies work from the
physical step-mean drift. With static gravity the face update carries
$F_E+\Phi F_\rho$, where $\Phi=-g_\parallel(s-s_{\mathrm{left}})$.
Subtracting the cell potential times the change in local mass recovers
the stored $E$. The integral of $E+\rho\Phi$ balances wall heat input
and external sources. Common energy with nonzero constant gravity
requires a sealed domain.

The optional `&hhe_heat_list` controls heat flux and volume sources.

| Key | Choices or units |
| --- | --- |
| `hhe_conduction` | `off` (default), `explicit`, `sts` (RKL2) |
| `hhe_wall` | `adiabatic` (default) or `fixed` at sealed ends |
| `hhe_t_left`, `hhe_t_right` | Positive fixed wall temperatures in K |
| `hhe_cooling` | Enables fixed `Dere_corona` losses normalized by $n_e n_p$ |
| `hhe_heating` | `off` (default), `constant`, `initial_cooling`, `user` |
| `hhe_heating_rate` | Constant volumetric heating in W m⁻³ |

Both conduction methods use the K04 temperature-gradient heat flux.
Enabling conduction also enables the paired K04 thermal force and
drift correction to momentum. The heat flux proportional to drift
uses the physical step-mean relative speed in the finite-volume
update. Fixed walls impose zero species mass flux and evaluate the
temperature-gradient heat flux over a half-cell distance. Adiabatic
walls impose zero total heat flux. A fixed explicit step is checked
against the conductive stability limit. Volume heating and cooling
use adaptive steps. `initial_cooling` fixes the heating to the
loss rate of the analytic reference column evaluated at startup.

For `hhe_heating='user'`, associate `hhe_user_heating` from `mod_hhe_heat`
with a function of `(x,t,dt)` before calling `hhe_activate()`. Use meters
and seconds. Return the nonnegative volume heating rate in W/m³ averaged
over the step, or its instantaneous value at `dt=0`. The
[pulse driver](../../tests/hhe/two_temperature/mod_usr.t) integrates a
finite pulse over the part of the step that overlaps the heating interval.

## Independent electron temperature

Enable `hhe_two_temperature=.true.` with `hhe_model='two_ion'`,
`hhe_energy=.true.`, `hhe_transport='coulomb'` and `hhe_thermal_force=.true.`.
Both ion densities must be strictly positive. Slot 5 still stores total
energy or total pressure. Slot 6 stores electron **internal energy** or
electron pressure. Set both primitive pressures before conversion.
Use symmetric energy ghosts for both variables at reflecting walls.
The default physics identifier is `hhe_two_ion_2t`. Restart with the same layout,
units and physics settings. The parameter file still supplies the closure.

`hhe_temperatures(cell,primitive)` returns [Ti,Te] in K. The scalar
`hhe_state_temperature` returns the heat-capacity weighted mean in K.
Protons and alphas have independent velocities and share Ti. Charge
flux determines electron advection. The electron equation contains
compression, the electron heat flux and the electron share of collision
work. The total energy already includes all internal conversion.

The local coefficients follow Killie et al. (2004), equations 14 and
20–26. The three steady heat flows use two independent gradient columns
and a drift column. The default `hhe_work_mode='kinetic'` in `&hhe_list`
uses the pair decomposition of Hunana (2025), C6 and C28, evaluated
through degree two for the truncated Killie distribution (5).
This extension depends on the chosen distribution. The K04 temperature
exchange alone does not fix the quadratic terms. Sensitivity modes
`mass`, `ions` and `capacity` respectively retain just the partner-mass
share, deposit all work in ions or use heat capacities. All four keep
the antisymmetric zeroth-order temperature exchange.

Additional `&hhe_heat_list` settings apply to this mode.

| Key | Meaning |
| --- | --- |
| `hhe_te_left`, `hhe_te_right` | Electron wall temperatures in K. Zero means inherit the corresponding ion value `hhe_t_left` or `hhe_t_right`. |
| `hhe_electron_fraction` | Electron fraction of the imposed heat input, 0 to 1, default 1. Radiative losses use Te and debit both electron and total energy. |
| `hhe_exchange_scale` | Multiplier of the two-way temperature exchange only. Use 1 for physical runs. |

For the default `hhe_closure='C'`, use `explicit` or `sts` for complete energy transport. The
`off` setting is useful in homogeneous tests. It suppresses heat-flux
divergence while retaining the moment response in the collision force.
RKL2 updates both energy slots with fixed momenta. In 2T the full STS
cycle follows advection (`sourcetype_sts=1`, the effective 2T default).
The post-step hook integrates the forced temperature difference, with
nonlinear midpoint rates. Keep `typesourcesplit='sfs'`. Do not use
`sf` or `ssf` since they bypass that hook. The complete step is
first order. Invalid internal energies abort the step.

`hhe_electron_budget` in `mod_hhe_heat` returns the integrated electron
wall inputs and signed temperature exchange. `hhe_work_budget` in
`mod_hhe_phys` returns electron compression, electron work, pair work and
the counterfactual kinetic loss at the no-collision endpoint. The last two
can differ when the FV impulse also changes the drift. Both routines
are collective and return code energies per area since process startup.
See [the 1D tests](../../tests/hhe/two_temperature/README.md).

## Dynamic heat fluxes

Choose `hhe_closure` in `&hhe_list` for the two-temperature model.
The first six slots are unchanged. Initialize each additional heat flux
in units of `unit_pressure * unit_velocity` in both state representations.

| Closure | Evolved heat fluxes | `hhe_conduction` in `&hhe_heat_list` | Restart identifier |
| --- | --- | --- | --- |
| `C` (default) | None, all three fluxes are algebraic | `sts` with `sourcetype_sts=1` or `explicit` | `hhe_two_ion_2t` |
| `I` | Proton and alpha (`qp_`, `qa_`) | `sts` with `sourcetype_sts=2` for split electron conduction | `hhe_2t_I` |
| `D` | Proton, alpha and electron (`qp_`, `qa_`, `qe_`) | `off` because all three fluxes evolve explicitly | `hhe_2t_D` |

The STS split setting belongs in `&sts_list`. For I and D use
`time_stepper='threestep'`, `time_integrator='ssprk3'`, `dtpar=-1`,
at least two ghost cells, and periodic boundaries for all 8 or 9 variables.
Keep `hhe_work_mode='kinetic'`, `hhe_exchange_scale=1` and
`hhe_q_inertia=1` for physical runs. Disable gravity, differential
acceleration and cooling. Heating can be `off` or `user`. Restart with
the original closure, units and heating parameters.

The dynamic fluxes target smooth, positive states on a fixed uniform
one-dimensional grid. The default spatial flux uses a central stencil
with damping. `hhe_full_hll=.true.` is a dissipation check for D with
HLL. Shock and wall tests are outside the validated dynamic regime.
Check the actual STS stage count in time refinements of I. At small
steps a single explicit stage can limit the time accuracy.

## Transport options and diagnostics

| Key | Choices or units |
| --- | --- |
| `hhe_transport` | `coulomb` (default), `none`, `constant_d`, `constant_nu` |
| `hhe_ln_lambda` | Positive Coulomb logarithm, default 20 |
| `hhe_diffusivity` | Prescribed He diffusion in m² s⁻¹ with `constant_d`, diffusion model only |
| `hhe_collision_frequency` | Prescribed relative drag rate in s⁻¹ with `constant_nu` |
| `hhe_fixed_eos_y` | Fixed EOS fraction for prescribed diffusion or pure transport tests, default −1 uses the local composition |

With `none`, the diffusion model carries composition with the mixture
and the two-ion model evolves pressure-coupled collisionless ions.
The global step is limited by the acoustic CFL. The terminal diffusion
model also limits the step using the face diffusion and drift scales.
A conservative donor-mass cap limits the relative flux where a
species reservoir would otherwise be exhausted. The code stops on
invalid densities. A cap in a smooth calculation indicates inadequate
step size or resolution for the targeted flux.

Set `hhe_probe_face` to a grid-face coordinate to append selected
fluxes to `<base_filename>_hheflux_<rank>.csv`, one owner per face.
`hhe_probe_boundaries` includes the domain ends and
`hhe_probe_all_faces` records the complete profile. All columns use
code units. Integrate `he_flux * dt` for the signed net He mass
crossing per unit area. `he_relative_flux` is the correction to the
upwind mixture carriage. `w_mean` is the corresponding effective
relative speed and `cap_active` reports an applied donor cap.
Common-energy probes also record `w_physical` before the Riemann
and donor-cap corrections and `energy_flux` through the finite-volume
faces. This flux includes explicit conduction when used. RKL2 wall
heat is accumulated separately.

Set `hhe_probe_write=.false.` to accumulate budgets without writing
face CSV. `hhe_probe_budget` returns rank-local time integrals
of the selected face's total and relative He flux, plus total mass
and He mass fluxes at both walls if they are probed. Both wall mass
fluxes are oriented in the positive coordinate direction.
The optional final arguments return total and relative H fluxes at
the selected face. `hhe_delta_work` is the rank-local integrated
energy supplied by the differential test force. These integrals
start afresh on restart. Heat budgets, including each wall's inward
heat, are available from `hhe_heat_budget` in `mod_hhe_heat`.

The public read-only integer `hhe_cap_count` counts applied donor caps
on owned faces, whether or not those faces are probed. Each MPI rank
starts at zero. Sum the rank-local counters for the executable-wide
count. A restarted executable starts a fresh count. Snapshots carry
no accumulated count.
