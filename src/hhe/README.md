# One-dimensional H–He transport

Use `setup.pl -d=1 -v=1`, import `mod_hhe` in the problem module, select
Cartesian coordinates, and call `hhe_activate()` from `usr_init`. Set
`refine_max_level=1`, `time_stepper='onestep'`,
`time_integrator='Forward_Euler'`, `limiter='minmod'`, and
`flux_scheme='hll'` or `'tvdlf'`. Use the global timestep with
`courantpar <= 0.5` and the default FV options. Periodicity applies to all
flux variables. Sealed ends use symmetric density and antisymmetric
momentum ghosts, or user-defined ghosts for all flux variables. Their
numerical H and He fluxes are both zero. The wall momentum flux retains
thermal pressure.

## State, units, and forces

`hhe_model` in `&hhe_list` selects the state layout at startup.

| Model | Conserved variables | Primitive variables | Public slot indices |
| --- | --- | --- | --- |
| `diffusion` | `rho, m1, rhoa` | `rho, v1, rhoa` | `rho_, mom_, rho_a_` |
| `two_ion` | `rhop, mp, rhoa, ma` | `rhop, vp, rhoa, va` | `rho_p_, mom_p_, rho_a_, mom_a_` |

Here `rhop` and `rhoa` are proton and alpha mass densities. The electron
number density is $n_e=n_p+2n_\alpha$. The electron velocity is
$u_e=(n_pu_p+2n_\alpha u_\alpha)/n_e$ from zero parallel current.
There is no electron inertia or evolved energy. All species have the
same prescribed temperature, and the total pressure is
$p=k_B T(2n_p+3n_\alpha)$. Thus $c_T^2=(k_B T/m_p)(2-5Y/4)$ for a
fixed mixture at He mass fraction $Y$. The two-ion Riemann solver uses
a conservative bound on the coupled ion/electron pressure speeds.

The length, mass-density, and velocity scales are `hhe_length_unit`
[m], `hhe_density_unit` [kg m⁻³], and `hhe_velocity_unit` [m s⁻¹].
They default to 1. Pressure is in units of $\rho_0 v_0^2$ and time in
units of $L_0/v_0$. `hhe_temperature` [K] sets the temperature at
coordinate zero and `hhe_temperature_gradient` [K m⁻¹] sets a linear
profile. A periodic run uses constant temperature. The same profile
is evaluated at cell centers for the pressure gradients and at the
face for pressure, wave speeds, and transport coefficients.
`hhe_gravity` and `hhe_delta_acceleration` are in m s⁻². Gravity acts
on the total mass and the differential acceleration acts as equal and
opposite forces of magnitude $C\,\Delta a$, where
$C=\rho Y(1-Y)$. Restart snapshots identify the model, variable layout
and normalization, which must match the new run.

The temperature is maintained externally. The Coulomb and K04 closures
assume a fully ionized mixture with linearized drag and slow heat-flux
moment evolution. Check that the local relative drift is subthermal
and the collision mean free path is small compared with the temperature
and density scale lengths in physical applications. The terminal model
also requires the drift relaxation time to be short compared with the
flow evolution time. Heat conduction, heating, ionization, and energy
exchange with the temperature reservoir are outside this evolution.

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

The public read-only integer `hhe_cap_count` counts applied donor caps
on owned faces, whether or not those faces are probed. Each MPI rank
starts at zero. Sum the rank-local counters for the executable-wide
count. A restarted executable starts a fresh count. Snapshots carry
no accumulated count.
