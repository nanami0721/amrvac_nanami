# H–He transport unit tests

Run from the AMRVAC tree root with GNU Fortran and Perl available.

```sh
tests/hhe/transport/test_transport
```

The runner preprocesses the module with `vacpp.pl -d=1 -v=1` and uses a fresh directory under `../transport-build`. It enables bounds checks and floating-point traps. A failed check exits nonzero.

## Reference values

The finite-abundance reference uses $T=10^6$ K, $n_p=10^{15}$ m⁻³, $n_\alpha/n_p=0.08$, and a common Coulomb logarithm of 20. The drift reference uses uniform composition, an upward coordinate, and a prescribed total pressure gradient of $-274\rho$ Pa/m.

| Quantity | Expected value |
| --- | ---: |
| Pure H proton conductivity prefactor | $8.54364\times10^{-12}$ W m⁻¹ K⁻⁷ᐟ² |
| Pure H electron conductivity prefactor | $2.25792\times10^{-10}$ W m⁻¹ K⁻⁷ᐟ² |
| Bare projected drag $K_*$ | $8.31524\times10^{-13}$ kg m⁻³ s⁻¹ |
| Effective projected drag $K_{\mathrm{eff}}$ | $7.13729\times10^{-13}$ kg m⁻³ s⁻¹ |
| Drift at $\partial_s T=0$ with K04 feedback enabled | −114.664 m/s |
| Drift at $\partial_s T=0.03$ K/m | +94.8658 m/s |
| Temperature gradient at reversal | 0.0164173 K/m |

## Closure and limits

The scalar SI routines assume a fully ionized, common-temperature $p,\alpha,e$ mixture with negligible electron inertia, zero parallel current, small ion drift and local collision-dominated heat flow. The tests also cover analytical hydrostatic force balance, pairwise momentum exchange, trace abundances, both pure-ion endpoints and rejected inputs.

The Coulomb pairs use $K_{ij}=\rho_i\nu_{ij}=\rho_j\nu_{ji}$. With ion drift $w=u_\alpha-u_p$ and $f=2n_\alpha/n_e$, the bare projection is $K_*=K_{p\alpha}+f^2K_{pe}+(1-f)^2K_{\alpha e}$. A pivoted three-species solve gives $q=q_T+q_w w$ from the steady central heat-flow moments. The middle coefficient of $B^{(4)}_{ij}$ in Eq. (30) is $-171/70$. [Killie et al. (2004), Eqs. (25)–(30), (37)–(38)](https://doi.org/10.1086/382023)

If $Lq$ is the projected pairwise thermal force, the combined collision force is $Lq_T-K_{\mathrm{eff}}w$, where $K_{\mathrm{eff}}=K_*-Lq_w$. Either use this combined force or add the full $L(q_T+q_w w)$ to the bare drag $-K_*w$. With $K_{\mathrm{eff}}$, adding the drift term again counts the heat-flow response twice. Setting $\partial_s T=0$ still leaves $q_w w$, so a pure-drag reference uses the separate Coulomb routine.

At exact pure H and pure He, $K_*$, $K_{\mathrm{eff}}$, and the projected thermal force are zero. The surviving ion and electrons still conduct heat. In the caller, the exact pure endpoints have zero relative species mass flux and require a branch before division by the projected drag.
