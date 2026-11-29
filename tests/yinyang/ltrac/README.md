# Optically thin cooling and Iijima LTRAC on Yin–Yang GLM MHD

Build the 3D case in an external run directory using a separate source copy.
Run with four MPI ranks and the supplied amrvac.par. Both patches have a
radial temperature jump from 40,000 K to one million K at r=1.5. The
magnetic field is radial on the cold side and zero on the hot side.
The user callback checks the initial analytic cutoff on every active cell,
including patch edges, and checks finite positive cutoffs on subsequent steps.
Use both parameter files in order (`-i amrvac.par mixed.par`) for regridding
after the first step. Yin should then have eight level-two leaves.

For the radiative-source comparison run in three fresh directories with the
same mesh, adaptive timestep and initial condition. In the first disable both
`mhd_radiative_cooling` and `mhd_trac`, in the second disable only
`mhd_trac`, and in the third use the supplied parameters. Compare the
first-step energy in each patch with
`python3 check_cooling.py IDEAL_DIR COOLING_DIR COUPLED_DIR`.

Adding `mhd_thermal_conduction=T` with Spitzer conductivity also checks the
first-step explicit diffusion limit against the analytic cold-shell value.
The check covers both saturated and unsaturated heat flux.
