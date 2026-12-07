# Yin–Yang covariant edge transfer with CT-AMR

Fixed-grid defaults and the ordinary AMR path retain their original
settings. The AMR options are explicit.

```fortran
&methodlist
 yy_ct_covariant_seam_emf=T
 flux_scheme=20*'hll'
/
&mhd_list
 typedivbfix='ct'
 type_ct='uct_hll'
 mhd_b1_split=T
 mhd_uct_beta_blend=T
/
```

Set `mhd_uct_beta_blend=F` for a covariant-only control. It uses the
existing four-cell UCT plasma-beta rule from the physical magnetic field
and thermal pressure of the current RK stage. The B1 split still requires
zero prescribed potential and continuous radial boundaries on AMR.

The AMR planner partitions each receiving line at angular or radial grid
crossings. Each segment uses the donor cell's tensor-product edge
1-form built from native oriented EMF integrals. Angular edges at a radius
between donor radial nodes use physical radial interpolation weights.
A coarse native edge coincident with fine descendants reads the oriented
sum of their two line integrals. The sparse leaf directory determines
actual donor ownership. The scalar exchange packs the unchanged native
workspace before writing any level, and the mesh epoch invalidates plans
after topology or ownership changes. For highly disparate levels in
distant regions, cutting edges at the global deepest level increases plan
construction work. A finest-level field array is unnecessary.

Build the two user modules in separate directories, both outside the
development checkout. `AMRVAC_DIR` must point to a separate source copy.

```sh
export AMRVAC_DIR=/absolute/path/to/external/source
export DEVELOPER_DIR=/Library/Developer/CommandLineTools
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
tests="$AMRVAC_DIR/tests/yinyang"
guard="$tests/interface_transport/convergence/memory_guard.py"
for fixture in ct_covariant_amr ct_transport; do
  mkdir "$fixture-build"
  (
    cd "$fixture-build"
    cp "$tests/$fixture/mod_usr.t" .
    "$AMRVAC_DIR/setup.pl" -d=3 -arch=debug
    python3 "$guard" --out build-memory --limit-mib 4096 --timeout-seconds 1200 -- make -j1
  )
done
python3 "$tests/ct_covariant_amr/run.py" "$PWD/results" \
  --analytic "$PWD/ct_covariant_amr-build/amrvac" --loop "$PWD/ct_transport-build/amrvac"
```

The manufactured field is
`E=(0.2*y²+0.1*z*x, -0.3*z²+0.15*x*y, 0.4*x²-0.12*y*z)`. An independent
eight-point quadrature in physical Cartesian space prescribes and checks
native edge integrals. The analyzer combines the actual transferred edge
integrals around lower-theta faces and compares the resulting circulation
to the analytic edge integrals. It clips sampling to the same physical
area at every resolution. Raw edge files retain actual donor-level
ranges and logical indices, covering both donor directions and the sum
of fine collinear radial and angular edges. The runner also compares the
same-level adaptive path at L1 with the fixed covariant reference and
repeats the middle resolution with four MPI ranks.

The transport test advances a compact loop in both directions on the
same mismatched tree. A guide field parallel to the reference flow
brings the initial stage into the transition region of the beta rule.
The runner compares the native edge integrals before seam exchange at
identical stage beta. The first three actual SSPRK3 calls also record the seam owner, native
level and endpoints, and original and mapped edge integrals. Separate
one-step controls change only the pressure within each pair to sample
the low and high limits of the blend. The loop suite reports active
divergence, loop error relative to analytic advection and area-weighted velocity RMS on the same
physical seam band at 1.5 solar radii. The loop error includes numerical
evolution of the guide field after subtracting the uniform reference.
