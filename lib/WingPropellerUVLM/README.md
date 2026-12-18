# WingPropellerUVLM

Source, examples, tests and studies follow the
[layout and coding conventions](CODE_STYLE.md) taken from AeroBeams. AeroBeams
files remain the read-only reference.

`WingPropellerUVLM` is the in-repository Julia package containing the modified
VortexLattice backend and the reusable wing--propeller UVLM routines used by the
AeroBeams coupling work.

The package is intentionally separate from the `AeroBeams` module. This keeps
the global free-wake aerodynamic state independent of AeroBeams' element-local
strip-theory states while allowing both packages to live and evolve in the same
repository.

## Local development

From the repository root:

```julia-repl
pkg> activate lib/WingPropellerUVLM
pkg> instantiate
pkg> test
```

or `julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/test/runtests.jl`.

To make the package available in another active Julia environment:

```julia-repl
pkg> develop path="lib/WingPropellerUVLM"
```

Then load it normally:

```julia
using WingPropellerUVLM

grid,ratio = wing_to_grid(xle,yle,zle,chord,theta,phi,ns,nc)
_,ratio,surface = grid_to_surface_panels(grid; ratios=ratio)
system = System([surface]; nw=[maximumWakeRows])
system.reference[] = Reference(Sref,cref,bref,rref,Vref,rho)
snapshot = snapshot_uvlm(system)

advance_uvlm_trial!(system,snapshot,freestream,Δt;
    repeatedPoints=repeated_trailing_edge_points(system.surfaces),
    activeWakeRows=activeWakeRows,
)

# Dimensional body-frame loads for transfer to AeroBeams:
surfaceNodalForces = imperial_nodal_forces(system)
```

The coupled AeroBeams controller should restore the same snapshot before every
outer iteration and use `advanceWake=false` for those repeated trials. After
the structural and aerodynamic interface residuals converge, call
`advance_wake!` once and then `commit_wake_rows!`.

## Documentation

The [complete library and time-marching guide](../../docs/src/wing-propeller-uvlm-library-guide.md)
explains the package architecture, source files, public functions, Imperial
load transfer, and the Chang partitioned generalized-alpha loop. The
[AeroBeams coupling blueprint](../../docs/src/wing-propeller-uvlm-coupling.md)
is the design of the geometrically exact nonlinear coupling, and the
[Pazy walkthrough](../../docs/src/pazy-uvlm-aerobeams-walkthrough.md) follows
the Pazy case through the code. The [examples README](examples/README.md)
lists the cases, and each `dev/<case>/README.md` its studies.

Reviews, plans and migration records are kept, by date, in
[docs/history](../../docs/history/README.md).

## Near-field force convention

Near-field loads follow Imperial College London's C++ UVLM implementation:
Joukovski segment forces, `-rho*A*normal*gamma_dot` unsteady panel forces, and
the same force-to-vertex transfer including its trailing-edge rule. Fluid
density is stored in `Reference`; the legacy five-argument constructor remains
valid and selects `rho=1.0`.

`Reference.rho` is the single density source for the production Imperial
near-field loads, the retained legacy force routines, and the Trefftz-plane
far-field calculation. There is no separate package-level density constant.
Changing `rho` leaves circulation and aerodynamic coefficients unchanged and
scales dimensional forces linearly.

`imperial_nodal_forces(system)` is the coupling-facing API. It returns one
matrix of dimensional `SVector{3}` body-frame forces per aerodynamic surface.
Freestream force derivatives have not yet been ported to this formulation and
are therefore disabled when Imperial near-field loads are requested; use
`derivatives=false` for the partitioned time-domain coupling.

## Source layout

- `src/backend`: modified VortexLattice implementation;
- `src/wing_propeller`: reusable grid, blade, kinematics, and initialization
  routines from `Wing_Propeller_UVLM`;
- `src/UVLMState.jl`: snapshot, restore, trial, and wake-commit operations;
- `test`: unit tests, plus example tests laid out as in AeroBeams:
  `test/examples/<category>/<Name>.jl` is a small case script,
  `test/<category>Tests.jl` runs it with `include_example` and compares its
  outputs with `matches_test_data`, and the reference data is in
  `test/newTestDataGenerators/<category>/<Name>/`. The Chang nonlinear and Pazy
  tests need AeroBeams, so `runtests.jl` runs them in the `examples`
  environment. To regenerate the reference data after an intended change of
  results, run `julia lib/WingPropellerUVLM/test/newTestDataGenerators/generateNewTestData.jl`;
- `examples`: the cases (wing-propeller, Chang linear, the nonlinear wing with
  propellers for the Chang, Pazy, Xu and Bohnisch cases, Pazy),
  each with its case file, run scripts and own checks, and
  `MovingBlockDamping.jl`, the shared damping estimator;
- `dev`: studies and investigations built on the cases: `dev/pazy`,
  `dev/chang_linear`, `dev/chang_nonlinear`, `dev/wing_propeller_aeroelastic`
  (finite-core study of the `run_case.jl` cases), `dev/chang_eigenvalue`
  ([V-g-f model](dev/chang_eigenvalue/README.md) using the same Chang wing
  structural matrices as the linear time-domain case), `dev/pazy_propeller`
  ([design study](dev/pazy_propeller/README.md) of a realistic propeller and
  nacelle for the Pazy wing), and `dev/studies`, the
  `WingPropellerUVLMStudies` package of the convergence workflow with its own
  environment (`--project=lib/WingPropellerUVLM/dev/studies`).

Legacy structural matrices, plotting scripts, and parameter sweeps are not
loaded by this package. The nonlinear structure will be supplied by AeroBeams.

The rigid rectangular-wing free-wake verification case is documented in
[`examples/README.md`](examples/README.md). It uses the same explicit
`propagate_system!` accepted-state loop as the `run_chang*` aeroelastic drivers
and produces ParaView time-series files plus mean spanwise lift results.

See `PROVENANCE.md` and `THIRD_PARTY_NOTICES.md` for source attribution.
