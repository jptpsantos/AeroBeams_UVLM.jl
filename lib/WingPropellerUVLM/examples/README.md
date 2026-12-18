# Examples

Each case folder holds a case file with the reference values, run scripts with
their parameters at the top (`nothing` takes the case-file value), and the
case's own checks. Studies and investigations built on these cases are in
[`../dev`](../dev).

| Folder or file | Contents |
|:--|:--|
| [`wing_propeller_aeroelastic`](wing_propeller_aeroelastic) | Xu, Bohnisch and Chang wing–propeller cases run by one `run_case.jl` (`surfaceVelocity`: `:finite_difference` or `:analytic` UVLM surface velocity; `structuralLoad`: `:total`, `:perturbation` or `:trimmed_total`, the full load released from the static deflection); trim scripts in `run_trim.jl` and `run_bohnisch_tractor_trim.jl` |
| [`chang_linear_aeroelastic`](chang_linear_aeroelastic/README.md) | Chang wing with two propellers, linear structure, Imperial near-field loads, windmilling or thrusting trim |
| [`nonlinear_wing_propeller`](nonlinear_wing_propeller/README.md) | Nonlinear AeroBeams wing with propellers: Chang case; Pazy wing with one windmilling propeller (Bohnisch-type benchmark blade, practical 6 in fixed-pitch blade or Xu's rotor scaled, at a constant rpm or a constant pitch; rigid, beam or locked pylon; mount stiffness from the whirl speed); Xu and Bohnisch cases of `wing_propeller_aeroelastic`, compared with the linear model |
| [`pazy_aerobeams_coupled`](pazy_aerobeams_coupled/README.md) | Pazy wing, AeroBeams structure coupled with the UVLM |
| `rectangular_wing_free_wake.jl` | Rigid wing with a free wake; described below |
| `prescribed_wing.jl` | Smallest prescribed-motion use of the model, operating-point and solver constructors |
| `AeroBeamsCoupling.jl` | Structural checkpoint and nodal-wrench helpers shared by the AeroBeams-coupled cases |
| `MovingBlockDamping.jl` | Moving-block damping estimator shared by the cases and the studies |
| `bifurcation` | Time-domain bifurcation helpers |

The AeroBeams-coupled cases (`nonlinear_wing_propeller` and Pazy) need AeroBeams 1.0 and
Julia 1.13 or newer. Instantiate their shared environment once from the
repository root:

```powershell
julia +1.13 --project=lib/WingPropellerUVLM/examples -e 'using Pkg; Pkg.instantiate()'
```

and run them with `--project=lib/WingPropellerUVLM/examples`. The
wing–propeller cases, the linear Chang case and the rigid UVLM scripts run in
the package environment, `--project=lib/WingPropellerUVLM`.

For the package architecture, the public API and the UVLM time step used by
the examples, see the
[WingPropellerUVLM library guide](../../../docs/src/wing-propeller-uvlm-library-guide.md).

## Rigid rectangular wing with a free wake

`rectangular_wing_free_wake.jl` follows the explicit accepted-state stepping
pattern used by the `run_chang*` aeroelastic drivers. Each physical step:

1. copies the accepted surface into `previous_surfaces`;
2. snapshots the accepted aerodynamic history;
3. calls `advance_uvlm_trial!`, which restores the snapshot and invokes
   `propagate_system!`;
4. commits exactly one new wake row; and
5. records total and sectional lift coefficients.

The rigid example performs one aerodynamic trial per step. In a partitioned
AeroBeams analysis, steps 2--3 may be repeated for each structural iterate, but
step 4 must occur only after the coupled solution is accepted.

From the repository root, run:

```powershell
julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/examples/rectangular_wing_free_wake.jl
```

On a fresh clone, instantiate the package dependencies once with
`julia --project=lib/WingPropellerUVLM -e "using Pkg; Pkg.instantiate()"`.

The defaults define a 7.5 m by 1 m rectangular wing at 5 degrees angle of
attack and 100 m/s. The full-span lattice has 30 spanwise by 4 chordwise panels.
The time step is one quarter of the chord-passage time, the simulation lasts 15
chord-passage times, and the reported mean uses the final five chord-passage
times. Air density is 1.225 kg/m^3 and is supplied directly to `Reference` for
the Imperial near-field force evaluation and coefficient normalization.

Outputs are written under `examples/output/rectangular_wing_free_wake`:

- a ParaView `.pvd` time collection and time-indexed `.vtm` files;
- `lift_history.csv`;
- `mean_lift_distribution.csv`;
- `mean_lift_distribution.svg`; and
- `summary.txt`.

With the Imperial near-field force implementation, the default case gives the
following regression values when averaged over the final five chord-passage
times:

| Quantity | Value |
| --- | ---: |
| Mean `CL` from `body_forces` | `0.3894275619460095` |
| Mean `CL` from sectional integration | `0.3894275619460094` |
| Mean lift | `17889.328626894807 N` |

The agreement of the two independently assembled lift coefficients is also
checked by the package test suite at a smaller lattice size.

The wing, flow, lattice, time-marching and output parameters are set at the
top of the script. For a fast smoke run, set `spanwisePanels = 8`,
`chordwisePanels = 2`, `convectiveTimes = 2.0` and
`averagingConvectiveTimes = 1.0`.
