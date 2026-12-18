# Nonlinear wing–propeller systems with AeroBeams

This example couples a geometrically nonlinear AeroBeams 1.0 wing, with one or
more propellers on pylons, to the WingPropellerUVLM aerodynamics. Use Julia
1.13 or newer and instantiate the shared `examples/Project.toml` environment
once; it resolves the checked-out AeroBeams and UVLM packages together.

The folder follows the layout of `wing_propeller_aeroelastic`:

- `cases/`: one case file per case, each a function that returns the editable
  settings;
- `src/`: the `NonlinearWingPropeller` module;
- `run_case.jl`: runs the case selected by `caseName`;
- `run_windmilling_trim.jl`: the zero-torque blade angles of the Pazy rotor
  (`cases/data/pazy_windmilling_trim.csv`);
- `plot_case.jl`: plots a saved history in the layout of the linear Chang plots;
- `validation/`: tests and checks, with `validation/runtests.jl`.

One driver, `create_NonlinearWingPropellerProblem(config)`, runs four cases.
`reference_parameters(name)` returns the settings of a case file, and
`config.model` selects the wing:

| `model` | Case file | Wing and propeller | Supports |
|---|---|---|---|
| `:chang` | `cases/chang_case.jl` | Chang's wing and rotor | `:reduced`, `:rigid_pylon`, `:beam_pylon` |
| `:pazy` | `cases/pazy_case.jl` | Pazy wing with tip rod; one windmilling rotor: Bohnisch-type blade (constant rpm or constant pitch) or Xu's rotor scaled | `:rigid_pylon`, `:beam_pylon` |
| `:xu` | `cases/xu_case.jl` | Xu's case of `wing_propeller_aeroelastic` | `:rigid_pylon` |
| `:bohnisch` | `cases/bohnisch_case.jl` | Bohnisch's case of `wing_propeller_aeroelastic` | `:rigid_pylon` |

The Chang tabulated wing/pylon/rotor data and reference support blocks are
loaded by `src/ChangReference.jl` from the same files used by
`chang_linear_aeroelastic` (`src/chang_model_parameters.jl` and
`src/chang_structural_model.jl`), so both projects share one Chang definition.
The Xu and Bohnisch cases read the case files of `wing_propeller_aeroelastic`,
so the nonlinear and linear models of those cases share one definition and
can be compared (see [Xu and Bohnisch cases](#xu-and-bohnisch-cases-verification-against-the-linear-model)).

The complete derivation of the wing–propeller coupling, including every
inertial, gyroscopic, elastic and aerodynamic coupling term and the linear
limit, is in [FORMULATION.md](FORMULATION.md). Section 13 covers the Pazy case
and Section 14 the Xu and Bohnisch cases. The typeset copy
[FORMULATION.pdf](FORMULATION.pdf) predates Sections 13 and 14.

## Run a case

From the repository root:

```powershell
julia +1.13 --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/nonlinear_wing_propeller/run_case.jl
```

Set `caseName` (`:chang`, `:pazy`, `:xu` or `:bohnisch`) and `support` at the
top of `run_case.jl`, with the other main parameters; `nothing` keeps the value
of the case file. Some parameters belong to some cases only (the Pazy scaling,
the Chang trim speed, the Bohnisch mount stiffnesses, and so on); the script
stops with an error if one is set for a case that does not use it. To plot a
saved history again:

```powershell
julia +1.13 --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/nonlinear_wing_propeller/plot_case.jl
```

The rest of this section and the next three describe the Chang case; the Pazy,
Xu and Bohnisch cases follow.

Edit `cases/chang_case.jl` for all run settings. It follows the layout of
`chang_linear_aeroelastic/chang_case.jl`: one function,
`chang_case_defaults()`, returns flat, commented groups `wing`,
`propeller`, `simulation`, `aerodynamic`, `wake`, `structural`, `excitation`,
`solver`, `initialization`, `pylon` and `output`. The main choices (support,
initialization mode, airspeed, azimuth step) are variables at the top of that
function. `reference_parameters(:chang)` re-reads the file on every call, so an
edit reaches the next run without restarting Julia. The validation scripts start
from these defaults and override only mesh sizes and durations.

Three support formulations are selected with `support` in `run_case.jl` or
`cases/chang_case.jl`:

| `support` | Pylon | Pitch/yaw |
|---|---|---|
| `:reduced` | Chang assumed mode, φ = s²/2L | 2 relative coordinates; the hub moves (L/2)θ |
| `:rigid_pylon` | Rigid body hinged at a pivot (Bohnisch mount, `rigid_pylon` group) | 2 rigid rotations about the pivot |
| `:beam_pylon` | AeroBeams beam, with the rotor at its tip | Pylon-tip rotations |

See FORMULATION.md §3.4–3.5 and §8.

The example adds the shared environment to `LOAD_PATH` when launched from
another project. Running a case does not change any environment. In a restricted environment
where Julia cannot write its normal compiled cache, add
`--compiled-modules=existing` to the command. Initial compilation can take time.

The default 0.25 s case is a response demonstration, not a sufficient duration
for establishing a flutter boundary. Increase the duration and unperturbed
settling interval for damping identification.

## Two structural formulations

`solver.support=:reduced` retains two relative support coordinates per rotor,
pitch and yaw, on a fully nonlinear AeroBeams wing. Its objective reduced
kinetic energy preserves the current Chang reference mass blocks at zero
relative deformation, including both acceleration cross-blocks. A moving-CM
extension and SE(3) momentum transport retain finite wing-carrier motion.
Relative support deformation and intrinsic modal inertia remain a reduced,
small-relative-deformation approximation. The configured angle limit stops an
analysis outside its intended range.

`solver.support=:beam_pylon` replaces those two coordinates and their support
mass/stiffness with nonlinear AeroBeams pylon elements. A separate physical
rotor mass/inertia and spin momentum are applied at each physical tip. There is
no duplicate reduced support or `PointInertia` at the tip. The rotor follows
the pylon-tip orientation without independent bearing pitch/yaw coordinates.

The default beam-pylon properties need physical calibration:

- `EI_pitch=K_pitch*L` and `EI_yaw=K_yaw*L` match tip rotational compliance
  under a pure tip moment. They do not imply equal modal frequencies or
  effective inertias to Chang's calibrated reduced model.
- Pylon distributed mass uses the Chang mass-per-length datum. Its default
  sectional rotary inertia is an explicit configurable assumption.
- Rotor mass is blade count times blade mass. Its polar spin inertia uses
  Chang's calibrated `Ix_prop`; absent measured data, transverse inertia uses
  the thin axisymmetric disk assumption `J_transverse=Ix_prop/2`.
- Supply `pylon.rotor_inertia_tensor` or transverse inertia when measured
  rotor/nacelle data are available. `pylon.rotor_mass` and `spin_inertia`
  independently specify carried assembly mass and independently spinning polar
  inertia. Stationary nacelle mass is not invented.

The initial beam-pylon variation has no material damping. Nonzero reduced
support damping or global reference Rayleigh damping is rejected rather than
silently interpreted as a nonlinear beam constitutive law. The reduced
variation supports the reference relative viscous damping.

## Gyroscopic terms and coordinate conventions

All interface poses and physical wrenches use UVLM axes U=(chord aft, span, up).
Wing section directors b=(span, chord aft, down) map to U with

```text
R_U_b = [0 1 0; 1 0 0; 0 0 -1].
```

AeroBeams WM parameters are used through their actual rotation tensor. Parameter
rates are differentiated through that tensor to obtain physical angular
velocity and acceleration; they are never treated as Euler angles.

Chang support coordinates use `Rrel=Ry(theta)*Rz(-psi)` and prescribed blade
spin `Rx(-Omega*t)`. The added spin momentum is initially `[-Ix*Omega,0,0]`
in U. The reduced component retains wing–wing, wing–relative,
relative–wing and relative–relative gyroscopic blocks. The complete gyro matrix
is skew and does no mechanical work. In the beam-pylon variation the same
physics enters through the finite-rotation nodal moment

```text
M_inertia = J_world*alpha + omega × (J_world*omega + H_spin).
```

Ordinary AeroBeams inertia alone does not contain this prescribed independent
shaft spin. Setting aerodynamic RPM or adding a point inertia is insufficient.

## Nonlinear wing and the Chang reference

The wing is an actual AeroBeams mixed beam model with finite displacement and
rotation. UVLM supplies its aerodynamics; native `AeroSurface` loads are off.
Full 6×6 Chang spatial inertia blocks, including eccentric mass and products
of inertia, are conservatively reconstructed as element densities. Section
compliance is integrated across every tabulated stiffness break point.

This preserves the local mass data but differs from Chang's nodal lumping and
cubic Euler–Bernoulli element. The AeroBeams element has constant compliance
and uses a large finite shear stiffness. Its physical curvature convention
also requires transforming the sign of bending cross-stiffness. The legacy
Chang bending-slope convention should not be assumed to give identical matrix
entries under a single unexamined rotation sign map.

Run `dev/chang_nonlinear/validation/compare_wing_modes.jl` to export 8/16/32-element structural modal
comparisons. Differences are reported, not hidden by retuning the wing. These
are dry wing modes, not free-wake aeroelastic eigenvalues.

The current adapter supports a straight, constant-x wing elastic axis. A
different reference line must be implemented explicitly rather than silently
represented by the same straight beam. Wing nodes and pylon nodes have explicit
global maps; adding a pylon cannot make a wingtip output refer to its tip.

## Aerodynamic and structural load transfer

One global UVLM system contains the wing and every physical blade. Wing and
blade wakes are owned by that system. All interference is enabled by default;
wing image symmetry is disabled for the initially asymmetric installation.

The new interface preserves unique physical surface IDs separately from
interference groups. It also handles the facade's vector-symmetry constructor
locally, without changing the backend.

The initial adapter requires a fixed positive vortex core and the corrected
`:imperial` force model. Factor-only cores and legacy force formulas are
rejected explicitly rather than silently replaced.

Paired dimensional vortex-vertex forces and force-application positions are
used. The wing load map is the transpose of its spanwise motion interpolation,
including the quarter-panel vortex offsets. Each rotor's forces reduce to a
force and moment about its actual hub. The wing motion and load maps are the
shared `SectionMap` of `examples/AeroBeamsCoupling.jl`, also used by Pazy. With
the default mesh (one structural element per spanwise panel) each lattice
station is a beam node, which is SHARPy's one-strip-per-node map.

`solver.surface_velocity` sets the surface velocity seen by the UVLM.
`:finite_difference` (default) differences the accepted and trial grids.
`:analytic` uses the rigid-section and rotor kinematics at the end of the step,
`ṙ + ω × o` per node plus the whirl and spin rates of the rotor, as in SHARPy
(FORMULATION.md, Section 9.3).

The reduced variation preserves Chang's distinct full physical hub offset and
half-length modal arm. Both its grid motion and generalized load projection
use the same effective modal center. The beam-pylon variation has no modal arm:
its complete wrench acts once at the actual pylon tip and is transmitted to
the wing by the beam assembly.

## Strong time coupling and initialization

The native nonlinear AeroBeams residual and analytic Jacobian are augmented
with the rotor component's attachment residual. Only the small attachment and
relative-coordinate block is centrally differentiated. Structural Newton
updates spin terms at each iterate. The aerodynamic load remains fixed during
that mechanical solve.

AeroBeams retains its first-order trapezoidal integration. Relative support
and nodal attachment parameter histories use compatible average-acceleration
Newmark updates. Every FSI trial uses the same accepted history. Configuration,
attachment velocity, aerodynamic load and final coupled mechanical residual
are checked before acceptance. Rotor azimuth comes from physical target time.
Circulation and wakes commit once; failed trials restore the accepted clocks
and structural/rotor state.

`initialization.mode=:mean_equilibrium` performs the following:

1. Hold structural geometry fixed and rotate/develop all wakes.
2. Check revolution-to-revolution mean loads, endpoint loads and circulation.
3. Solve the mean-loaded nonlinear wing/support equilibrium.
4. Repeat until loads and structural state converge.
5. Seed the dynamic system with that shape, developed wake and consistent phase.

Mean loads are retained throughout dynamics. No trim baseline is subtracted.
This is a mean equilibrium, not a fully coupled periodic structural orbit.
Allow subsequent dynamic settling before applying a stability perturbation.
Mean initialization requires an integer number of timesteps per revolution;
the default azimuth-based timestep satisfies that requirement.

A periodic aerodynamic state is a checked condition, not a guarantee. The
8×3 wing / 3×2 blade check with 72 propeller wake rows and a 5° azimuth increment
did not meet a 0.1% periodic tolerance in twelve revolutions. Its trim was
rejected; that tolerance was not relaxed. Use `mode=:unloaded` to study a
startup transient, or refine/settle the aerodynamic model before accepting
loaded periodic initialization. The verification record distinguishes those
two kinds of response.

Chang case: `solver.speed_policy=:fixed_rpm` keeps configured RPM fixed when changing
airspeed. `:fixed_advance_ratio` retains the existing Chang speed/RPM scaling (the
Pazy case uses `propeller.operation` instead).
Prescribed-speed torque is external to the reduced shaft description; this
version does not solve motor, governor or windmilling shaft dynamics.

## Verification and stability study

Run all focused tests:

```powershell
julia --compiled-modules=existing --project=. lib/WingPropellerUVLM/examples/nonlinear_wing_propeller/validation/runtests.jl
```

The tests cover reference mass/gyro blocks, analytical dry whirl frequencies,
spin reversal, finite-rotation covariance, Galilean invariance, kinetic power,
physical tip inertia, frozen-force virtual work, force/moment balance, separate
span meshes, UVLM rollback, augmented Jacobian derivatives, converged dynamic
steps in both support formulations, and mean-loaded initialization.
`validation/test_pazy_propeller.jl` checks the scaling and its invariant groups, the
windmilling blades of both rotor designs, the constant-rpm and constant-pitch operations, the rebuilt Pazy beam against the native one, the nacelle
totals of both supports and short responses. `validation/test_linear_cases.jl` checks the
Xu and Bohnisch references against their linear case files, the dry wing
frequencies against the linear beam and short responses.

`dev/chang_nonlinear/run_speed_sweep.jl` provides a separate longer study. It runs independently
trimmed baseline/perturbed pairs at each airspeed and fits RMS perturbation
growth. Initial phases must match. Fit quality is saved alongside the exponent;
a rotor's forced blade-passage response is not itself evidence of flutter.
Repeat with mesh, timestep, wake length, core and perturbation refinement before
interpreting a sign change as a flutter boundary. Floquet linearization and
nonlinear branch continuation are not implemented by this study helper.

`dev/chang_nonlinear/validation/run_verification_responses.jl` runs longer unloaded-start transients
in both structural formulations, retaining a complete revolution of propeller
wake and applying a smooth support-moment pulse. Those are numerical response
checks, not trim, damping or flutter-boundary measurements.

Generated CSV histories, settings and PNG responses of a case run go to this example's
`output/`. The settings record the physical and numerical assumptions. CSV
pitch/yaw denote relative support coordinates for the reduced case and shaft
orientation in the fixed U frame for the beam-pylon case. `rotorN_shaft_torque_Nm` is the
moment of the UVLM rotor loads about the shaft axis (the deformed shaft for both
supports), with the sign of the windmilling trim; `run_speed_sweep` reports its mean (`mean_torque_nm`, and `mean_CQ` = Q/(ρn²D⁵)) and the tip heave and
twist growth beside the mount angles.

Studies, the longer verification scripts and the verification record with its
logs are in [`dev/chang_nonlinear`](../../dev/chang_nonlinear/README.md); they
write under `dev/chang_nonlinear/output/`.

## Pazy wing with a windmilling propeller

`cases/pazy_case.jl` puts one propeller on the Pazy wing (FORMULATION.md
§13). The wing is the native AeroBeams Pazy beam (`create_Pazy`, nominal mesh,
tip rod lumped at the tip), rebuilt in the coupling frame with the same natural
frequencies. The rig turns about its vertical axis, so the angle of attack is
set through the freestream. The wing has a wall image at the root; the rotor is
not mirrored, and its disk must stay clear of the root.

**Rotor.** `propeller.design` selects the blade (`src/PazyRotor.jl`):

- `:bohnisch_blade` (default; research benchmark, configuration A): a 6 in rotor (R = 76.2 mm) with Bohnisch's blade
  (`wing_propeller_aeroelastic/cases/bohnisch_case.jl`): constant chord
  c/R = 0.3 (22.9 mm) and the linear twist of `get_twist_deg`, zero at 0.75R
  and −30° per unit r/R outboard of 0.2R. The blades start at 0.2R, a 30 mm
  spinner. Four blades by default; `blades` takes any number.
- `:practical_blade` (configuration B): a 6 in fixed-pitch rotor in the range of
  small commercial propellers: 3 blades, constant chord c/R = 0.17 (13.0 mm; measured
  small propellers have c/R = 0.14–0.23 at 0.75R), root 0.15R, and a helical blade of
  geometric pitch P/D = 2.0 (6 × 12 in; APC 5×11E and 7×15E have P/D 2.2 and 2.1),
  which windmills near 8,000 rpm at 40 m/s. The constant-rpm operation turns the whole
  blade by a collective pitch. Solidity 0.138 against 0.306 for the benchmark.
- `:xu_scaled`: Xu's rotor scaled to the Pazy (see *Xu scaling* below): 3 blades,
  constant geometric pitch, 9.07 mm chord.

**Operation.** `propeller.operation` selects how the rotor windmills, that is,
turns with zero mean shaft torque. Left as `nothing`, it follows the design:
`:constant_rpm` for `:bohnisch_blade` and `:xu_scaled`, `:constant_pitch` for
`:practical_blade`.

- `:constant_rpm`, a constant-speed propeller as Bohnisch's (2,500 rpm):
  `rpm` is held (8,000 rpm by default) for every airspeed, so J = V/(nD) grows with the
  airspeed, and the blade angle at 0.75R, β75 (a collective pitch on the fixed blade
  twist), is trimmed to zero torque at each airspeed. A number in `beta75_deg` holds that
  angle instead (the rotor then no longer windmills).
- `:constant_pitch`, a fixed-pitch propeller as Xu's and Chang's: β75 is held; the rpm
  of zero torque at the airspeed gives the advance ratio J0, and the rotor keeps J0 and
  β75 at every airspeed, so the rpm is proportional to the airspeed. By default β75 is,
  for `:practical_blade`, the blade as built (no collective), and for `:bohnisch_blade`
  the zero-torque angle at `rpm` and `reference_speed_mps` (40 m/s), so both
  operations share that point.
  `advance_ratio` holds a given J instead.

The zero-torque angle of `:bohnisch_blade` and `:practical_blade` comes from
`cases/data/pazy_windmilling_trim.csv`: the isolated rotor in the free-wake UVLM,
with the case blade panels, core, 5° azimuth step and one revolution of retained wake,
trimmed at each J by `run_windmilling_trim.jl` (`src/windmilling_trim.jl`; set
`propellerDesign` there). In the inviscid, incompressible UVLM the trim depends on J and
the blade shape only, so one table serves every rpm and airspeed. The table is keyed by
the blade (design, blades, c/R, root, P/D), the blade panels, the core, the azimuth step
and the retained wake; a rotor or discretization that the table does not hold stops with
an error: run `run_windmilling_trim.jl` for it, or give `beta75_deg`. Between rows the
offset of β75 from the helix angle atan(J/(0.75π)) is interpolated (FORMULATION.md
(13.9a)): at the default point it is 0.0035° from the trimmed angle, against 0.0245° for
the former linear interpolation of β75, the residual that gave the isolated rotor a
torque coefficient of −2.6e-4 there. The table holds two exact points as well: the
constant-rpm reference (J = 1.9685; β75 = 40.8497°, CQ = 1.2e-10) and, for
`:practical_blade`, the fixed-pitch point found by trimming the rpm at 40 m/s. For `:xu_scaled` the
zero-torque angle is the ideal helix, tan β75 = J/(0.75π).

Default operating points (`run_windmilling_trim.jl` table; `dev/pazy_propeller/run_operating_points.jl`):

| Airspeed (m/s) | 20 | 30 | 40 | 50 | 60 | 70 | 80 |
|---|---|---|---|---|---|---|---|
| `:constant_rpm`, 8,000 rpm: J | 0.98 | 1.48 | 1.97 | 2.46 | 2.95 | 3.44 | 3.94 |
| `:constant_rpm`, 8,000 rpm: β75 (deg) | 22.80 | 32.80 | 40.85 | 47.21 | 52.26 | 56.30 | 59.58 |
| `:constant_pitch`, β75 = 40.85°: J = 1.97, rpm | 4,000 | 6,000 | 8,000 | 10,000 | 12,000 | 14,000 | 16,000 |

For the benchmark blade the zero-torque β75 lies 0.1–1° above the helix angle at 0.75R,
atan(J/(0.75π)), up to J = 4.5, and agrees with Bohnisch's own table at the same J
(37.50° against 37.57° at J = 1.75; 41.30° against 41.61° at J = 2.0); the offset
shrinks with J and turns negative past J = 5 (−0.1° at J = 5.5). The practical blade
trims about 2° below the helix above J = 4. The table spans J = 0.75–6 (up to 122 m/s
at 8,000 rpm).

**Nacelle.** `nacelle.model` left as `nothing` takes the nacelle of the rotor design.
`:bohnisch_masses` (benchmark) builds the nacelle as Bohnisch does: the rotor and the motor are point masses on the shaft, the rotor at
the hub; I_x = m_rotor R²/3 (blades as slender rods; Bohnisch 2.376 kg m², tabulated
2.38) and, about the pivot, I_P = I_x/2 + m_rotor x_rotor² + m_motor x_motor²
(Bohnisch 4.846 kg m², tabulated 4.85). By default the masses are Bohnisch's scaled
by (R/0.9 m)³: rotor 5.34 g and motor 15.17 g (20.51 g); the hub is 45 mm ahead of
the leading edge (−91.0 mm from the pivot on the elastic axis) and the motor at
Bohnisch's 0.3/0.4 of that distance (−68.2 mm). Then S = −1.522e-3 kg m,
I_P = 1.201e-4 kg m², I_x = 1.034e-5 kg m², and the default mount (whirl at 90 m/s)
takes K = 4.72 N m/rad, 31.5 Hz. `:components` (practical rotor) builds the nacelle from point
components with their own inertias, as `dev/pazy_propeller` (FORMULATION.md §13.9): the
rotor, 5.5 g with I_x = 0.21 m R² (tapered blades with a hub), a 2204-class motor (23 g)
whose bell spins with the rotor (1e-6 kg m², estimated), a motor mount, a fairing and the
moving part of the pivot flexure: 41.5 g, S = −2.87e-3 kg m, I_P = 2.20e-4 kg m²,
I_x = 7.71e-6 kg m². `drive = :unpowered` replaces the motor by a bearing hub (21.5 g).
`:xu_scaled` restores Xu's nacelle, scaled.


**Mount stiffness.** The nacelle sits on pitch and yaw springs K at the pivot, with
damping C = 2ζ√(K I_P). By default the case sets K so that the isolated whirl screening
(below) puts whirl flutter at `nacelle.whirl_speed_mps`, 90 m/s when left as `nothing`
(`PAZY_WHIRL_SPEED_MPS`). The nacelle keys, in order of precedence:

- `pitch_stiffness_nm_per_rad`, `yaw_stiffness_nm_per_rad`: given stiffnesses;
- `mounting_frequency_hz`: K = I_P (2π f_m)²;
- `whirl_speed_mps`: the f_m of neutral stability at that airspeed (default 90 m/s);
  for `:xu_scaled` with none of the three, Xu's 7 Hz scaled to 39.9 Hz;
- `stiffness_ratio` κ (default 1): multiplies the resulting K;
- `locked = true`: no mount freedom (rigid pylon only; see below).

The settings file lists the resolved K, f_m and C. The screening gives one stiffness for
each whirl speed; `run_mount_sweep.jl` (part 1, seconds) writes them to
`output/mount_stiffness_table.csv` for the four rotor and operation pairs (ζ = 0.005;
constant rpm at 8,000 rpm, constant pitch at the 40 m/s trim):

| Whirl speed (m/s) | A, `:constant_rpm` | A, `:constant_pitch` | B, `:constant_pitch` | B, `:constant_rpm` |
|---|---|---|---|---|
| 40 | 1.904 (20.0 Hz) | 1.904 (20.0 Hz) | 1.880 (14.7 Hz) | 1.959 (15.0 Hz) |
| 50 | 2.259 (21.8 Hz) | 2.988 (25.1 Hz) | 2.953 (18.4 Hz) | 2.293 (16.2 Hz) |
| 60 | 2.665 (23.7 Hz) | 4.325 (30.2 Hz) | 4.279 (22.2 Hz) | 2.580 (17.2 Hz) |
| 70 | 3.188 (25.9 Hz) | 5.924 (35.4 Hz) | 5.871 (26.0 Hz) | 2.875 (18.2 Hz) |
| 80 | 3.865 (28.6 Hz) | 7.797 (40.6 Hz) | 7.740 (29.8 Hz) | 3.218 (19.2 Hz) |
| 85 | 4.268 (30.0 Hz) | 8.841 (43.2 Hz) | 8.785 (31.8 Hz) | 3.415 (19.8 Hz) |
| **90** | **4.716 (31.5 Hz)** | 9.958 (45.8 Hz) | **9.907 (33.7 Hz)** | 3.632 (20.4 Hz) |
| 95 | 5.210 (33.2 Hz) | 11.152 (48.5 Hz) | 11.108 (35.7 Hz) | 3.871 (21.1 Hz) |
| 100 | 5.750 (34.8 Hz) | 12.426 (51.2 Hz) | 12.392 (37.7 Hz) | 4.132 (21.8 Hz) |
| 110 | 6.970 (38.4 Hz) | 15.224 (56.7 Hz) | 15.229 (41.8 Hz) | 4.727 (23.3 Hz) |

K in N m/rad (f_m); bold: the defaults. Every unstable mode is a backward whirl. The CSV also
gives C, the whirl frequency, the rpm and β75 at the whirl speed. At constant pitch the rpm
grows with the airspeed (B: 7,742 rpm at 40 m/s, 17,420 at 90, 21,291 at 110), and so do
the gyroscopic stiffening and the stiffness needed. At constant rpm the benchmark's whirl
slows with the airspeed (11.6 Hz at 40 m/s, 4.9 Hz at 90, 1.7 Hz at 110), toward a static
divergence of the nacelle; B at constant rpm stays near 10 Hz.

Pick a row with `whirlSpeed` (or `pitchStiffness` and `yawStiffness`) in `run_case.jl`.
The screening is a rigid-wing, quasi-steady estimate: the coupled model decides where the
system becomes unstable.

**Locked mount.** `locked = true` (`lockedMount` in `run_case.jl`) replaces the mount
equations by η = 0: the nacelle moves with the wing node, while the rotor inertia,
gyroscopic moments and aerodynamic loads still act on the wing. The pitch pulse then acts
on the wing node, about the same pitch axis. It gives the wing with the propeller and no
whirl mode, the baseline against which the effect of the mount is measured. It needs
`:rigid_pylon`.

**Isolated whirl screening** (`src/WhirlScreening.jl`): the rigid nacelle on its springs
on a rigid wing, with the quasi-steady Houbolt–Reed propeller derivatives
(FORMULATION.md §13.10). `isolated_whirl_speed` gives the whirl speed and direction for a
mount frequency, `mount_frequency_for_whirl_speed` the inverse (bisection in log f_m),
`isolated_whirl_mode` the unstable mode. Part 2 of `run_mount_sweep.jl`
(`coupledStudy = true`) runs the coupled nonlinear response (AeroBeams wing, UVLM and
rigid pylon) at chosen stiffness ratios and airspeeds, as `run_speed_sweep`: a pulse run
and a baseline from the same mean equilibrium, and the growth rate and frequency of their
difference. One coupled step takes about 2.6 s on a desktop, so one point (mean
equilibrium and 1.5 s of response, two runs) takes about a day of CPU: run it on a
cluster, one point per job.

**Gyroscopic sign (corrected 2026-12-18).** The screening uses the signed spin momentum
h = −I_x Ω of the Chang V-g-f model (`dev/chang_eigenvalue`, `Ix = -p.Ix_prop`). Then
the unstable mode is a backward whirl, against the spin, as in classical propeller whirl
flutter; `isolated_whirl_mode` and `isolated_whirl_speed` report the direction, and the
tests check it. The first version used +I_x Ω. Its unstable mode was a forward whirl and
its whirl speeds were wrong: 40.7 m/s at 12 Hz for the benchmark, against 16.0 m/s
corrected. The undamped whirl frequencies (FORMULATION.md eq. 13.14) do not depend on the
sign. The coupled model was not affected: its spin momentum comes from the same rotation
as the UVLM blades. Its yaw response to a pitch pulse matches the linear model of
`wing_propeller_aeroelastic` (correlation 1.00 for Xu, 0.98 for Bohnisch;
`validation/compare_linear_model.jl`).

At the former 12 Hz mount the corrected whirl speeds are 16.0 m/s (benchmark A, constant
rpm), 24.0 m/s (A, constant pitch), 32.7 m/s (practical B, constant pitch) and 25.4 m/s
(B, constant rpm): a soft mount. Every unstable mode is a backward whirl.

**Reference mount.** The study is about the effect of the propeller and of its mount on
the nonlinear aeroelastic behaviour of the wing, with whirl flutter as a further
instability. The reference mount therefore places isolated whirl at 90 m/s, 5–10 % above
the main flutter speed of the Pazy wing (about 85 m/s at a 1° root angle with the
nacelle, native AeroBeams with strip theory, `dev/pazy_propeller`). The reference
configurations are:

- benchmark A at constant rpm: K = 4.72 N m/rad (31.5 Hz);
- practical B at constant pitch: K = 9.91 N m/rad (33.7 Hz).

**Blade angle at constant rpm.** At constant rpm the collective β75 grows with J. The
benchmark blade has 24° of twist from root to tip, close to the helix at high J: at
100 m/s (J = 4.92) its root stands at 81° with about −2° of angle of attack. The
practical blade is a helix of P/D = 2 (44° of twist from 0.15R to the tip), built for
J ≈ 2. A uniform collective on it turns the root past 90° from about 70 m/s (95° at
85 m/s, 98° at 100 m/s) with about +14° of angle of attack there. Constant pitch, the
default for this blade, keeps the blade as built: the rpm grows with the airspeed
(17,420 rpm at 90 m/s). A higher rpm lowers J and the collective (about 13,000 rpm keeps
the root below 90° up to 100 m/s) but leaves the root loaded; only a blade of higher
pitch or less twist removes the mismatch.

**Pitch pulse.** The default pulse scales with the mount: a sin² pulse of a sixth of the
mount period with peak moment K × 0.6° (`impulse_static_rotation_deg`). A pulse that is
short against the mount period gives a peak rotation of about 0.3° at every f_m: 0.0072 N m
for 13.9 ms at 12 Hz, 0.049 N m for 5.3 ms at the 31.5 Hz default, 0.079 N m for 4.2 ms
at 39.9 Hz. The former fixed 0.25 N m gave 1.9° static at 39.9 Hz and would give 21° at
12 Hz. `impulse_magnitude_nm` and `impulse_duration_s` still take fixed values. With a
locked mount the same pulse (from K) acts on the wing node.

**Xu scaling.** The nacelle and mount, and the `:xu_scaled` rotor, are Xu's
(`wing_propeller_aeroelastic/cases/xu_case.jl`)
scaled by three ratios (`scaling` group): length λL = 0.55/5.7 (semispan;
also the mean chord), speed λV = 0.55 (77 → 42.35 m/s) and density
λρ = 1.225/0.96287. With the advance ratio held, lengths scale with λL,
frequencies and Ω with λV/λL, mass with λρλL³, first moment with λρλL⁴,
inertias with λρλL⁵ and stiffness with λρλV²λL³. Every whirl-flutter group
(J, ωm/Ω, V/(ωmR), IxΩ/(IPωm), IP/(ρπR⁵), m/(ρπR³), S/(mR), hub offset/R) is then
Xu's (`propeller_similarity_groups`). Xu's nacelle has a transverse inertia
about its centre of mass below Ix/2, which no rigid body containing the rotor
can have; `rigid_body_correction` raises IP by 0.52 % to that limit and keeps
the mount frequency.

| Quantity | Xu | Pazy |
|---|---|---|
| radius, root radius, blade chord | 0.762, 0.125, 0.094 m | 73.53, 12.06, 9.070 mm |
| blades, J, β75 | 3, 1.96, 35° | 3, 1.96, 39.76° (windmilling, `:constant_pitch`) |
| airspeed, density | 77 m/s, 0.96287 kg/m³ | 42.35 m/s, 1.225 kg/m³ |
| Ω | 162.0 rad/s | 923.2 rad/s (8816 rpm) |
| nacelle mass, first moment | 43 kg, −39.38 kg m | 49.15 g, −4.343e-3 kg m |
| IP (about the pivot), Ix | 36.65, 1.55 kg m² | 3.9203e-4, 1.6495e-5 kg m² |
| mount frequency, stiffness, damping ratio | 7 Hz, 7.09e4 N m/rad, 0.005 | 39.9 Hz, 24.64 N m/rad, 0.005 |
| hub from pivot (pivot on the elastic axis) | −1.16 m | −0.1119 m |
| station | y = 1.6 m | node 5, y = 0.153 m |

**Windmilling of the Xu-scaled rotor.** With `design = :xu_scaled`,
β75 = atan(J/(0.75π)) by default, so the constant-pitch blade lies along
the undisturbed inflow at every radius and carries no mean load (Xu tabulates
35°, a loaded rotor; set `beta75_deg` and `advance_ratio` for it). The lattice
gives the angles at the panel edges, so the isolated rotor keeps a small residual
load: 0.06 N of axial force against 0.93 N at β75 = 35°.

**Supports.** `:rigid_pylon` (default) is the rigid nacelle on pitch/yaw springs
at the pivot (FORMULATION.md §3.5, §13.4). `:beam_pylon` models the pylon as an
AeroBeams beam from the wing node to the hub; the nacelle body (mass, inertia,
spin) sits on the pylon node at its centre of mass, and the beam is stiffened
from there to the hub. Pylon and body carry the rigid nacelle's totals; the
pylon EI gives the nacelle its mount frequency on the rigid wing (EI ∝ K: 0.466 N m²
for the benchmark default at 31.5 Hz, 0.745 N m² for the Xu-scaled nacelle at 39.9 Hz), and the mount damping ratio becomes Kelvin–Voigt damping (§13.5).

**Changing the propeller.** Every value of the `propeller` and `nacelle` groups
can be set in `run_case.jl` (`caseName = :pazy`; the rotor with `pazyPropeller`, then
`propellerOperation`, `rpm`, `beta75`, `blades`, ...; the mount with `whirlSpeed`,
`mountFrequency`, `pitchStiffness`, `yawStiffness`, `stiffnessRatio`, `lockedMount`) or
the case file; `nothing` keeps the value of the rotor design. The nacelle follows `nacelle.model`: Bohnisch's
procedure from the rotor and motor masses (default; `rotor_mass_kg`, `motor_mass_kg`,
`motor_cg_from_pivot_m`, `hub_from_pivot_m`) or Xu's nacelle, scaled (`:xu_scaled`).
For `:xu_scaled`, a given nacelle mass also scales the first moment and inertias
left as `nothing` (same centre of mass and radii of gyration), and keeps the
mount frequency unless a stiffness is given. The settings file of each run
lists the resolved values and the similarity groups.

**Numerics.** UVLM 16 × 4 wing panels and 6 × 2 per blade; 5° azimuth step
(Δt = 1.04e-4 s at 8,000 rpm, UΔt/c = 0.042 at 40 m/s; 9.45e-5 s for the Xu-scaled
rotor at 42.35 m/s); 58 wing (61 Xu-scaled) and 72 rotor wake rows; one core
radius 0.014 × blade chord (0.32 mm; 0.18 mm practical rotor; 0.127 mm Xu-scaled). The
retained wing wake is cut 2.43 chords behind the wing with no semi-infinite trailing
vortices: `validation/check_wing_wake_length.jl` (rigid Pazy wing, 3°, wall image) gives a
steady lift 7.4 % below that of a 40-chord wake; 5, 10 and 20 chords give −2.8, −0.8 and
−0.2 %. The default keeps 2.43 chords because the free-wake cost grows with the square of
the wake size; confirm a flutter boundary with `wakeWingChords = 10`. The Xu-scaled mount
frequency (39.9 Hz) lies near the third Pazy mode (42.1 Hz): the wing is the Pazy, not
Xu's wing scaled, so Xu's wing-to-mount frequency ratios are not kept.

## Xu and Bohnisch cases: verification against the linear model

`cases/xu_case.jl` and `cases/bohnisch_case.jl` run the Xu and Bohnisch
cases of `wing_propeller_aeroelastic` on the nonlinear wing (FORMULATION.md §14).
Their groups `wing`, `propeller`, `structural`, `simulation`, `aerodynamic` and
`wake` use the keys of the linear case files; `nothing` keeps the linear value.
`build_linear_case_reference` builds the linear case with
`WingPropellerAeroelastic.create_case` and takes from it:

- the wing stations, chord and leading edge (Xu's tapered wing has a straight
  elastic axis at mid-chord);
- the beam sections: EA, GJ, EI out of and in plane (with the linear model's
  inactive-stiffness multiplier), a large shear stiffness, the mass with its
  centre-of-mass offset and the torsional inertia; the linear stiffness damping
  C = βK becomes Kelvin–Voigt damping μ = β (Bohnisch);
- the blades, Ω from the case's speed law (Xu: constant J; Bohnisch: 2500 rpm
  with the windmilling β75 of the trim table) and the time step;
- the rigid mount: mass, first moment and inertia about the pivot, springs,
  damping ratio, pivot and hub offsets. The linear propeller blocks are checked
  to be this rigid body. Bohnisch's yaw rows are zero in the linear model; here
  they equal the pitch rows (axisymmetric nacelle), because the AeroBeams wing
  bends in plane.

Both models use one fixed core radius, `chord_core_factor` × blade chord, which
is written into the linear settings as well. Only `:rigid_pylon` is offered:
Xu's nacelle is not a physical rigid body (its centre-of-mass inertia is below
Ix/2) and Bohnisch's pivot is off the elastic axis.

```powershell
julia +1.13 --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/nonlinear_wing_propeller/validation/compare_linear_model.jl
```

compares, for each case, the dry wing frequencies of the two beams and the
responses of the two coupled models to the same nacelle pitch-moment pulse
(unloaded start, same blades, time step, wake and core; trapezoidal rule and
strong coupling in both). It writes `output/compare_<case>_linear_model.csv`
and `.png`.

`validation/compare_linear_model.jl` (2026-12-17) gives the following.

Dry wing frequencies (Hz), linear Hermite beam / AeroBeams beam:

| Case | Mode 1 | Mode 2 | Mode 3 | Mode 4 |
|---|---|---|---|---|
| Xu | 2.882 / 2.884 | 16.68 / 16.69 | 18.06 / 18.24 | 46.58 / 46.70 |
| Bohnisch | 5.787 / 5.790 | 11.29 / 11.29 | 30.55 / 30.53 | 39.98 / 39.97 |

The largest difference among the first four modes is 0.97 % (Xu, mode 3); Bohnisch's
modes 5 and 6 differ by 0.8 % and 1.6 %.

Response to the nacelle pitch pulse (500 N m, unloaded start); peak linear / nonlinear,
and the RMS of the difference relative to the linear peak:

| Case, duration | Mount pitch (deg) | Mount yaw (deg) | Tip deflection, down (mm) | Tip twist, nose up (deg) |
|---|---|---|---|---|
| Xu, 0.3 s | 0.2086 / 0.2068, 3.7 % | 0.0742 / 0.0741, 0.3 % | 3.276 / 3.193, 3.3 % | 0.373 / 0.372, 2.5 % |
| Bohnisch, 0.15 s | 0.2029 / 0.2003, 9.2 % | 0.1068 / 0.0985, 9.3 % | 9.727 / 9.423, 8.8 % | 0.178 / 0.223, 13 % |

For Xu the two models overlap over the whole record; the mount pitch period is
0.0733 s (linear) and 0.0736 s (nonlinear). For Bohnisch the pulse response (the
first 0.05 s) overlaps as well. Afterwards the slow wing response to the mean load
separates: at 0.15 s the nonlinear tip deflection is 1.2 mm smaller and the twist
0.07° larger. The nacelle yaw rows, which differ between the two models (FORMULATION.md
§14.3), are one candidate cause; the separation has not yet been traced.

## Source map

| File | Responsibility |
|---|---|
| `cases/*_case.jl` | Editable settings of the four cases; `reference_parameters(name)` reads them |
| `run_case.jl`, `plot_case.jl` | Run the selected case; plot a saved history |
| `src/ChangReference.jl` | Chang case resolution and reduced-support blocks (`ChangReference`), using the shared Chang data of `chang_linear_aeroelastic/src` |
| `src/PropellerScaling.jl` | Xu's propeller and nacelle, similarity scaling and whirl-flutter groups |
| `src/PazyRotor.jl` | Pazy rotor designs, windmilling trim table and operating point (constant rpm or constant pitch) |
| `src/PazyReference.jl` | Pazy case resolution: rotor, scaled nacelle, flow, wake and core |
| `src/windmilling_trim.jl`, `run_windmilling_trim.jl` | Isolated-rotor zero-torque trim of the Pazy rotor (not in the module) |
| `src/AeroBeamsWing.jl` | Chang beam properties, explicit nodal maps, finite rotations and attachment kinematics |
| `src/PazyWing.jl` | Pazy beam in the coupling frame and the beam-pylon nacelle body |
| `src/LinearCaseWing.jl` | Xu and Bohnisch reference and beam from the `wing_propeller_aeroelastic` case files |
| `src/ReducedRotor.jl` | Two-DOF objective moving-base support and all gyroscopic blocks |
| `src/RigidPylon.jl` | Rigid nacelle on pitch/yaw springs for every case |
| `src/BeamPylon.jl` | Connected nonlinear pylon assembly |
| `src/TipRotor.jl` | Physical tip inertia and independent spin momentum |
| `src/AerodynamicInterface.jl` | Multi-surface grids, conservative load transfer and UVLM construction |
| `src/CoupledSolver.jl` | Augmented Newton, strong FSI, initialization, histories and output |
| `src/Studies.jl` | Phase-matched perturbation growth study |
