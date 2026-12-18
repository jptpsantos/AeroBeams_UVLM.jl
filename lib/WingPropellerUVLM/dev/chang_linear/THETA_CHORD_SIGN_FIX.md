# Sign of the chord-axis rotation in the wing beam element (fixed 2026-12-09)

## Summary

The out-of-plane row of the wing beam element treated the chord-axis rotation
`theta_chord` as the slope `dw/dy`, where `w` points down. Everything else in the model
treats `theta_chord` as the physical right-hand rotation about the chord axis:
- the nodal mass blocks;
- the aerodynamic and propeller load projection;
- the deformed aerodynamic geometry.

For a downward `w`, that physical rotation equals `-dw/dy`. Because the stiffness disagreed
in sign with the rest of the model:

1. A moment about the chord axis bent the wing the **wrong way**. In practice this is the
   propeller shaft torque (`M_x`). In a static test the linear tip bending differed by
   14.5% from the geometrically exact AeroBeams model, and all of that difference came
   from the `M_x` term.
2. The inertial couplings between `theta_chord` and the translations, which come from the
   sectional centre-of-gravity offsets and products of inertia, had the wrong sign
   relative to the bending stiffness. This changes the out-of-plane and torsion wing modes
   slightly (table below).

The fix negates two entries of the element strain-displacement matrix. Torsion, in-plane
bending, the propeller/pylon gyroscopic blocks and the in-plane rotation `theta_down`
were never affected.

## Coordinate systems (checked)

| Frame | Axis 1 | Axis 2 | Axis 3 | Right-handed |
|---|---|---|---|---|
| Structural S (wing DOFs) | `e1` = span, outboard | `e2` = chord, downstream | `e3` = down | `e1 x e2 = y_A x x_A = -z_A = e3` ✓ |
| Aerodynamic A / U | `x` = downstream | `y` = span | `z` = up | ✓ |

`R_U_S = [0 1 0; 1 0 0; 0 0 -1]`, so `e1 = +y_A`, `e2 = +x_A` and `e3 = -z_A`.

Wing DOFs per node: `[u_span, v_chord, w_down, theta_span, theta_chord, theta_down]`.

**Physical meaning of a positive `theta_chord`.** Rotate the wing by a small angle `phi`
about `e2`. A point on the span axis, `r = s e1`, moves by

```
delta r = phi e2 x (s e1) = phi s (e2 x e1) = -phi s e3
```

so it moves **up**, and `w_down(s) = -phi s`, i.e. `dw/dy = -theta_chord`.

The in-plane rotation is different: `e3 x e1 = +e2`, so a rotation about `e3` moves the span
axis downstream and `dv/dy = +theta_down`. Row 2 of the element was therefore already
correct.

**What each part of the model assumed before the fix**

| Part | File | Assumed meaning of DOF 5 | Consistent? |
|---|---|---|---|
| Stiffness, Hermite row 3 | `src/chang_structural_matrices.jl`, `chang_beam_strain_displacement_matrix` | slope `+dw/dy` | **no** |
| Nodal mass | `chang_point_mass_matrix` (`[m I, -m r~; m r~, J]` with physical rotation vector) | physical `+phi_e2` | yes |
| Load projection | `chang_uvlm_coupling.jl`, `chang_wing_generalized_moment` (second component `cz*M_x + sz*M_y`) | physical `+phi_e2` (work conjugate of `+M_x`) | yes |
| Geometry | `chang_uvlm_coupling.jl`: `thetaXAero = rotationChordStructural` | physical `+phi_e2 = +phi_x_A` | yes |
| Gyroscopic / pylon blocks | `chang_structural_model.jl` | do not use DOF 5 | n/a |

The Hermite shape functions confirm the old element convention. The curvature row
`w'' = N1'' w1 + N2'' theta1 + ...` with `N2'' = (3xi - 1)/L` interpolates
`theta = +dw/dy`.

**Why the earlier review missed it.**
[validation/WING_MOMENT_TRANSFER_REVIEW.md](validation/WING_MOMENT_TRANSFER_REVIEW.md)
checked that the load projection and the geometry are work-conjugate. They are, because
both use the physical rotation. That review never compared the stiffness with the
geometry. The inconsistency was found by
`nonlinear_wing_propeller/validation/check_propeller_wing_loads.jl`, which compares the static
response of this linear model with AeroBeams (geometrically exact, spatial moments) for
each component of a hub wrench.

## Why this must be fixed

- The **propeller shaft torque** (`M_x`, and in the twin-propeller cases also the moment
  of the hub forces about the chord axis) goes into DOF 5. With the old element, a positive
  physical moment about `+x_A` pushed the tip **down** instead of up. Windmilling and
  thrusting propellers exchange torque with the wing on every revolution. Out-of-plane
  bending was therefore wrong in sign for this load path, and the forced response was
  wrong too.
- The **mass** was built for physical rotations (centre-of-gravity offsets `cg_z` up to
  about 6 cm, product of inertia `Iyz`). Pairing it with a stiffness written in slopes
  flips the sign of the inertial bending-rotation coupling. The wing modes and modal
  coupling were therefore not those of the structure described by the data.
- The **geometry** rotated the aerodynamic lattice and the hub about `x_A` by the opposite
  of the actual bending slope.
- The **library** general driver
  (`src/aeroelastic/WingPropellerStructure.jl`) used the same element. Its Chang
  regression through the general interface reproduced the same error.

There was no compensating sign elsewhere. All other components agree with each other and
with AeroBeams. Only the stiffness row differed.

## What changed

| File | Change |
|---|---|
| `examples/chang_linear_aeroelastic/src/chang_structural_matrices.jl` | `B[3,5] = -(3xi-1)/L`, `B[3,11] = -(3xi+1)/L` (and comment) |
| `src/aeroelastic/WingPropellerStructure.jl` (library) | Same two entries in `beam_strain_displacement_matrix`. `consistent_distributed_element_mass` was also written in the slope coordinate (Bohnisch/Xu reduced blocks), so it gets the congruence `T M T`, `T = diag(1,...,-1 at DOFs 5 and 11,...)`. |
| `test/general_structural_assembly.jl` (library) | The reference Bohnisch blocks are in slopes. The test now compares with `T*reference*T`. |
| `examples/chang_aerobeams_coupled/src/reference/chang_structural_matrices.jl` | The frozen copy used by the nonlinear project's linear reference: same fix. |

No change was needed in the mass, the load projection, the geometry or any expected value
of the regression tests.

**Effect on the library cases.** For wings with consistent mass (Bohnisch, Xu), the
mass and stiffness change by the same congruence. Their eigenvalues and the projected
mode shapes are unchanged, and the Xu frequency regression passes unchanged. Only the
sign of DOF 5 now agrees with the physical loads and geometry.

## Legacy copies (to restore the old behaviour)

| Legacy copy | Restores |
|---|---|
| `legacy/2026-12-09_theta_chord_slope_convention/src/chang_structural_matrices.jl` | `src/chang_structural_matrices.jl` |
| `lib/WingPropellerUVLM/legacy/2026-12-09_theta_chord_slope_convention/src/aeroelastic/WingPropellerStructure.jl` | `lib/WingPropellerUVLM/src/aeroelastic/WingPropellerStructure.jl` |
| `chang_aerobeams_coupled/src/reference/legacy/chang_structural_matrices_2026-12-09_slope_convention.jl` | `chang_aerobeams_coupled/src/reference/chang_structural_matrices.jl` |

To return to the old model, copy a legacy file over its active counterpart. Also revert
the two lines in `test/general_structural_assembly.jl` (`git diff` shows them). The legacy
files are not included by any module.

## Verification

**Regression tests (all pass after the fix).**
- `validation/verify_chang_runner.jl`
- `validation/audit_chang_virtual_work.jl`, with maximum scaled virtual-work error 1.3e-7
- `validation/verify_chang_structural_model.jl`
- library `test/general_structural_assembly.jl`: Chang regression through the general
  interface 10/10, Xu reference frequencies 17/17, integrators 15/15, UVLM path 5/5

**Static hub wrench against AeroBeams.** The wrench is `F = [-300, 40, 150] N` and
`M = [25, -120, 80] N m` in U. Results are from
`nonlinear_wing_propeller/validation/check_propeller_wing_loads.jl` and its log.

| Quantity (reduced support) | Linear, old element | Linear, fixed | AeroBeams | Fixed vs AeroBeams |
|---|---|---|---|---|
| Tip down [m] | -0.00099984 | -0.0011416 | -0.0011452 | 0.3% |
| Tip twist [rad] | 9.1175e-5 | 9.1175e-5 | 9.1607e-5 | 0.5% |
| Tip in-plane [m] | -0.00020418 | -0.00020418 | -0.00020477 | 0.3% |

Loading one component at a time showed that every component of the fixed model has the
same sign as AeroBeams, within 0.5%. With the old element, only the `M_x` case had the
opposite sign. Example from the `M_x`-only case: tip down `-2.834e-4` (fixed linear)
vs `-2.841e-4` (AeroBeams).

**Wing-only modal frequencies (Hz), same discretisation (30 elements, control-volume
spatial mass)**

| Mode | Chang reference | Old element | Fixed element | Change |
|---|---|---|---|---|
| OOP1 | 6.63 | 6.6305 | 6.5922 | -0.58% |
| IP1 | 20.93 | 20.7961 | 20.7960 | 0.00% |
| OOP2 | 36.66 | 36.4701 | 36.3159 | -0.42% |
| T1 | 43.5 | 42.8477 | 42.7633 | -0.20% |
| OOP3 | 93.31 | 93.5221 | 93.0464 | -0.51% |

In-plane bending is unchanged, as expected. The out-of-plane and torsion modes move by
less than 0.6%, because the inertial bending/torsion coupling now has the physical sign.
The old element matched the Chang OOP1 value more closely, but that agreement depended on
the inconsistent sign. Chang's frequencies are not an independent check of the sign of a
small coupling term.

**Comparison with Chang et al.** The reference values are those of Chang et al. as
reproduced in Santos, Marques and Riso (VFS Forum 82, 2026), Tables 2 and 3. The case is a
single propeller at 83% semispan, 30 elements, with a non-rotating propeller. Script:
`validation/compare_theta_chord_fix_frequencies.jl` (removed with the pre-fix element;
available in git at tag `pre-cleanup-2026-12-10`). Output:
`output/twin_propeller/theta_chord_fix_comparison/frequencies_vs_chang.md`.

| Mode | Chang | Paper (present) | Old element | err % | Corrected | err % |
|---|---|---|---|---|---|---|
| Wing OOP1 | 6.63 | 6.65 | 6.630 | +0.01 | 6.592 | -0.57 |
| Wing IP1 | 20.93 | 20.82 | 20.796 | -0.64 | 20.796 | -0.64 |
| Wing OOP2 | 36.66 | 36.50 | 36.470 | -0.52 | 36.316 | -0.94 |
| Wing T1 | 43.50 | 42.93 | 42.848 | -1.50 | 42.763 | -1.69 |
| Wing OOP3 | 93.31 | 93.65 | 93.522 | +0.23 | 93.046 | -0.28 |
| Coupled OOP1 | 5.89 | 5.91 | 5.896 | +0.11 | 5.874 | -0.28 |
| Pylon yaw | 7.95 | 7.96 | 7.958 | +0.10 | 7.958 | +0.10 |
| Pylon pitch | 8.55 | 8.46 | 8.533 | -0.19 | 8.520 | -0.35 |
| Coupled IP1 | 19.51 | 18.95 | 19.384 | -0.65 | 19.384 | -0.65 |

Both elements agree with Chang to within 1.7%, which is within the tolerance the paper
attributes to the different beam formulations. The wind-off frequencies therefore cannot
tell the two sign conventions apart. The fix is justified by the kinematics and by the
static load test against AeroBeams, not by these frequencies.

## Other sign conventions reviewed (no further errors found)

| Item | Check | Result |
|---|---|---|
| `RotationMatrix` (library `src/backend/rotors.jl`) | active rotation, right-handed | ✓ |
| Torsion `theta_y_A = +theta_span` | rotation about `+y`, with `x` downstream, raises the leading edge (nose up) | ✓ |
| In-plane `theta_z_A = -theta_down` | rotation about `e3 = -z` moves the span axis downstream, `dv/dy = +theta_down` | ✓ |
| Pylon pitch (`R_y(+pitch)`) | hub at `-L x` moves up, consistent with `w_down_rel = -theta*phi` | ✓ |
| Pylon yaw (`R_z(-yaw)`) | hub moves outboard (`+y = e1`), matching the `u_span` coupling `-S_psi` | ✓ |
| Spin `R_x(-Omega t)` | `H = -I_x Omega e_x`. `omega_whirl x H` projected on the pitch/yaw axes gives `C_gyro = [0 I_x Omega; -I_x Omega 0]`, as coded. The same holds for the wing `theta_span`/`theta_down` blocks and their pylon cross terms. | ✓ |
| Pylon inertia couplings `S_theta, I_theta_alpha, S_alpha, S_psi, I_psi_gamma, S_gamma` | signs follow from the kinetic energy of pylon points at `x = -s` | ✓ |
| Hub wrench to wing | `M_wing = M_hub + (r_hub - r_pivot) x F`, projected with the same Euler axes as the geometry | ✓ (virtual-work audit) |
| Blade/wing motion velocities | from finite differences of the surfaces (spin, whirl and wing motion included) | ✓ |

The following are modelling assumptions, not errors:
- The rotor-disk translation uses Chang's assumed pylon mode (load arm `L/2`), while the wing receives the wrench at the full arm `L`.
- The hub lies on the elastic-axis line (`z = 0`).
- `I_x` comes from the twist data.

## Effect on the twin-propeller BD case (`chang_case.jl` as set up)

Case settings:
- Propellers at η = 0.42 (P1) and 0.83 (P2), 4 blades each.
- V = 82 m/s, 1232.63 rpm, interaction off, imperial near-field forces.
- 5 s, 9330 steps.
- Both runs completed all steps with converged coupling: state residual ≤ 6.1e-8, load residual ≤ 5.2e-5.

Histories compared:
- Legacy (old element): `output/twin_propeller/chang_linear_imperial_uvlm_BD_82.0mps_1232.63301527rpm_interaction_off_history.csv`, run on 2026-12-08 with `run_chang_linear_aeroelastic.jl`.
- Corrected: `<repo>/output/tcf/corrected/fast_runs/20261210_091233_sWql6M/`, run on 2026-12-10 with `run_chang_linear_aeroelastic_fast.jl` and 10 threads.

The comparison script is `validation/compare_theta_chord_fix.jl`. Its output is in `output/tcf/comparison/`: `theta_chord_fix_comparison.md` and `.png`.

Column definitions:
- Growth rate is the slope of log(window RMS), with a 0.25 s window and t ≥ 1 s.
- f is the dominant frequency of the DFT.

| Signal | max abs, legacy | max abs, corrected | change | max abs diff / max legacy | growth legacy [1/s] | growth corrected [1/s] | f legacy [Hz] | f corrected [Hz] |
|---|---|---|---|---|---|---|---|---|
| tip displacement [m] | 0.011973 | 0.012216 | +2.03% | 5.55% | -0.639 | -0.700 | 3.90 | 3.89 |
| tip twist [deg] | 0.096362 | 0.096704 | +0.35% | 5.90% | -0.584 | -0.649 | 3.90 | 3.89 |
| P1 pitch [deg] | 0.88847 | 0.82826 | -6.78% | 19.15% | -0.107 | -0.163 | 3.96 | 3.95 |
| P1 yaw [deg] | 0.88692 | 0.82596 | -6.87% | 19.33% | -0.089 | -0.145 | 3.96 | 3.95 |
| P1 attachment twist [deg] | 0.044333 | 0.04449 | +0.36% | 6.95% | -0.417 | -0.472 | 3.90 | 3.89 |
| P2 pitch [deg] | 5.1069 | 5.1046 | -0.05% | 4.39% | -0.869 | -0.979 | 3.92 | 3.91 |
| P2 yaw [deg] | 4.4775 | 4.454 | -0.52% | 5.05% | -0.863 | -0.959 | 3.91 | 3.90 |
| P2 attachment twist [deg] | 0.096064 | 0.09639 | +0.34% | 5.87% | -0.584 | -0.649 | 3.90 | 3.89 |

Interpretation:
- The response is the same whirl-flutter-type mode (≈ 3.9 Hz) in both runs.
- The fix lowers the frequency by about 0.01 Hz, consistent with the slightly softer out-of-plane modes (OOP1 6.630 → 6.592 Hz).
- Every signal decays faster with the corrected element: growth rates are about 0.06–0.11 1/s more negative. The 82 m/s case is therefore somewhat more stable than the legacy model predicted.
- The largest effect is on the inboard propeller P1. Its slowly decaying pitch/yaw response (growth ≈ −0.1 1/s) peaks about 7% lower and damps about 50% faster.
- The peak amplitudes of the outboard propeller and the wing change by at most 2%.
- The differences come from the accumulated damping difference. They are visible after t ≈ 1.5 s; the first cycles overlay almost exactly.
