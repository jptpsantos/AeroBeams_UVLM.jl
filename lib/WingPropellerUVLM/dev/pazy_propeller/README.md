# A realistic propeller and nacelle for the Pazy wing

The Pazy propeller case in `examples/nonlinear_wing_propeller` (model `:pazy`) scales
Xu's rotor and nacelle to the Pazy wing by keeping Xu's nondimensional groups. That
gives a 9 mm blade chord, a pitch-to-diameter ratio of 1.96 and a 49 g nacelle whose
pitch inertia is larger than a real small motor nacelle would have. This study drops
the similarity with Xu. It picks the rotor, motor and nacelle from real small-UAV
parts, checks that they fit the Pazy wing and its tunnel, and tunes only the mount
stiffness so that whirl flutter falls inside the tunnel speed range.

The example case now carries this study's rotor and nacelle as
`propeller.design = :practical_blade` (3 blades, c/R 0.17, P/D 2.0) with
`nacelle.model = :components`, and the isolated whirl screening as
`src/WhirlScreening.jl` and `run_mount_sweep.jl`. See the "Mount frequency" section
of the example README.

Run it from the repository root (about 30 minutes, most of it the flutter sweep;
set `flutterSweep = false` at the top for the first four parts only):

```
julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy_propeller/run_propeller_design.jl
```

Files:

- `PazyPropellerDesign.jl`: rotor and operating point, nacelle build-up from point
  components, Pazy with the nacelle as a point inertia (`create_Pazy` tip-mass
  input), in-vacuo modes, strip-theory flutter onset, and the isolated whirl model
  (Houbolt–Reed derivatives, same formulas as `dev/chang_eigenvalue`);
- `run_flutter_vg.jl`: V-g sweeps of the Pazy wing with and without the nacelle
  (part 5), with every flutter onset and offset;
- `run_propeller_design.jl`: the candidates and parts 1 to 4 below (its part 5
  gives only the first unstable speed; use `run_flutter_vg.jl`), with
  parameters at the top;
- `plot_windmilling_trim.jl`: part 6 figure, β75 against J (`output/windmilling_trim.png`);
- `run_operating_points.jl`: part 6, the reference rotors and the operating points of
  the Bohnisch-type Pazy rotor (needs the trim table of the example);
- `output/`: one CSV per part.

## The Pazy wing and its tunnel

| Quantity | Value |
|---|---|
| semispan, chord | 0.550 m, 0.0989 m |
| elastic axis | 46.0 mm aft of the leading edge |
| distributed beam mass (tip rod excluded) | 356.6 g |
| in-vacuo modes, tip rod on | 4.20, 28.61, 42.13, 83.61, 105.25, 164.70 Hz |
| strip-theory flutter (part 5) | hump mode 50–57 m/s at 3° (tests: 49–58 m/s); main flutter 81 m/s at 3°, 85 m/s at 1° |
| tunnel speeds of the Pazy tests | up to 58 m/s; this study checks 20, 42.35 and 60 m/s |

## Design rules

1. **Diameter.** The rotor must clear the root wall and the tip, and keep
   proportions seen on wing-mounted propellers: a diameter of 1.2–2 chords and
   a quarter of the semispan or so. A 6 in (0.152 m) rotor is 1.54 chords and
   0.28 semispans; at node 5 its disk is 77 mm (one radius) from the wall.
2. **Blades.** Three. A two-blade rotor has a periodic whirl problem; three or
   more give constant coefficients, as the isolated-whirl model and the UVLM
   cases assume.
3. **Chord.** Measured small propellers have c/R = 0.165–0.23 at 0.75R (UIUC
   propeller database geometry files). c/R = 0.17 gives a 13 mm chord at 6 in,
   against 9.1 mm for Xu scaled (c/R = 0.123), and a solidity of 0.162.
4. **Pitch.** A windmilling rotor turns at J ≈ P/D (the inviscid model
   puts zero load at J = P/D exactly; a real rotor reaches zero thrust a little
   below). The rpm is then V/(J D). APC's limit for thin electric propellers is
   150000/D(in) rpm, so the margin is independent of D and requires
   P/D ≥ V/63.5 m/s: 0.94 at 60 m/s. Xu's P/D = 1.96 is a turboprop value that
   no small fixed-pitch propeller has.
5. **Nacelle.** Real parts, as point components about a pivot on the elastic
   axis: the rotor (5.5 g at 6 in), a 2204-class motor (23 g) 14 mm behind the
   hub, a 3 g mount, a 6 g fairing and the moving half of the pivot flexure
   (4 g). The hub is 45 mm ahead of the leading edge (motor, mount, spinner).
   An unpowered variant replaces the motor by an 8 g bearing hub.
6. **Mount.** The only tuned value. Its stiffness places whirl flutter inside
   the tunnel range, below the wing flutter speed.

## Results

**1. Windmilling rotors** (`rotor_operating_points.csv`)

| Rotor | β75 | rpm at 42.35 m/s | rpm margin at 60 m/s | tip Mach at 60 m/s | Re75 at 42.35 m/s |
|---|---|---|---|---|---|
| Xu scaled, D = 147 mm, P/D 1.96 | 39.8° | 8,816 | 2.07 | 0.33 | 4.1e4 |
| 5 in, P/D 1.0 | 23.0° | 20,008 | 1.06 | 0.58 | 8.0e4 |
| 6 in, P/D 1.0 | 23.0° | 16,673 | 1.06 | 0.58 | 9.6e4 |
| 6 in, P/D 1.3 | 28.9° | 12,826 | 1.38 | 0.46 | 7.8e4 |
| 7 in, P/D 1.0 | 23.0° | 14,291 | 1.06 | 0.58 | 1.1e5 |

P/D = 1.0 reaches the rpm limit at 60 m/s (margin 1.06); P/D = 1.3 keeps a
margin of 1.38 over the whole tunnel range with a tip Mach number below 0.5.

**2. Nacelles** (pivot on the elastic axis)

| Nacelle | Mass | First moment S | x_cg | I_P (pivot) | I_cm | Ix |
|---|---|---|---|---|---|---|
| Xu scaled (current case) | 49.1 g | −4.34e-3 kg m | −88.4 mm | 3.92e-4 | 8.25e-6 | 1.65e-5 |
| 5 in, powered | 39.5 g | −2.69e-3 | −68.1 mm | 2.02e-4 | 1.90e-5 | 3.96e-6 |
| 6 in, powered | 41.5 g | −2.87e-3 | −69.2 mm | 2.20e-4 | 2.19e-5 | 7.71e-6 |
| 6 in, unpowered | 21.5 g | −1.49e-3 | −69.2 mm | 1.22e-4 | 1.88e-5 | 6.81e-6 |
| 7 in, powered | 44.5 g | −3.14e-3 | −70.6 mm | 2.49e-4 | 2.69e-5 | 1.51e-5 |

Inertias in kg m². The 6 in nacelle is 11.6 % of the wing beam mass. Its
transverse inertia about the centre of mass is well above Ix/2, so it is a
physical rigid body without the correction that Xu's scaled nacelle needs.

**3. Isolated whirl flutter** (`isolated_whirl.csv`; rigid wing, nacelle on
pitch/yaw springs, Houbolt–Reed quasi-steady derivatives, ζ = 0.01)

> **Superseded (2026-12-18).** This table and `isolated_whirl.csv` were computed with the
> gyroscopic term of the wrong sign (+I_x Ω; the Chang model uses −I_x Ω), which made the
> unstable mode a forward whirl. `PazyPropellerDesign.jl` is corrected, but part 3 has not
> been rerun. The corrected values are in `examples/nonlinear_wing_propeller/README.md`,
> "Mount frequency": for example, the 6 in practical rotor at constant pitch whirls at
> 32.7 m/s on a 12 Hz mount and needs 33.7 Hz (K = 9.91 N m/rad) for whirl at 90 m/s.

| Configuration | Whirl speed, 39.9 Hz mount | Mount for whirl at 30 / 40 / 50 m/s |
|---|---|---|
| Xu scaled (current case) | none below 150 m/s | 4.3 / 5.8 / 7.2 Hz |
| 5 in, P/D 1.0 | 128 m/s | 7.8 / 10.5 / 13.3 Hz |
| 6 in, P/D 1.0 | 122 m/s | 8.3 / 11.2 / 14.2 Hz |
| 6 in, P/D 1.3 | 122 m/s | 8.5 / 11.4 / 14.4 Hz |
| 7 in, P/D 1.0 | 137 m/s | 7.3 / 9.8 / 12.4 Hz |
| 6 in, unpowered | 133 m/s | 7.3 / 9.9 / 12.5 Hz |

At the current 39.9 Hz mount no realistic rotor whirls inside the tunnel. A
mount of 8–14 Hz puts whirl at 30–50 m/s, between the first (4.2 Hz) and
second (28.6 Hz) wing modes.

**4. Pazy modes with the nacelle** (`pazy_frequencies_with_nacelle.csv`;
non-rotating nacelle as a rigid point inertia)

| Nacelle and station | Modes (Hz) | Disk from root / tip |
|---|---|---|
| none | 4.20, 28.61, 42.13, 83.61, 105.25, 164.70 | |
| 6 in at node 5, y = 0.153 m | 4.19, 27.12, 40.71, 69.52, 104.86, 109.89 | 0.077 / 0.321 m |
| 6 in at node 8, y = 0.268 m | 4.13, 24.60, 38.59, 80.04, 98.41, 103.17 | 0.192 / 0.206 m |
| 6 in at node 10, y = 0.344 m | 4.04, 24.88, 36.62, 80.72, 100.87, 107.55 | 0.268 / 0.129 m |
| Xu scaled at node 5 | 4.19, 26.63, 39.48, 64.52, 100.55, 104.71 | 0.079 / 0.323 m |

**5. Wing flutter with the nacelle** (`run_flutter_vg.jl`, `vg_*.csv`, `vg_*.png`;
native AeroBeams eigenvalue analysis about the nonlinear static equilibrium,
Indicial strip theory, as `test/examples/eigenAeroelastic/PazyWingFlutterPitchRange.jl`;
nacelle at node 5 as a rigid point inertia, no rotor aerodynamics, gravity off)

| Configuration | Root pitch | Hump mode (3): onset – offset | Main flutter (mode 2) | Mode 3 again |
|---|---|---|---|---|
| clean wing | 1° | 62.2 – 74.3 m/s, 33 Hz | 85.3 m/s, 14.5 Hz | |
| clean wing | 3° | 50.0 – 57.2 m/s, 31 Hz | 81.3 m/s, 12.2 Hz | 114.0 m/s |
| 6 in powered nacelle, 41.5 g | 1° | stable | 85.2 m/s, 14.1 Hz | |
| 6 in powered nacelle, 41.5 g | 3° | stable | 81.6 m/s, 11.9 Hz | 114.2 m/s |
| Xu-scaled nacelle, 49.1 g | 1° | stable | 85.0 m/s, 13.9 Hz | |
| Xu-scaled nacelle, 49.1 g | 3° | stable | 81.7 m/s, 11.7 Hz | 114.3 m/s |

The clean hump boundaries agree with the AeroBeams reference curves and the tests
(3°: onset 49 m/s, offset 58 m/s, Drachinski et al.). The nacelle does not raise
the main flutter speed (81–85 m/s, within 0.4 m/s): it removes the hump mode,
whose peak damping drops from +2.1 1/s to −3.9 1/s at 3°. The likely cause is
the nacelle mass 69 mm ahead of the elastic axis (mass balance); a sweep of the
nacelle mass and offset would confirm it. The earlier screening reported only the first unstable speed, so it
compared the clean hump onset (52 m/s) with the main flutter of the wing with
the nacelle; that comparison was wrong.

**6. Operating points of the Bohnisch-type rotor** (`run_operating_points.jl`:
`reference_rotors.csv`, `pazy_operating_points.csv`)

Parts 1–5 use a helical-pitch rotor. The coupled case now uses a Bohnisch-type rotor
instead (`examples/nonlinear_wing_propeller`, FORMULATION.md §13.7–13.8). It has 4 blades,
R = 76.2 mm, c/R = 0.3 and a root at 0.2R, with Bohnisch's twist about β75. It runs at a
set rpm, and β75 is trimmed to zero mean shaft torque (windmilling), as Bohnisch trims his
rotor at 2,500 rpm.

The reference rotors:

| Rotor | R (m) | B | c/R | rpm | V (m/s) | J | Ω/ω_mount | tip speed (m/s) | operation |
|---|---|---|---|---|---|---|---|---|---|
| Mair (Reed's basic model) | 0.152 | – | 0.17 | 382 | 6.7 | 3.46 | 0.84 | 6 | fixed rpm, helical blade |
| Chang | 1.15 | 4 | 0.17 | 1,555 | 82 | 1.38 | 3.25 | 187 | constant J, twist 62.6° to 21.4° |
| Xu | 0.762 | 3 | 0.12 | 1,547 | 77 | 1.96 | 3.68 | 123 | constant J, β75 = 35° |
| Bohnisch | 0.9 | 4 | 0.30 | 2,500 | 130 | 1.73 | 2.26 | 236 | constant rpm, β75 trimmed (30.4°–41.6°) |

Chang's blade follows Mair's (c/R = 0.17). The references fly at J = 1.4–2.0 with
Ω/ω_mount = 2.3–3.7. At the same J, rpm = 60V/(JD). The Pazy rotor is 12 times smaller
than Bohnisch's and flies about 3 times slower, so it turns about 4 times faster.
Bohnisch's 2,500 rpm on this rotor would give J ≈ 6.3 at 40 m/s.

**Windmilling trim** (`examples/nonlinear_wing_propeller/run_windmilling_trim.jl`,
`cases/data/pazy_windmilling_trim.csv`). The isolated rotor uses a free wake and the
case lattice: 6 × 2 panels, a 0.014c core, a 5° step and one revolution of wake. A secant
method finds the β75 that gives |CQ| ≤ 1e-6.

| J | 0.75 | 1.0 | 1.25 | 1.5 | 1.75 | 2.0 | 2.5 | 3.0 | 3.5 | 4.0 | 4.5 | 5.0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| β75 (deg) | 17.34 | 23.16 | 28.46 | 33.23 | 37.50 | 41.30 | 47.67 | 52.69 | 56.71 | 59.95 | 62.62 | 64.84 |
| helix φ75 (deg) | 17.66 | 23.00 | 27.95 | 32.48 | 36.60 | 40.33 | 46.70 | 51.85 | 56.05 | 59.50 | 62.36 | 64.77 |

Bohnisch's full-scale table gives 37.57° at J = 1.733 and 41.61° at J = 2.0. The UVLM
gives 37.5° and 41.3°.

**Constant rpm** (the case default is 8,000 rpm, J = 1.97 at the 40 m/s reference):

| V (m/s) | 20 | 30 | 40 | 50 | 60 | 70 | 80 |
|---|---|---|---|---|---|---|---|
| 6,000 rpm: J | 1.31 | 1.97 | 2.62 | 3.28 | 3.94 | 4.59 | (5.25, off the table) |
| 6,000 rpm: β75 (deg) | 29.65 | 40.83 | 48.92 | 54.95 | 59.54 | 63.03 | – |
| 8,000 rpm: J | 0.98 | 1.48 | 1.97 | 2.46 | 2.95 | 3.44 | 3.94 |
| 8,000 rpm: β75 (deg) | 22.79 | 32.78 | 40.83 | 47.17 | 52.22 | 56.26 | 59.54 |
| 8,000 rpm: helical tip Mach | 0.197 | 0.207 | 0.221 | 0.238 | 0.257 | 0.278 | 0.301 |
| 8,000 rpm: Re75 | 8.1e4 | 8.8e4 | 9.8e4 | 1.1e5 | 1.2e5 | 1.3e5 | 1.5e5 |
| 10,000 rpm: J | 0.79 | 1.18 | 1.57 | 1.97 | 2.36 | 2.76 | 3.15 |
| 10,000 rpm: β75 (deg) | 18.21 | 27.00 | 34.51 | 40.83 | 45.91 | 50.24 | 53.89 |

At 8,000 rpm the tip speed is 64 m/s and 1P is 133 Hz. Ω/ω_mount is 3.3 on the
39.9 Hz mount (13.3 on a 10 Hz mount), and Ω/ω_wing1 is 32 (4.19 Hz first Pazy mode).

**Constant pitch** (β75 = 40.83°, windmilling at J = 1.97): the rpm is proportional to V.

| V (m/s) | 20 | 30 | 40 | 50 | 60 | 70 | 80 |
|---|---|---|---|---|---|---|---|
| rpm | 4,000 | 6,000 | 8,000 | 10,000 | 12,000 | 14,000 | 16,000 |
| helical tip Mach | 0.111 | 0.166 | 0.221 | 0.277 | 0.332 | 0.387 | 0.443 |

**Is 8,000 rpm too high?** Not physically:

- the helical tip Mach number is 0.22–0.30;
- a 6 in thin electric APC propeller is limited to 150,000/6 = 25,000 rpm;
- Ω/ω_mount = 3.3 lies inside the 2.3–3.7 of the references.

The scale effect is Ω/ω_wing1 = 32. The references have 7–9, but the Pazy wing is slow
for its size, and no rotor that fits it can match that ratio. The cost is numerical: one
5° step is 1.04e-4 s, so one second of simulated time takes 9,600 steps.

6,000 rpm is a defensible alternative. It gives J = 1.97 at 30 m/s, tip Mach 0.15–0.25,
Ω/ω_mount = 2.5, and 25 % fewer steps. Its trim table ends near 76 m/s.

**Nacelle** (Bohnisch's procedure, FORMULATION.md §13.8). The procedure is

- I_x = m_rotor R²/3;
- I_P = I_x/2 + m_rotor x_rotor² + m_motor x_motor².

It reproduces Bohnisch's 2.38 and 4.85 kg m². For the Pazy, his masses are scaled by
(R/0.9 m)³:

| Quantity | Value |
|---|---|
| rotor mass | 5.34 g |
| motor mass | 15.17 g |
| hub from pivot | −91.0 mm |
| motor from pivot | −68.2 mm |
| S | −1.52e-3 kg m |
| I_P | 1.20e-4 kg m² |
| I_x | 1.03e-5 kg m² |
| K at 39.9 Hz | 7.55 N m/rad |

## Recommended configuration

| Item | Value |
|---|---|
| rotor | 3 blades, D = 6 in (0.1524 m), root at 0.15R |
| blade chord | c/R = 0.17, 12.95 mm (constant UVLM chord) |
| pitch | P/D = 1.3 (windmilling β75 = 28.9°, J = 1.3); P/D = 1.0 if the runs stay below about 55 m/s |
| windmilling rpm | 6,057 / 12,826 / 18,171 at 20 / 42.35 / 60 m/s |
| nacelle | powered, 2204-class motor: m = 41.5 g, S = −2.87e-3 kg m, I_P = 2.20e-4 kg m², Ix = 7.71e-6 kg m² |
| hub from pivot | −91.0 mm (pivot on the elastic axis, hub 45 mm ahead of the leading edge) |
| station | node 5, y = 0.153 m (Xu's 28 % of the span); node 8 if the root wall needs more clearance |
| mount | 10 Hz pitch/yaw (K = 0.87 N m/rad), ζ = 0.01. Superseded: computed with the wrong gyroscopic sign (part 3); the corrected P/D 2.0 rotor already whirls at 32.7 m/s on a 12 Hz mount |

In `run_case.jl` with `caseName = :pazy`:
`propellerRadius = 0.0762`, `bladeChord = 0.01295`, `blades = 3`,
`advanceRatio = 1.3`, `nacelleMass = 0.0415`, `nacelleFirstMoment = -2.87e-3`,
`nacelleInertia = 2.20e-4`, `spinInertia = 7.71e-6`, `mountFrequency = 10.0`,
`mountDamping = 0.01`; `hub_from_pivot_m = -0.091` in `cases/pazy_case.jl`.

## Limits of this study

- The whirl speeds come from the isolated model: rigid wing, quasi-steady
  propeller derivatives, no wing aerodynamics. The coupled UVLM case
  (`examples/nonlinear_wing_propeller`, `caseName = :pazy`) gives the whirl
  speed of the elastic wing with the nacelle, and should confirm the mount.
- Parts 4 and 5 hold the nacelle rigidly on the wing. On a 10 Hz mount the
  nacelle adds two modes and its mass balance acts through the mount.
- Re75 is 4e4–1.4e5. The UVLM is inviscid: profile drag, which shifts zero
  thrust below J = P/D and adds a small windmilling drag, is not modelled.
- A 10 Hz mount carries the nacelle weight with a static rotation of
  m g x_cg / K ≈ 0.028 N m / 0.87 N m/rad ≈ 1.8° when the wing stands
  vertical; preload or trim the flexure.
- Component masses are typical catalogue values; weigh the parts and rebuild
  the nacelle in `run_propeller_design.jl` (`powered_nacelle`).

## Sources

- Mair, Titurus and Rezgui (2021), *Stability analysis of whirl flutter in rotor-nacelle
  systems with freeplay nonlinearity*, Nonlinear Dynamics 104:65–89,
  doi:10.1007/s11071-021-06271-z; Mair et al. (2019), VFS Forum 75,
  https://research-information.bris.ac.uk/ws/files/196235518/Paper389_Proceedings.pdf
- Bohnisch et al. (2023), whirl flutter of a wing–propeller system, AIAA SciTech
  (FH Aachen record: https://opus.bibliothek.fh-aachen.de/opus4/frontdoor/index/index/year/2023/docId/10545)
- Chang, Sanghi and Cesnik (2024), VFS Forum 80 (the Chang case of this repository)
- Koch (2025), windmilling trim of whirl-flutter rotors, AIAA SciTech:
  https://elib.dlr.de/212090/1/SciTech2025_Koch_v3.pdf
- Xu, MSc thesis, TU Delft:
  https://repository.tudelft.nl/record/uuid:ac4b57c8-724f-43ce-871c-0bfc326874bb
- UIUC Propeller Data Site (geometry files of small propellers: c/R and β along
  the radius): https://m-selig.ae.illinois.edu/props/propDB.html
- APC Propellers, RPM limits (150000/D for thin electric propellers):
  https://www.apcprop.com/technical-information/rpm-limits/
- Houbolt and Reed (1962), *Propeller–nacelle whirl flutter*, J. Aerospace
  Sciences 29(3); Rodden and Rose (1989), propeller derivatives, as implemented
  in `dev/chang_eigenvalue`.
- Pazy wing: AeroBeams `create_Pazy` (nominal mesh, tip rod) and the AePW3
  large-deflection working group data.
