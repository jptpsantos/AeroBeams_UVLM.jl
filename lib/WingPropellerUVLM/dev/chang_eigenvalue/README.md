# Chang eigenvalue (V-g-f) model

Eigenvalue whirl-flutter model of the Chang wing with propellers on flexible
pylons, ported from `main_vgf_chang.jl` and the files it includes
(`Utilities_corrected.jl`, `corrected_structural_matrices_multi_prop_2.jl`,
`state_space_aeroelastic_corrected_multi_prop.jl`, in
`Wing + Propeller/Chang_VFS/wing_prop`, outside this repository), with the shared
Chang wing structure and four additional corrections. It is the frequency-domain reference for the time-domain
whirl-flutter study in
[`../wing_propeller_aeroelastic`](../wing_propeller_aeroelastic/README.md).

| File | Contents |
|:--|:--|
| `ChangEigenvalueModel.jl` | Chang wing and propeller data (`create_chang_eigenvalue_model`), structural matrices, aeroelastic state matrix `state_space(model, U)` |
| `VGFTracking.jl` | Eigenvalues over the sweep, mode labels, seeding and Hungarian tracking, flutter crossings with the dominant pylon |
| `run_chang_vgf.jl` | V-g-f run: in-vacuo modes, sweep, tracking, flutter table and plot |
| `validation/verify_structure.jl` | Wing mass properties, static bending sign, isolated frequencies and full/clamped M, K, C against the time-domain model |
| `validation/compare_with_original.jl` | Pylon and aerodynamic port check using the same bare wing in both models (requires the external files) |

Run from the repository root with the examples environment, which has the
packages (QuadGK, SpecialFunctions, FastGaussQuadrature, Hungarian, Plots):

```powershell
julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/chang_eigenvalue/run_chang_vgf.jl
julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/chang_eigenvalue/validation/verify_structure.jl
julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/chang_eigenvalue/validation/compare_with_original.jl
```

The parameters are at the top of `run_chang_vgf.jl`: the propeller positions
(`propellerSpanFractions`, `[]` for the clean wing), the advance ratio, the
compressibility option, the airspeeds and the number of tracked branches.
Results go to `output/`: `natural_frequencies.csv`, `vgf_branches.csv`
(σ and frequency of each tracked branch), `flutter_points.csv`, and the V-g-f
diagram `vgf.pdf` (and `vgf.png`) in the format of `main_vgf_chang.jl`: damping
above and frequency below, `darkrainbow` colours with six line styles, labels
from the in-vacuo mode classification, and each flutter point marked by black
dashed lines and a diamond.

## Model

- Wing: 30 beam elements over 7.5 m with the Chang stiffness (including the
  EIzy coupling) and lumped nodal inertia, 6 DOFs per node [u, v, w, α, β, γ]
  (x spanwise, y chordwise, z vertical), clamped root.
- Wing aerodynamics: strip theory with Peters finite-state inflow (5 states per
  node), elastic axis at a = −0.4.
- Propellers: four-blade rotor, R = 1.15 m, on a 5.6 ft pylon reduced to its
  first bending mode in pitch θ and yaw ψ (φ = x²/2L, in-vacuo 7.97 Hz);
  Rodden derivatives with the Houbolt–Reed blade integrals; rotor speed
  Ω = U/(μR) with μ = J/π.
- The flutter crossings are labelled by the propeller with the largest pylon
  kinetic energy at the first unstable speed; on the twin-propeller wing this
  separates the inboard and outboard flutter points.

## Shared wing structure

`chang_eigenvalue_wing` uses the bare-wing case in
[`ChangAeroelastic`](../../examples/chang_linear_aeroelastic/src/ChangAeroelastic.jl).
It builds the unconstrained `wingMass` and `wingStiffness` once. The V-g-f
assembly adds its mounts, speed-dependent gyroscopic terms and aerodynamic
matrices before removing the root coordinates. The former separate nodal
CG, inertia and element-center stiffness arrays are no longer model inputs.

- The structural axes are span, chord and down. CG offsets and inertia
  products follow the workbook column order. Each CG inertia is shifted
  to the beam axis once, before remapping.
- Integrating the full spatial inertia over nodal control volumes retains
  177.32852 kg at 30 elements. The previous density sampling gave 175.41040 kg.
  The new distribution still approximates the original point-mass locations.
- The physical chord rotation is β = −dw/dx. Element integration uses the
  full stiffness table, including EIzy and breakpoints inside elements.
- The pylon reduction uses the shared SI constants. The signed polar inertia
  convention and J-dependent spin law are unchanged.

## Other corrections to the original

Each is marked "Correction n" in `ChangEigenvalueModel.jl`.

1. **Gyroscopic sign.** The rotor tilts by α + θ in pitch and γ + ψ in yaw, so
   the gyroscopic moments, −IxΩ(γ̇ + ψ̇) in pitch and IxΩ(α̇ + θ̇) in yaw, act on
   the pylon and on the wing node with the same sign. The original had the wing
   blocks (`Hlocal`, `Cwing_gyro`) with the sign opposite to the propeller
   block `Cgyro_prop`.
2. **Propeller side force on u.** The rotor yaw plane contains the span: the
   side force acts on u (DOF 1), as the yaw-moment arm −eα·Y of the original
   already assumed, and the lateral hub velocity u̇ enters the yaw-plane inflow
   as −u̇/U. The original had the force and the velocity on v (DOF 2), with
   +v̇/U.
3. **Peters inflow at the tip node.** The coupling `Wo` uses the nodal length
   `L_node` (half an element at the tip), as the other wing terms; the original
   used the element length at every node.
4. **Compressibility of the blade lift slope** (`machCorrection`). `:local`
   uses the resultant Mach number of each blade section,
   M_r² = M²(1 + x²/μ²) = (V² + Ω²r²)/a², in the factor
   A/(2 + A√(1 − M_r²)) (Prandtl–Glauert times the compressible aspect-ratio
   correction). Where M_r² > 3/4 it is set to 3/4: the cut-off of the
   compressible lift slope at a_m = 4π of Rodden and Rose (1989). This is
   Eqs. 4.18–4.24 of Liu Xu (2020) and the form used by Doğru et al. (2026,
   Eq. 2) and Koch et al. (2024, Eq. 7); it is also the older
   `state_space*.jl` files. Below about 113 m/s at J = 1.29 the cut-off is not
   reached anywhere on the blade. `:fixed` keeps the original M_r² = 3/4 at
   every station and airspeed, which raises the factor by 36% (tip) to 56%
   (root) at 78 m/s.

`validation/compare_with_original.jl` supplies the same bare-wing matrices to
the external scripts in memory, matches their pylon mass conversion and applies
the corrections above. It checks the independent mount assembly and state
matrix with both Mach options. It does not test the original wing formulation.

## Results

B–D twin configuration at nodes 14 and 26 (3.25 and 6.25 m), with no
aerodynamic interaction between the wing and propellers. Values use linear
interpolation between adjacent integer airspeeds. The default is J = 1.33
and `:local`. The row at J = 1.37563 matches the windmilling RPM schedule
of the time-domain example.

| Mach correction | J | Inboard | Outboard |
|:--|--:|--:|--:|
| `:local` | 1.33 | 80.31 m/s, 3.78 Hz | 82.55 m/s, 3.58 Hz |
| `:local` | 1.37563 | 80.90 m/s, 3.81 Hz | 83.33 m/s, 3.59 Hz |
| `:fixed` | 1.33 | 76.56 m/s, 3.53 Hz | 78.12 m/s, 3.35 Hz |
| `:local` | 1.29 | 79.79 m/s, 3.75 Hz | 81.87 m/s, 3.56 Hz |
| `:fixed` | 1.29 | 76.19 m/s, 3.51 Hz | 77.65 m/s, 3.34 Hz |

The earlier wing assembly gave 80.31 and 82.41 m/s at the default settings.
Use the pylon participation at each crossing to identify the branches.
The labels assigned at zero spin can change with the mass model and do
not establish whirl direction at operating speed.

## Simplifications kept from the original

- The rotor diametral inertia is not in `IαP`, `IγP`, `IθαP` and `IψγP`
  (about 6% of `IαP`).
- The tracking cost uses the overlap of the displacement parts of the
  eigenvectors without normalizing them, so branches that nearly cross can
  swap; the dominant-pylon label of each crossing does not depend on the
  tracking.
- J is constant over the sweep (Ω = U/(μR)). The UVLM `run_case` uses
  1232.63 rpm at 65 m/s (J = 1.38); set `advanceRatio` to compare the two at
  the same J.
- The Theodorsen function is evaluated once, at the reduced frequency of the
  0.75R section (Liu Xu 2020, Eq. 4.45), not at each station.

## References for the compressibility factor

- V. Q. Liu Xu, *Propeller-Wing Whirl Flutter: An Analytical Study*, MSc
  thesis, TU Delft, 2020, Section 4.1.2, Eqs. 4.18–4.24.
- W. P. Rodden and T. L. Rose, "Propeller/nacelle whirl flutter addition to
  MSC/NASTRAN", MSC World User's Conference, 1989 (cut-off a_m = 4π, as cited
  by Liu Xu).
- J. Čečrdle, *Whirl Flutter of Turboprop Aircraft Structures*, Elsevier,
  2015, Sections 5.6–5.7.
- C. Koch et al., "Comparison of Unsteady Low- and Mid-Fidelity Propeller
  Aerodynamic Methods for Whirl Flutter Applications", Appl. Sci. 14, 850,
  2024, Eq. 7.
- Doğru, Eken and Eken, "Influences of Propeller Size and Spanwise Location on
  the Whirl Flutter of a Flexible Wing", Appl. Sci. 16, 10631, 2026, Eqs. 2–5.
