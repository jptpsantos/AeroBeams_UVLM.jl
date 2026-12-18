# Whirl-flutter verification plan: Chang wing, twin propellers at η = 0.42 / 0.83

2026-12-16. This plan verifies the `run_case.jl` Chang model step by step and
then compares its two whirl-flutter boundaries with Chang's. Each phase has a
goal, the analyses, the parameters to decide (**Decision** column) and an exit
criterion. A phase starts only when the previous one has met its exit
criterion.

## 1. Reference

Chang, BD station (inboard η = 0.42, outboard η = 0.83), windmilling. The
values are those of `PAPER_SPEEDS` in
`dev/chang_linear/studies/run_chang_twin_flutter_study.jl`:

| Mode | Interaction off | Interaction on |
|---|---|---|
| BW1 (inboard-dominated) | 81.92 m/s | 79.66 m/s |
| BW2 (outboard-dominated) | 84.06 m/s | 82.08 m/s |

The two crossings are 2.1 m/s apart. In the model both modes move both
propellers, so the labels mean "dominated by", not "only".

## 2. Evidence from the saved histories

The four pylon channels (P1/P2 pitch and yaw) were identified by two
independent methods:

- a shared two-mode fit, the model of `fit_whirl_modes` in the twin-flutter
  study, with a constant and a linear trend;
- an eigensystem realization (ERA) of model order 12 and 16. The channels are
  first averaged over one rotor period and decimated to 50 Hz.

σ is the growth rate (positive means unstable) and ζ = −σ/(2πf). Where both
modes are clean, the two methods agree to 0.01 1/s.

| History | Structural load | V (m/s) | BW1: f (Hz), σ (1/s), ζ | BW2: f (Hz), σ (1/s), ζ |
|---|---|---|---|---|
| `run_case`, 2026-12-15 | `:perturbation` | 80 | 4.09, −0.42, +1.6% | 3.98, −0.69, +2.8% |
| `run_case`, 2026-12-14 | `:perturbation` | 82 | 4.25, +0.43, −1.6% | 4.15, +0.21, −0.8% |
| `run_case`, 2026-12-16 | `:total`, generalized-α, implicit | 85 | 4.00, +0.30, −1.2% | 3.90, **+0.07, −0.3%** |
| `chang_linear_aeroelastic`, Dec 6–8 (before the `theta_chord` fix) | `:perturbation` | 80 / 81 / 82 / 83 / 84 | σ −0.23 / −0.36 / −0.32 / +0.14 / +0.49 | σ −0.48 / −0.62 / −0.57 / −0.10 / +0.37 |

In every history the amplitude ratio |P1|/|P2| is about 2.2 for BW1 and 0.43
for BW2. At 82 m/s ERA also finds a third component near 4.23 Hz, probably
from the large amplitude (P1 reaches 15°).

Each propeller has its own backward and forward whirl mode: BW1/FW1 inboard,
BW2/FW2 outboard. In this model BW1 (4.00 Hz) and BW2 (3.90 Hz) are only
0.10 Hz apart, and the wing connects the two pylons. Each BW mode therefore also
moves the other propeller, with the same whirl sense (yaw 90° ahead of pitch in
both). In BW1 the outboard pylon moves at about 45% of the inboard amplitude;
in BW2 the inboard moves at about 42% of the outboard amplitude. The FW modes
(8–12 Hz) appear in these records only at 0.01–0.07°, too small to identify
their damping.

**At 85 m/s BW2 is at its stability boundary (ζ ≈ −0.3%), not clearly
stable.** The outboard pitch P2 is the sum of its own BW2 part and the BW1
motion transmitted through the wing. The BW2 part grows from 2.2° to 2.9° over
5 s, and the BW1 part grows from 1.0° to 3.5°. At 0.10 Hz apart they move from
in phase to anti-phase in 5 s, so the P2 peaks fall from 3.4° to 1.0° at
4–5 s. Continued past 5 s, the fitted model has P2 growing again (3.4° at
5–6 s, 11° at 7–8 s). That continuation is a prediction, not a simulation.

Moving block (the repository `moving_block_metrics`, impulse start to 4.9 s)
on each channel:

| V (m/s) | P1 pitch: λ (1/s), ζ, R² | P2 pitch: λ (1/s), ζ, R² |
|---|---|---|
| 80 | −0.09, +0.4%, 0.47 | −0.84, +3.0%, 1.00 |
| 82 | +0.66, −2.3%, 0.98 | −0.01, 0.0%, 0.04 |
| 85 | +0.46, −1.9%, 0.99 | −0.29, +1.2%, 0.90 |

At 85 m/s P2 is not a single decaying mode:

- **The estimate depends on the window and the block length.** The same P2
  signal gives −0.29 (0.1–4.9 s, 2.1 s blocks), −0.37 (0.3–4.9 s, 1.1 s) and
  −0.56 1/s (1–5 s, 1.1 s).
- **Its frequency drifts.** Zero crossings give 3.94 Hz at 1 s, 3.97 Hz at
  3.5 s, 4.02 Hz at 4 s and 4.54 Hz at 4.5 s, a phase jump where the two parts
  cancel. P1 stays at 3.98–4.00 Hz.
- **Moving block on a synthetic signal made only of the two growing parts
  returns the same −0.56 1/s.** On each part alone it returns +0.07 and
  +0.30 1/s.

The blocks (1–2 s, FFT bin 0.5–0.9 Hz) cannot separate modes 0.1 Hz apart;
that needs blocks of at least 10 s, so 20–40 s of response. Figures are in
`output/whirl_comparison/`: `compare_pitch_histories.png`,
`decomposition_V85.png` and `moving_block_V85_P2.png`.

Crossings interpolated from these points:

| Source | BW1 | BW2 | Separation |
|---|---|---|---|
| Chang | 81.92 | 84.06 | 2.1 m/s |
| `run_case` V80/V82 (if both used the same settings) | ≈ 81.0 | ≈ 81.5 | 0.5 m/s |
| `chang_linear_aeroelastic`, 82/83 and 83/84 | ≈ 82.7 | ≈ 83.2 | 0.5 m/s |
| `run_case` V85 alone, slope 0.45 1/s per m/s (rough) | ≈ 84.3 | ≈ 84.8 | 0.5 m/s |

What this shows:

1. With the V80/V82 settings BW1 is close to Chang and BW2 is 2.5 m/s low.
   With the V85 settings BW2 is close to Chang and BW1 is 2.4 m/s high. No
   setting reproduces both, because the model keeps the crossings about
   0.5 m/s apart. The two modes are nearly degenerate (0.1 Hz apart, strongly
   mixed). This points to the structural coupling of the two pylons through
   the wing, the subject of phases 1 and 4.
2. The settings move both boundaries by about 3 m/s (V85 against the V80/V82
   trend). The histories do not record their settings, and some points are
   non-monotonic in speed, so they cannot be combined into one sweep.
3. Near the boundary σ rises at about 0.4–0.47 1/s per m/s, and σ is
   identified to about 0.01 1/s. One run at one speed can therefore rank a
   setting: ΔV_f ≈ −Δσ / 0.45.

## Phase 0: reference and bookkeeping (no runs)

**Goal:** answer the same question as Chang, with every result traceable to
its settings.

From Chang's paper:

| Item | Current model | Chang | Decision |
|---|---|---|---|
| Flutter frequencies BW1 / BW2 | ≈ 4.0 / 3.9 Hz | | |
| Windmilling RPM law (RPM or J against V), blade pitch | Constant J, 1232.63 rpm at 65 m/s | | |
| Structural damping (wing, pylon) | 0 | | |
| Analysis type (eigenvalue about the undeformed or the deflected state; time march) | Time march | | |
| Angle of attack, density | 3°, 1.225 kg/m³ | | |
| Rotor aerodynamics and wake model | Free-wake UVLM, 1 rev retained | | |
| Wing root (cantilever; wall image or none) | `wingSymmetry = true` in `run_case.jl`; `false` in the case file | | |
| Twin-configuration natural frequencies (non-rotating, rotating) | — | | |
| Single-propeller flutter speeds at η = 0.42 and 0.83 | — | | |

Tools (to be added to `dev/wing_propeller_aeroelastic`):

| Tool | Purpose |
|---|---|
| `fit_whirl_modes.jl` | Two-mode fit and ERA of saved histories; σ, f, ζ and the participation of each mode |
| `run_whirl_study.jl` | Labelled cases (speed and overrides of the `run_case.jl` parameters). Saves each history with a `settings.toml` (parameters, git commit), skips finished cases, writes `modes.csv` and `crossings.csv` |

Damping method:

| Item | Proposed | Decision |
|---|---|---|
| Primary estimate | ERA of the four pylon channels, each mode labelled by its dominant pylon (as `classify_modes`); moving block on the pitch of the excited propeller as the check. See [`WHIRL_DAMPING_METHOD_STUDY.md`](WHIRL_DAMPING_METHOD_STUDY.md) | |
| Validity check of each moving-block value | Only on an excited propeller; R² ≥ 0.95; λ changes by ≤ 0.02 1/s when the window start moves by 0.5 and 1 s | |
| When the check fails | Report the value as not a single-mode damping and use ERA of the same history | |
| Excitation | One run per propeller and speed (impulse on P1 for the inboard point, on P2 for the outboard point); ERA of both runs must give the same two modes | |

**Exit:** reference table filled; no history without its settings.

## Phase 1: structural model (no aerodynamics; minutes per case)

**Goal:** the wing, the pylons and the twin configuration match Chang before
any aerodynamics.

| Step | Analysis | Status, or comparison | Decision |
|---|---|---|---|
| 1a | Isolated wing; wing + one propeller, non-rotating | Done for `chang_linear_aeroelastic`: within 1.7% and 0.4% of Chang (`output/twin_propeller/theta_chord_fix_comparison/frequencies_vs_chang.md`). Repeat with the `run_case` structural model (code-to-code) | |
| 1b | Twin configuration (0.42 / 0.83), non-rotating: frequencies and mode shapes of the two pylon pitch/yaw pairs | How far apart the two pairs are and how much each propeller moves in the other's mode; against Chang if given | |
| 1c | Twin configuration rotating in vacuum at the windmilling RPM (gyroscopic, no aerodynamics) | `whirl_mode_eigenanalysis.jl`, 85 m/s RPM, 100 elements: backward whirl 4.478 Hz (P1 : P2 = 0.41 : 1) and 4.569 Hz (1 : 0.41); forward whirl 13.79 and 14.27 Hz. Alone: 4.556 Hz (η 0.42) and 4.491 Hz (η 0.83) | |
| 1d | Attachment stations: with 30 elements the nodes are η = 0.433 / 0.833, with 20 they are 0.40 / 0.85 (nearest node). Exact stations need Ne = 100 (wing panels kept at 30) or a non-uniform mesh | 30 against 100 elements: rotating twin whirl frequencies within 0.01 Hz | |

**Exit:** frequencies within 1–2% of Chang. The station error is either
removed or quantified.

## Phase 2: propeller aerodynamics (no structure; about one day of runs)

**Goal:** rotor loads and whirl derivatives are converged and at Chang's
operating point. These runs extend `CoreStudy.jl`. With interaction off, the
rotor loads do not depend on the wing.

| Step | Analysis | Decision |
|---|---|---|
| 2a | Windmilling trim (zero mean torque) at 65 m/s at each discretization; compare with 1232.63 rpm and with Chang | |
| 2b | CT and CQ, and quasi-steady whirl derivatives: hub in-plane forces (Fy, Fz) and moments (My, Mz) for shaft pitch and yaw, from α = 3° ± 1° and β = ±1° | |
| 2c | Independent check of 2b: quasi-steady strip-theory derivatives (Houbolt–Reed type) from the blade geometry at the same J | |
| 2d | Optional: unsteady derivatives from a prescribed 4 Hz, 0.5° pylon pitch (needs a prescribed-motion option) | |

Convergence families (one changes, the others nominal):

| Family | Levels proposed | Decision |
|---|---|---|
| Core (fixed) | 0.5, 1, 2, 4 mm | |
| Blade chordwise panels | 10, 15, 20 | |
| Blade radial panels | 10, 15, 20 | |
| Azimuth step | 5°, 2.5°, 1.25° | |
| Propeller wake | 1, 2, 3, 5 rev | |
| Speed | 83 m/s (65 m/s for the trim) | |

For the factor law, `chordCoreFactor` multiplies the full local chord. A value
of 0.1 therefore gives a 0.18 m core on the wing (one wing panel chord) and
about 2 cm on the blades. The core study already showed CT at 7.9 mm falling to
about a third of its 0.5 mm value.

**Exit:** derivatives change ≤ 2% between the last two levels; strip theory
agrees in sign and order of magnitude. The selected core, mesh, step and wake
length become the baseline.

## Phase 3: coupled solver (time-march numerics; 83 m/s, about 3 h per run)

**Goal:** the identified σ does not depend on solver choices, and the two codes
agree.

Baseline, proposed:

| Setting | Proposed | Decision |
|---|---|---|
| Speed | 83 m/s | |
| `structuralLoad` | `:perturbation` (pending phase 4a) | |
| `timeIntegrator` | `:newmark_beta`, α = 0.05 | |
| `couplingScheme` | `:implicit_predictor_corrector` | |
| `surfaceVelocity` | `:analytic` | |
| Aerodynamic discretization | From phase 2 | |
| `impulseMagnitude`, `impulsePropellers` | 250 N·m, [2] | |
| `endTime`, fit windows | 6 s; (1.5, 6) and (3, 6) s | |

| Step | Change from baseline | Decision |
|---|---|---|
| 3a | `:generalized_alpha` with ρ∞ = 0.9 and ρ∞ = 1.0 (Newmark α = 0.05 adds about σ = 0.008 1/s) | |
| 3b | `:loose_explicit` (one-step load lag, 0.013 rad at 4 Hz) | |
| 3c | `surfaceVelocity = :finite_difference` | |
| 3d | Azimuth step 2.5° | |
| 3e | Linearity: impulse 1000 N·m; impulse on [1] | |
| 3f | Length: 15 s at 85 m/s. Covers a full 10 s beat: if P2 is one decaying mode it keeps decaying; if it holds two modes, it grows again after about 5 s | |
| 3h | Single propeller at η = 0.83 only, 85 m/s: BW2 without BW1, where moving block on P2 is valid | |
| 3g | Code-to-code: `chang_linear_aeroelastic` with identical settings at the same speed | |

**Exit:** every Δσ ≤ 0.02 1/s (≈ 0.05 m/s), or the setting is fixed to the
converged choice.

## Phase 4: physical-model alignment with Chang (83 m/s plus single-propeller sweeps)

**Goal:** each modeling assumption matches Chang's, and the BW1/BW2 separation
is explained.

| Step | Analysis | Why | Decision |
|---|---|---|---|
| 4a | `structuralLoad = :trimmed_total` against `:perturbation` (`:total` starts from the undeformed wing: step transient) | V85 suggests about 3 m/s; Chang's linearization decides | |
| 4b | `wingSymmetry` true / false | Root condition | |
| 4c | Structural damping from Chang | Shifts both modes (1% damping ≈ 0.25 1/s ≈ 0.5 m/s) | |
| 4d | RPM law: 1232.63 against 1208 rpm at 65 m/s, or Chang's | Advance ratio and gyroscopic coupling | |
| 4e | Propeller wake 1 against 3 rev; wing wake 2 against 4 chords | Paper's wake cutoff | |
| 4f | Single propeller at η = 0.42 and at η = 0.83, three speeds each | Isolated boundaries: if within 0.5 m/s of each other, the separation must come from structure (phase 1); if about 2 m/s apart, the twin-model coupling is too strong | |

**Exit:** each choice is justified by Chang's description. The separation is
traced to a cause.

## Phase 5: flutter boundaries against Chang

**Goal:** the final comparison, with all settings frozen.

| Parameter | Proposed | Decision |
|---|---|---|
| Speeds | 79–87 m/s by 1 m/s, then 0.5 m/s around each crossing | |
| Interaction | Off (against 81.92 / 84.06), then on (against 79.66 / 82.08) | |
| Acceptance | BW1 and BW2 within ±1 m/s of Chang; separation BW2 − BW1 within ±0.5 m/s of 2.1 m/s; frequencies within 3% | |
| Other stations (BF 0.18, BE 0.28), thrusting | Optional | |

If the absolute level fails, return to phase 2. If the separation fails,
return to phases 1b–1d and 4f.

## Order and cost

| Phase | Runs | Wall time (estimate) |
|---|---|---|
| 0 | Tools and paper data | — |
| 1 | Eigenanalyses | Minutes |
| 2 | ≈ 15 aerodynamic cases | ≈ 1 day (overnight) |
| 3 | 7–9 | ≈ 1–1.5 days, two runs at a time |
| 4 | ≈ 6 at 83 m/s + 6 single-propeller | ≈ 1.5 days |
| 5 | ≈ 13 per interaction setting | ≈ 2 days each |

Times are scaled from the 2026-12-15 run (about 1.1 s per step at 5°, twin
propellers, 1-revolution propeller wake). A 2.5° step or a longer wake
multiplies them by 2–4.
