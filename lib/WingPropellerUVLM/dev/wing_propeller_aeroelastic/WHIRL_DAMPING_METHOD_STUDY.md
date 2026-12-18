# Two whirl-flutter points from time histories

Question: an eigenvalue analysis of the twin-propeller Chang wing gives two flutter
points, one for the inboard propeller and one for the outboard propeller. How are
they obtained from time histories, what are they in the current UVLM results, and
which damping method should be used for each propeller?

## 1. What the eigenvalue analysis calls "the flutter of a propeller"

In `main_vgf_chang.jl` each branch is named by `classify_modes`: the pylon with the
larger kinetic energy in the eigenvector gives the propeller (`BW1 - P1`, …). A flutter
point "of the inboard propeller" is therefore the speed where the eigenvalue of the
mode *dominated* by the inboard pylon crosses σ = 0. That mode also moves the outboard
pylon, and the other mode also moves the inboard pylon.

A pitch history of one propeller is the sum of every mode that moves that pylon:

    θ_P2(t) = A_out e^{σ_out t} cos(ω_out t + φ_out) + A_in e^{σ_in t} cos(ω_in t + φ_in) + (damped modes)

Moving block on θ_P2 fits one exponential to the FFT peak of each block. It returns
σ_out only when the outboard-dominated term dominates θ_P2 over the whole window, or
when the two frequencies are further apart than the block resolution 1/T_block, so
that the FFT peak isolates one mode. In that second case moving block separates the
modes by frequency, which is what makes it work when the whirl modes are well apart.

Between the two flutter speeds the inboard-dominated term grows and the outboard one
decays. On a long enough record the outboard pitch then grows, at the inboard rate.
The outboard flutter speed is a property of a mode, not of a single pitch history.

## 2. Test on the eigenvalue model

[`eigen_vs_time_domain.jl`](eigen_vs_time_domain.jl) uses the eigenvalue model of
`main_vgf_chang.jl` as the reference. It includes the three function files and
sections 1–4 of that script unchanged. Propeller nodes are 14 and 26 of 30
(η = 0.433 and 0.833).

- **Eigenvalues:** classification, seeding and Hungarian tracking as in
  `main_vgf_chang.jl`, 1–100 m/s, for the twin case and for each propeller alone.
- **Time histories:** at 66–88 m/s, the exact free response of the same Z(U) after
  a unit pitch rate of one pylon (all other states at rest), as the sum of its
  eigenmodes below 30 Hz (see section 5). Records of 5, 10 and 20 s.
- **Damping:** moving block (`examples/MovingBlockDamping.jl`) on each propeller's
  pitch, window from the kick to the end of the record. ERA on the four pylon
  channels.

[`plot_eigen_vs_time_domain.jl`](plot_eigen_vs_time_domain.jl) draws the V-g-f with
the time-domain points (`output/eigen_vs_time_domain/vgf_time_domain.png`) and
writes `flutter_points.csv`.

Eigenvalue branches that go unstable:

| Case | Branch (label at 0 m/s) | Flutter speed | Frequency | Pylon amplitude P1 : P2 at flutter |
|---|---|---|---|---|
| Twin | inboard-dominated (`BW1 - P1`) | 76.22 m/s | 3.52 Hz | 1.00 : 0.33 |
| Twin | outboard-dominated (`OOP1`) | 77.62 m/s | 3.41 Hz | 0.32 : 1.00 |
| Inboard propeller alone | `OOP1` | 76.35 m/s | 3.53 Hz | – |
| Outboard propeller alone | `OOP1` | 77.48 m/s | 3.45 Hz | – |

At the same airspeed the two twin branches are 0.03 Hz apart, a beat period of
about 36 s.

Flutter points from the free responses (speed in m/s, frequency in Hz):

| Method | Record | Inboard | Outboard |
|---|---|---|---|
| Eigenvalues (V-g-f) | – | 76.22, 3.52 | 77.62, 3.41 |
| Moving block, pitch of the excited propeller | 5 s | 76.35, 3.42 | 77.53, 3.42 |
| | 10 s | 76.31, 3.42 | 77.66, 3.42 |
| | 20 s | 76.24, 3.51 | 77.53, 3.48 |
| Moving block, pitch of the other propeller | 5 s | **73.80** | **73.85** |
| | 10 s | 75.32 | 75.32 |
| | 20 s | 76.04 | 76.04 |
| ERA, four pylon channels (either kick) | 5, 10, 20 s | 76.22, 3.52 | 77.62, 3.41 |

1. **Moving block on the excited propeller gives that propeller's flutter point**
   (within 0.13 m/s). After a kick on P1, the P1 pitch contains about 9 times more
   of the inboard-dominated mode than of the other mode, and the same holds for P2.
   With the frequencies 0.03 Hz apart, the other mode stays a small, slowly
   varying part of the record. The per-propeller time-history approach, without
   modal decomposition, works here.
2. **The record length matters for σ above the first flutter point.** With 20 s
   records the outboard σ above 79 m/s follows the inboard branch. The growing
   inboard-dominated part takes over the P2 history after about 10 s
   (`p2_history_77.png`). The outboard crossing (77.53 m/s) is still close, because
   there the difference between the two growth rates is small.
3. **Moving block on a propeller that was not excited is wrong, and R² does not
   show it.** At 76 m/s, with the kick on P2, P1 gives σ = +0.28 1/s (R² 0.95)
   while both modes are stable (−0.03 and −0.23 1/s). P1 starts at rest and is
   filled through the beat of the two modes. Over 5 s this looks like growth. The
   window-start check catches it: λ changes by 0.06–0.14 1/s when the start moves
   by 0.5 and 1 s, against ≤ 0.02 1/s on the excited propeller.
4. **ERA is exact in every case.** It gives the eigenvalues, the frequencies and
   the mode shapes from either run, so each mode is labelled by its dominant pylon
   as in `classify_modes`. The moving-block frequency is an FFT bin (0.49 Hz
   spacing in 5 s records), too coarse to tell 3.52 Hz from 3.41 Hz.

## 3. Current UVLM results

The `run_case.jl` histories excite P2 only (`impulsePropellers = [2]`). The two ERA
whirl modes reproduce each pitch history with R² ≥ 0.9998, so the content of each
channel is known:

| Run | Moving block P1 | Moving block P2 | ERA inboard-dominated | ERA outboard-dominated | P1 pitch: inboard / outboard mode | P2 pitch: inboard / outboard mode |
|---|---|---|---|---|---|---|
| 80 m/s | −0.09 (R² 0.47) | −0.84 (R² 1.00) | 4.089 Hz, σ −0.42 | 3.980 Hz, σ −0.69 | 1.43° / 1.33° | 0.64° / 3.15° |
| 82 m/s | +0.66 (R² 0.98) | −0.01 (R² 0.04) | 4.261 Hz, σ +0.41 | 4.149 Hz, σ +0.20 | 1.58° / 1.56° | 0.71° / 3.38° |
| 85 m/s, 15:04 run (settings unknown) | +0.46 (R² 0.99) | −0.29 (R² 0.90) | 4.005 Hz, σ +0.29 | 3.902 Hz, σ +0.06 | 1.84° / 0.98° | 0.85° / 2.00° |

σ in 1/s; ERA values do not change with model order 8, 12 or 16; amplitudes at
0.4 s.

- **Inboard:** no run excites P1, and its pitch contains both modes in equal parts.
  The moving block on P1 measures their beat (finding 3); its crossing near
  80.2 m/s is not the inboard flutter point.
- **Outboard:** P2 is excited, but it carries 20% of the inboard-dominated mode, and
  here the modes are 0.11 Hz apart (a beat of 9 s). The log-amplitude bends within
  a 5 s record: at 82 m/s moving block gives −0.01 1/s with R² 0.04, while ERA
  gives +0.20 1/s.
- **85 m/s run:** its outboard σ (+0.06) is below the 82 m/s value (+0.20), so it
  was not run with the settings of the 80 and 82 m/s runs. It is not combined
  with them.

From the 80 and 82 m/s runs (ERA, interpolated between two speeds):

| | Inboard | Outboard |
|---|---|---|
| Flutter speed | 81.0 m/s | 81.5 m/s |
| Frequency | 4.18 Hz | 4.11 Hz |

Chang (BD station): 81.92 / 84.06 m/s with interaction off, 79.66 / 82.08 m/s with
interaction on. The 0.5 m/s separation of the two UVLM points, against 2.1 m/s in
Chang, is a model question (plan, Phases 1–4), not a damping-method one.

## 4. Damping method

- **ERA on the pylon pitch and yaw channels** is the time-domain counterpart of the
  V-g-f. It gives the two eigenvalues, frequencies and mode shapes from one run.
  Each mode is labelled by its dominant pylon, so the inboard and outboard flutter
  points have the same definition as in `main_vgf_chang.jl`. Average over one rotor
  period first (`period` in `WhirlIdentification.era_modes`).
- **Moving block** is valid on the pitch of the excited propeller only, and only
  while that propeller's mode dominates the record. Use one run per propeller
  (impulse on P1 for the inboard point, on P2 for the outboard point). Accept a
  value when R² ≥ 0.95 and λ changes by ≤ 0.02 1/s when the window start moves by
  0.5 and 1 s. Do not apply it to a propeller that was not excited.
- In the UVLM model, the 20% cross content and the 9 s beat can bias the
  excited-propeller moving block by about 0.2 1/s. That is about 0.5 m/s, the whole
  separation of the two flutter points. Moving block alone therefore cannot place
  the two points; ERA is needed and moving block is the check.

UVLM runs that settle the two points:
- airspeeds 80, 81, 82, 83 and 84 m/s, all with the same settings;
- at each speed, one run with the impulse on P1 and one with it on P2, 5 s each.

ERA of both runs must give the same two modes. Moving block of the excited
propeller should agree with ERA where its validity check passes.

## 5. Side finding: unstable high-frequency modes in `main_vgf_chang.jl`

With propellers, Z(U) has eigenvalues with σ > 0 from 10 m/s on. They are absent
without propellers.

| Frequency | σ at 10 / 40 / 76 m/s [1/s] | Shape |
|---|---|---|
| 119 Hz | +0.40 / +1.58 / +2.98 | wing in-plane bending, torsion and in-plane rotation, largest at the tip |
| 312 Hz | +0.04 / +0.18 / +0.34 | same |
| 1.26 kHz, 1.28 kHz | up to +1.57 at 76 m/s | same |
| 20.8 kHz | +0.04 / +0.15 / +0.29 | in-plane rotation at node 25 |

The V-g-f tracks only the seeded modes, so it does not show them. A time
simulation of that model would diverge on them, which is why the free responses
of section 2 keep only modes below 30 Hz. The likely source is a propeller-derivative
term on the wing in-plane DOFs (v, θz), acting with ξ = 0; this was not
investigated further.

## 6. Supporting studies

- [`damping_method_study.jl`](damping_method_study.jl): two-pylon whirl model in
  three coupling regimes (`output/damping_method_study`). Same conclusions:
  - moving block on the excited propeller is right while its own mode dominates;
  - it drifts to the first flutter point on long records;
  - ERA is exact.
- [`whirl_mode_eigenanalysis.jl`](whirl_mode_eigenanalysis.jl): in-vacuo whirl modes
  of the `run_case` structure at the 85 m/s windmilling RPM. The rotating twin
  backward-whirl modes are 4.478 Hz (P1 : P2 = 0.41 : 1) and 4.569 Hz
  (1 : 0.41) with 100 elements, and 4.476 / 4.569 Hz with 30. The UVLM whirl modes
  are thus close in frequency and mixed before any aerodynamics.
- [`WhirlIdentification.jl`](WhirlIdentification.jl): moving block per channel,
  validity check, ERA and mode labelling, used for the UVLM histories.
