# UVLM speed-up plan — 15 December 2026

This is a study and a plan; no source file was changed. It builds on the
[October efficiency review](../efficiency_2026-10-19/README.md), whose
allocation and copy fixes are already in the code. That review left the
induced-velocity arithmetic, coupling iteration counts and long-wake methods
as open items; this plan addresses them.

Paths are relative to `lib/WingPropellerUVLM` unless written in full.

## 1. Summary

- **The cost is induced-velocity summation.** Each UVLM trial builds the AIC
  (`Nb²`), the wake downwash at the control points (`Nb·Nw`) and the near-field
  segment velocities (`≈2Nb·(Nb+Nw)`). Each accepted step adds free-wake
  convection (`Nw·(Nb+Nw)`). Dense LU (`Nb³`) accounts for about 9% of a
  threaded trial at `Nb = 1100`.
- **The parallel code exists but is not used.** All four summation stages
  already have `Threads.@threads` paths. But no run-script header passes
  `--threads`, and neither `JULIA_NUM_THREADS` nor VS Code's `julia.NumThreads`
  is set on this machine. Runs therefore use one thread. Starting Julia with
  6 threads made a Chang twin-propeller step 3.6× faster, even on a loaded
  machine (Section 2).
- **The coupling loops call the UVLM several times per step.** All three
  drivers use fixed-point iteration with constant relaxation. The two AeroBeams
  drivers need at least three UVLM trials per step; the linear driver needs at
  least two. The Chang twin case used 5 per step. Pazy, at the relaxation of
  0.5 used by its run script and bifurcation studies, averaged 8.4 iterations,
  so ≈9.4 UVLM trials per step. Those trials take 87% of a Pazy step; the
  AeroBeams solves take 7%.
- **The kernel itself is slow per segment.** It evaluates rings with keyword
  flags, skip tuples and five returned vectors, one receiver at a time, so it
  does not vectorize. A flat segment list in struct-of-arrays layout, vectorized
  across receivers, should be 2–4× faster per core. A prototype must confirm
  this.
- **Recommended order:** first, run with threads (and one BLAS thread for
  small systems), which needs no code change. Then the kernel rewrite and the
  coupling acceleration, in the order of the priority case: rotor cases gain
  more from the kernel, Pazy more from fewer iterations. Then parallel sweeps.
  Fast summation and wake modelling come last, for long rotor wakes. Estimates
  (Section 5): ≈12× per step on Chang twin and ≈5× per run on Pazy, with
  parallel branches multiplying sweep throughput on top. Fast summation is the
  only item that changes the `Nw²` scaling of 3-revolution rotor wakes, and it
  is approximate.

## 2. Where the time goes

### 2.1 Operation counts

`Nb` is the number of bound panels and `Nw` the number of active wake panels.
Symmetric images double every count.

| Stage | Function | Receivers × sources | When |
|:--|:--|:--|:--|
| AIC | `influence_coefficients!` (`src/backend/induced.jl:292`) | `Nb × Nb` | every trial (moving geometry) |
| Downwash RHS | `normal_velocity!` (`src/backend/circulation.jl:81`) | `Nb × Nw` | every trial |
| Circulation | `circulation!`, LAPACK `getrf/getrs` | `Nb³/3` flops | every trial |
| Near-field forces | `near_field_forces!` (`src/backend/nearfield.jl:178`) | `≈2Nb × (Nb+Nw)` | every trial |
| Wake convection | `get_wake_velocities!` (`src/backend/wake.jl:135`) | `≈Nw × (Nb+Nw)` | once per accepted step |

With `interaction=false`, only sources in the receiver's interaction group are
summed.

### 2.2 Measured: Chang twin propellers

Fixture: the `wing_propeller_aeroelastic` Chang case with propellers at
η = 0.42 and 0.83. It has 30 elements, a 10×30 wing, 4 blades of 10×10 per
propeller, 82 m/s, a 5° azimuth step, and `interaction=false` (the case
default). The 1-revolution propeller wake and 1.75-chord wing wake were
developed by 76 coupled steps. This gives `Nb = 1100`, `Nw = 7920` and 9
surfaces. Script: [measure_uvlm_stages.jl](measure_uvlm_stages.jl); raw
output: [chang_twin_stages.txt](chang_twin_stages.txt).

| Stage | 1 thread | 6 threads | Ratio |
|:--|--:|--:|--:|
| AIC | 116 ms | 14 ms | 8.2 |
| Downwash RHS (wake → control points) | 925 ms | 134 ms | 6.9 |
| LU solve (OpenBLAS 1 / 6 threads) | 136 ms | 77 ms | 1.8 |
| Near-field forces | 1747 ms | 510 ms | 3.4 |
| **Full trial** (`propagate_system!`, `advance_wake=false`) | ≈2.9 s (sum) | 897 ms | ≈3.3 |
| **Wake convection** (commit) | 7801 ms | 1780 ms | 4.4 |
| **Step** (5 trials + commit) | ≈22 s | ≈6.3 s | ≈3.6 |

- In a threaded step, trials take 71% and the commit 28%. Within a threaded
  trial, near-field forces take 57%, downwash 15%, LU 9% and AIC 2%. The
  remaining ≈18% is geometry, buffer copies and measurement noise; WP0
  resolves it.
- The coupled march used 5 coupling iterations per step and 287 s for 76 steps
  with the wake still filling. The first step took 53 s, almost all of it
  compilation. At ≈6.3 s per step, the configured 5 s run (≈9,300 steps) takes
  about 16 h on 6 threads on this machine as it was loaded.
- With the paper's 3-revolution propeller wake, `Nw ≈ 19,400`. Wake
  convection in a propeller group then grows by ≈8× and becomes the largest
  cost.
- **Caveat.** Other Julia jobs used about 10 of the 12 logical cores
  throughout. The raw kernel measured 39 ns per segment (56 ns with finite
  core), several times what an idle i7-10750H should reach. Absolute times and
  thread ratios are therefore indicative only; WP0 repeats them on an idle
  machine.

### 2.3 Measured: Pazy wing

Fixture: the `run_pazy_wing_uvlm.jl` settings. These are the refined mesh,
10° sweep, 73 m/s, 6°, a 10×20 symmetric UVLM, 20 wake rows and a 0.25-chord
step, with strong coupling (relaxation 0.5, tolerances 1e-4) and a small tip
pulse. The run was 154 steps (0.05 s) after a warm-up, on 1 Julia thread and
6 OpenBLAS threads, sampled by Julia's profiler. Script:
[measure_pazy_split.jl](measure_pazy_split.jl); raw output:
[pazy_split.txt](pazy_split.txt) and
[pazy_profile_flat.txt](pazy_profile_flat.txt).

871 ms per step. Coupling iterations averaged 8.43, with a maximum of 10.
Steps per iteration count: 6 → 1, 7 → 10, 8 → 69, 9 → 70, 10 → 4.

| Part of the step | Share of samples |
|:--|--:|
| UVLM trials (`evaluate_trial!`) | 87% |
| — near-field forces | 52% |
| — downwash RHS | 16% |
| — AIC | 9% |
| — LU solve | 9% |
| Wake commit (`advance_wake!`) | 6% |
| AeroBeams structural solves | 7% |

- Each step makes ≈9.4 UVLM trials: 8.4 iterations, plus the final
  consistency trial whenever the last geometry changed. Iteration count is the
  dominant factor for this case.
- The LU solve costs ≈8 ms per 200×200 system. The October review measured
  0.35 ms with one BLAS thread. The six OpenBLAS threads were waiting for cores
  taken by other jobs. One BLAS thread recovers most of this 9% at once.
- The structure is not the bottleneck here.
- At this cost, a 40 s branch of the LCO and bifurcation studies (≈84,000
  steps at the 52 m/s reference step) takes ≈20 h in one process on the
  loaded machine.

### 2.4 UVLM evaluations per accepted step, by driver

| Driver | Coupling loop | Minimum UVLM trials per step | Relaxation |
|:--|:--|:--|:--|
| `wing_propeller_aeroelastic` (linear structure), `:implicit_predictor_corrector` | `partitioned_aeroelastic_step` (`src/aeroelastic/StructuralTimeIntegration.jl:339`) | 2: the load residual needs a previous iteration (line 434); the commit reuses the last trial | constant; 1.0 for Chang, 0.5 for Xu |
| same, `:loose_explicit` | `loose_explicit_aeroelastic_step` | 1 | — |
| Pazy, `:strong` | `examples/pazy_aerobeams_coupled/PazyWingUVLMCoupling.jl:535` | 3: two iterations for a load residual plus the final consistency trial (line 575); at least 2 AeroBeams Newton solves | constant; 0.5 in the run script, 0.3 constructor default |
| Chang AeroBeams nonlinear | `examples/chang_aerobeams_coupled/src/CoupledSolver.jl:624` | 3: same pattern, final trial at line 658 | constant |

Every coupling iteration repeats the full trial: AIC, LU, downwash and
near-field. Within a step the wake is frozen (`advance_wake=false`), so only
the bound geometry changes between trials.

## 3. Rules for changes

The [AGENTS.md](../../../lib/WingPropellerUVLM/AGENTS.md) rule applies:
results must not change in a reorganization, and reference data is
regenerated only for an intended change of results, stated in the commit.
Each work package below is assigned one of four classes:

| Class | Meaning | Verification |
|:--|:--|:--|
| **A** bit-identical | Same operations in the same order per output | Bitwise equality of trial outputs and of a short coupled run; existing suites unchanged |
| **B** roundoff | Reordered sums or a different factorization | Trial outputs within `rtol ≈ 1e-12`; short coupled runs within `rtol ≈ 1e-9`; long-run statistics (damping, frequency, LCO amplitude) unchanged; reference data regenerated once, with a commit note |
| **C** tolerance | Different iteration path to the same converged equations | Differences scale with coupling tolerances (rerun with tolerances ÷10); response metrics within agreed bounds; iteration counts reported |
| **D** approximation | Changes the discrete model (fast summation, wake treatment, step size) | Convergence study of the outputs of interest against the direct method, as in `dev/studies` |

The verification commands are those in
[CODE_STYLE.md](../../../lib/WingPropellerUVLM/CODE_STYLE.md#tests), plus
the equivalence harness of WP0.

## 4. Work packages

### WP0 — Benchmark harness and baseline (class A, ≈1–2 days)

*Why:* every later decision needs a clean baseline, and today's numbers were
taken on a loaded machine.

- Move the two scripts of this folder into `dev/performance/` as run scripts
  following CODE_STYLE. Use three fixtures: Pazy (10×20, symmetric, 20–30
  wake rows), Chang twin with 1 and 3 revolutions, and Xu.
- Record, per fixture: stage times (1, 6 and 12 threads), trial and commit
  times, coupling iterations per step, the UVLM/structure split from the
  profiler, compile time to first step, and allocations per trial.
- Run on an idle machine, plugged in, with the median of repeats. Record the
  Julia, BLAS and thread settings with each result.
- Equivalence harness, extending
  [compare_coupled.jl](../efficiency_2026-10-19/compare_coupled.jl): a short
  coupled run per fixture that saves Γ, nodal loads, wake vertices and
  structural states, compared bitwise (A), by `rtol` (B) or by response
  metrics (C/D).
- Explain the ≈18% of the threaded trial outside the four stages.

### WP1 — Run with threads (class A, ≈½ day)

*Why:* the 3.6× per step measured in Section 2.2 needs no code change.

- Put `julia --threads=6 --project=...` in every run-script header and README.
  Add `"julia.NumThreads": 6` to `.vscode/settings.json` for the REPL. The CPU
  has 6 physical cores; measure 6 against 12 (`auto`) in WP0, since
  hyperthreads rarely help floating-point-bound loops.
- BLAS policy: the LU runs between threaded kernels, so 6 BLAS threads do not
  oversubscribe Julia's threads. At `Nb = 1100`, 6 BLAS threads were 1.8×
  faster than one. At `Nb = 200` (Pazy) they made each solve ≈20× slower than
  the single-thread October figure, because other jobs held the cores. Call
  `BLAS.set_num_threads(1)` for Pazy-size systems now, and for every process
  when several run at once (WP6). Set the policy for larger systems from WP0.
- Expected gain: 3.5–5× per step on the rotor case. Pazy gains ≈9% from the
  BLAS setting; threads help it less, since its `Nb = 200` loops are short and
  the AeroBeams solve is serial. For Pazy, parallel sweeps (WP6) are the better
  use of the cores.

### WP2 — Threading quality (class A, ≈1–2 days)

- **One implementation of threaded wake convection.**
  `examples/chang_linear_aeroelastic/src/chang_threaded_wake.jl` duplicates
  the backend's threaded `get_wake_velocities!` (`:dynamic` there, `:static`
  in `src/backend/wake.jl:310`). `general_uvlm_coupling.jl:432` and
  `chang_simulation.jl:296` select it. Keep the backend version and delete the
  copy, after checking bitwise equality.
- **Nesting.** `@threads :static` (`circulation.jl:154`, `nearfield.jl:270,273`,
  `wake.jl:310`) raises an error when called from a task other than the main
  one. That rules out running cases concurrently with `Threads.@spawn`. Use
  `:dynamic`, or chunked tasks over a flat receiver list across all surfaces;
  this also replaces 1–2 synchronization barriers per surface with one per
  stage. Per-receiver summation order is unchanged, so results stay
  bit-identical.
- **Near-field scaling.** Near-field forces reached 3.4× on 6 threads, against
  4.4–8.2× for the other stages. Profile allocation inside
  `_imperial_induced_velocity` (views and closures) and the per-surface
  barriers before changing anything.

### WP3 — Induced-velocity kernel rewrite (class B, ≈1–2 weeks including validation)

*Why:* every stage spends its time in `bound_induced_velocity` reached
through `ring_induced_velocity`. That path evaluates one panel at a time with
a dozen boolean edge flags, checks skip tuples per panel, returns five `SVector`s,
and does not vectorize. Where cores differ between panels (the
segment-proportional core law, and every cross-surface AIC block, since
`reuseEdges = !finite_core` at `induced.jl:384`), all four edges of every ring
are evaluated.

Design:

1. **Segment list per trial.** Once per trial (O(N)), build a
   struct-of-arrays list per sending surface and wake: endpoints, net
   circulation of each unique edge (`Γ_left − Γ_right` for shared edges with
   equal cores), core size, and a flag for trailing semi-infinite vortices.
   Mirror images are appended with reversed orientation. The RHS, near-field
   and convection stages all use it.
2. **Receiver-vectorized loop.** Tile receivers in blocks (≈256, in
   struct-of-arrays layout). For each segment, update the whole block in an
   `@simd` loop without branches. Each receiver still accumulates in segment
   order, so the result is deterministic and independent of thread count. The
   finite-core flag is constant per (receiver group, sending surface) block, so
   each block runs a branch-free loop specialized on it.
3. **Exclusions.** A receiver at a segment's own midpoint (near field) or on
   its own wake vertex (convection) must skip that segment. Precompute the one
   or two excluded receiver indices per segment and mask them with `ifelse`
   inside the vector loop. The `keepReflected` rule for receivers on the
   symmetry plane carries over unchanged.
4. **AIC.** It keeps per-panel columns, so it stays ring-based. It reuses
   edges whenever the cores are uniform, including cross-surface blocks, and
   uses the same vectorized segment kernel.
5. **Fused wake pass.** Control points (RHS) and segment midpoints (near field)
   see the same frozen wake within a trial. Process them as one receiver set,
   in a single pass over the wake segments.

Steps: first a prototype in `dev/performance` comparing time and maximum
relative difference with the current functions on the three fixtures. Then
property tests on random warped and multi-surface geometries with symmetry,
trailing vortices and interaction masks: the segment list must reproduce
exactly the set of segments the ring code evaluates. Then switch the stages
over one at a time.

*Class B:* `Γ_a·v − Γ_b·v` becomes `(Γ_a − Γ_b)·v`, and the summation order
changes. Reference data must be regenerated once.

*Expected gain:* 2–4× per core on every summation stage. That is ≈2× fewer
kernel calls where edges are not reused today, times 2–4× from AVX2
vectorization, minus overheads. The gain stacks with WP1.

*Not proposed:* `Float32`, which loses accuracy in the near-singular kernel
and the `r·r − r·r` cancellations. `@fastmath`, which allows contraction and
reassociation that cannot be controlled. LoopVectorization.jl, whose
maintenance status does not fit Julia 1.13.

### WP4 — Linear algebra and per-trial overheads (class A/B, ≈2–3 days)

- **Block-diagonal LU when `interaction=false`** (class B). The AIC is then
  block diagonal by interaction group: the measured nonzero fraction of 0.339
  is exactly `(300² + 2·400²)/1100²`. Factoring the blocks separately costs
  `Σ n_g³ / Nb³ = 0.12` of a dense LU, so ≈77 → ≈10 ms per trial.
- **Skip the AIC copy** in `copy_system!` (`src/UVLMState.jl:56`) when the next
  propagation rebuilds the AIC. The facade always rebuilds it. That is
  `Nb² × 8 B` = 9.7 MB copied twice per trial and commit at `Nb = 1100`
  (class A).
- **Allocation-free trials.** Make RHS and near-field allocation-free; with
  threads, garbage collection stops every thread (class A).
- Keep the dense direct solve. An iterative solve warm-started from the
  previous step's factorization only pays off at larger `Nb` and adds a
  tolerance. Revisit if `Nb` grows beyond ≈3000.

### WP5 — Fewer UVLM evaluations per step: coupling acceleration (class C, ≈1–2 weeks)

*Why:* each removed coupling iteration saves one full trial and, for the
AeroBeams drivers, one nonlinear Newton solve. The Chang twin case used 5
iterations where the minimum is 2. Pazy used 8.4 with constant relaxation 0.5,
and its trials are 87% of the step. Constant under-relaxation is the slowest
standard choice for strongly coupled problems.

1. **One shared interface accelerator** in `src/aeroelastic`, used by all three
   loops (this also addresses the duplicated loops noted in October). Modes:
   `:constant` (today's behaviour, the default during validation), `:aitken`
   (dynamic Aitken Δ² relaxation; a few lines), and `:iqn_ils`. IQN-ILS is the
   interface quasi-Newton method with a least-squares inverse Jacobian; it
   reuses secant pairs from the last `q` steps and filters near-dependent
   columns. The interface vector is small: the generalized DOFs in the linear
   driver, and the grid plus vortex offsets in Pazy (≈700 entries). The
   least-squares cost is negligible.
2. **Better predictor.** Pazy extrapolates the geometry linearly
   (`PazyWingUVLMCoupling.jl:462`). The linear driver starts from a load-free
   structural predictor. Try second-order extrapolation, and the previous
   step's converged load in the predictor.
3. **Do not discard the final consistency trial.** When the final trial fails
   acceptance, its `(x, F(x))` pair goes into the accelerator history instead
   of being discarded. Keep the invariant that the accepted state carries loads
   evaluated at the accepted geometry.
4. **Frozen-wake inner iterations (optional, class C).** Within a step, compute
   the wake-induced velocities at the receivers once, at the first trial
   geometry, and reuse them in the inner iterations. The final consistency
   trial stays exact, so acceptance is checked against the exact UVLM. When
   `Nw ≫ Nb` this removes most of each inner trial's cost. Only the AeroBeams
   drivers have a final exact trial; the linear driver would need one added.
5. **Decision for you:** whether the "at least 2 iterations" load-residual
   rule stays when a final consistency check exists.

*Validation:* the WP0 harness, at today's tolerances and at tolerances ÷10.
Compare tip histories, moving-block damping and frequency, Pazy LCO
amplitudes, and Chang pylon damping. Report mean and maximum iterations.

*Expected gain:* from 5 to ≈2–3 trials per step on Chang, i.e. 1.5–2× per
step with today's commit cost. On Pazy, from ≈9.4 to ≈4 trials and from 8.4 to
≈3 Newton solves per step, i.e. ≈2.2×. For Pazy this is the largest single
gain, and it should be prototyped first if Pazy is the priority. The Pazy
interface is the 10×20 grid plus offsets, so IQN-ILS costs nothing
measurable.

### WP6 — Throughput of studies (class A, ≈2–3 days)

- **Parallel sweeps.** Pazy LCO speeds, bifurcation branches, flutter sweeps
  and Chang speed sweeps are independent runs executed one after another in
  one process. Run them in separate processes (`Distributed.pmap`, or k
  terminals with `--threads=6÷k`). For `Nb = 200` fixtures, k processes × 1
  thread should beat 1 process × k threads; measure in WP0.
- **Linear analysis first.** `examples/pazy_aerobeams_coupled/PazyLinearAeroelastic.jl`
  already gives flutter boundaries from a linearized UVLM. Use it to place
  boundaries, and time-march only near them and for LCOs.
- **Restart from developed states.** Reuse static equilibria
  (`initial_equilibrium`) and developed wakes across a sweep instead of
  settling every case from rest.
- **Compile latency.** The first Chang step takes ≈50 s, mostly compilation;
  the examples are `include`d modules and are not precompiled. If short runs
  and tests matter, turn the case modules into packages with PrecompileTools
  workloads.

### WP7 — Long rotor wakes (class D, ≈3–6 weeks; decide after WP1–WP5)

*Why:* convection grows as `Nw²`. With the paper's 3-revolution wake on Chang
twin it dominates the step even after WP1 and WP3. Options, in order of
effort:

1. **Wake-length convergence.** The length is already a parameter
   (`propeller_revolutions`, `wing_chords`). Establish the shortest wake that
   keeps damping and frequency within tolerance (`dev/studies` workflow).
2. **Sub-cycled free wake.** Recompute the wake vertex velocities every m steps
   and convect with the stored velocities in between. Rotor free-wake codes
   commonly do this.
3. **Frozen or coarsened far wake.** Rows older than k revolutions convect at
   stored velocities, or are merged into coarser panels.
4. **Fast multipole summation.** [FastMultipole.jl](https://flow.byu.edu/FastMultipole.jl/dev)
   (BYU FLOW Lab, the authors of VortexLattice.jl) provides
   [vortex filament](https://flow.byu.edu/FastMultipole.jl/dev/vortex_filament)
   expansions with controllable error. Apply it to convection first, then to
   the wake parts of RHS and near field. Expect a gain from several thousand
   panels upward; WP0 measures the break-even. Risks: the regularized kernel
   near the expansion boundary, a new and possibly unregistered dependency,
   and determinism.

GPU direct summation is not proposed on this hardware: laptop GPUs run
double precision at a small fraction of single precision. Revisit on a
workstation GPU.

### WP8 — Structural side (only if WP0 shows it matters)

In the Pazy profile, the AeroBeams structural solves take 7% of a step, so
the structure is not the bottleneck for this case. Check the Chang AeroBeams
driver in WP0: its mechanical Newton builds finite-difference Jacobian columns
(`coupled_mechanical_arrays!`, `CoupledSolver.jl:253`).

The open October items still apply: a preassembled sparse Jacobian pattern,
a fuller Newton restore inventory, and typed strip-aerodynamics AD. Reducing
coupling iterations (WP5) is the largest structural saving available, since
each iteration is one Newton solve.

## 5. Order and expected cumulative effect

Estimates per step on the loaded machine, relative to today's single-thread
run, built from the measured shares in Section 2 and the expected gains
above. Assumed: 2.5× on summation for the kernel rewrite; 5 → 2.5 trials for
Chang; 9.4 → 4 trials and 8.4 → 3 Newton solves for Pazy. Pazy is kept on one
thread per process, with its cores used by parallel sweeps. These are not
measurements; WP0 replaces them.

| Step | Work | Class | Chang twin, s/step | Pazy, s/step |
|:--|:--|:--|--:|--:|
| 0 | Today, 1 thread | — | ≈22 (1×) | 0.87 (1×) |
| 1 | WP1: 6 threads (Chang); 1 BLAS thread (Pazy) | A | 6.3 (3.6×) | ≈0.79 (1.1×) |
| 2 | WP2 + WP4: threading quality, block LU, copies | A/B | ≈5.9 (3.8×) | ≈0.79 |
| 3 | WP3 kernel rewrite | B | ≈2.9 (≈8×) | ≈0.40 (≈2.2×) |
| 4 | WP5 coupling acceleration | C | ≈1.8 (≈12×) | ≈0.18 (≈5×) |
| 5 | WP6 sweeps in k processes | A | — | ×k per study |
| 6 | WP7 long wakes | D | changes the `Nw²` scaling | — |

In wall-clock terms, on this machine:

- **Chang:** a 5 s run takes ≈58 h on 1 thread today and ≈16 h on 6 threads.
  After steps 1–4 it would take ≈4–5 h.
- **Pazy:** a 40 s branch takes ≈20 h today and would take ≈4 h after steps
  1–4. With branches running in parallel processes, a whole sweep would take
  about as long as its slowest branch.

On an idle machine every figure is lower. On Pazy, WP5 gives more than WP3,
so if Pazy is the priority, do WP5 before WP3.

## 6. Decisions needed

1. **Priority case:** Pazy sweeps (small mesh, many long runs) or rotor cases
   (large wakes)? This sets the order of WP3/WP5 against WP6/WP7.
2. **Class B acceptance:** accept roundoff-level changes and one regeneration
   of reference data for the kernel rewrite (WP3) and block LU (WP4)?
3. **Class C acceptance:** should the coupling accelerator become the default
   after validation, or stay opt-in? Should the ≥2-iteration load-residual
   rule stay?
4. **Class D:** which approximations are acceptable for rotor wakes, and is a
   new dependency (FastMultipole.jl) acceptable?

## 7. Reproduction

From the repository root, on an idle machine:

```powershell
julia --threads=6 --project=lib/WingPropellerUVLM docs/history/uvlm_speedup_2026-12-15/measure_uvlm_stages.jl false 76
julia --threads=1 --project=lib/WingPropellerUVLM/examples docs/history/uvlm_speedup_2026-12-15/measure_pazy_split.jl 0.05
```

The first script runs 76 coupled steps to develop the wake, then times each
stage serial and threaded within the same process. The second warms up, then
profiles a short strongly coupled Pazy run and writes `pazy_profile_flat.txt`
next to itself.
