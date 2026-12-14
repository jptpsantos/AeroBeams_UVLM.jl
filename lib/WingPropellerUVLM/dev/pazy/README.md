# Pazy wing studies

Studies, sweeps, plots and audits built on the Pazy AeroBeams + UVLM case in
[`examples/pazy_aerobeams_coupled`](../../examples/pazy_aerobeams_coupled/README.md).
They are not part of the package tests. Run them from the repository root in the
examples environment, for example:

```powershell
julia +1.13 -t 8 --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/run_pazy_flutter_sweep.jl
```

Results are written to `dev/pazy/output/` (not tracked by git).

| Study | Entry scripts | Notes |
| --- | --- | --- |
| Static velocity/incidence/sweep, spanwise cn_alpha | `run_pazy_wing_uvlm_static_sweep.jl` | [STATIC_SPANWISE.md](STATIC_SPANWISE.md) |
| Steady pitch range against native AeroBeams (S0, S10, S20) | `run_pazy_s0_steady_pitch_range.jl`, `run_pazy_swept_steady_pitch_range.jl`, `validation/verify_pazy_steady_sources.jl` | below |
| Matching-airspeed sweeps | `run_pazy_s0_matching_airspeed_sweep.jl`, `run_pazy_s10_matching_airspeed_sweep.jl` | |
| Stability (damping) sweep and flutter boundaries | `run_pazy_stability_sweep.jl`, `plot_pazy_flutter_boundaries.jl` | [STABILITY_SWEEP.md](STABILITY_SWEEP.md) |
| Flutter sweeps | `run_pazy_flutter_sweep.jl`, `run_pazy_swept_flutter.jl`, `run_pazy_s0_continuous_flutter.jl` | [STABILITY_SWEEP.md](STABILITY_SWEEP.md) |
| Limit-cycle oscillations | `run_pazy_LCO*.jl`, `run_pazy_continuous_LCO.jl`, `plot_pazy_LCO*.jl`, `analyze_pazy_LCO_diagnostic.jl` | [README_LCO.md](README_LCO.md), [PAZY_LCO_SPECTROGRAM.md](PAZY_LCO_SPECTROGRAM.md), [PAZY_LCO_PAPER_REVIEW.md](PAZY_LCO_PAPER_REVIEW.md), [PAZY_DOWNSWEEP_AUDIT_2026-10-23.md](PAZY_DOWNSWEEP_AUDIT_2026-10-23.md) |
| Time-domain bifurcation | `run_pazy_bifurcation.jl`, `run_pazy_stepped_bifurcation.jl`, `plot_pazy_bifurcation*.jl` | [BIFURCATION.md](BIFURCATION.md), [STEPPED_BIFURCATION.md](STEPPED_BIFURCATION.md) |
| Aerodynamic model comparison | `run_aero_comparison.jl` | |
| Wake-interface core correction on a temporary copy of the UVLM source | `wake_interface/run_study.jl` (then `analyze.jl`, `analyze_stability.jl`) | |
| Failure and tangent audits | `audit_pazy_*.jl`, `replay_pazy_failure.jl`, `summarize_pazy_failure.jl` | [FAILURE_VERIFICATION_2026-09-27.md](FAILURE_VERIFICATION_2026-09-27.md), [COUPLING_VERIFICATION.md](COUPLING_VERIFICATION.md), [CODE_REVIEW.md](CODE_REVIEW.md) |

Their checks are in [`test/`](test/README.md):

```powershell
julia +1.13 --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/test/runtests.jl
julia +1.13 --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/test/runtests.jl --full
```

## Static velocity/incidence/sweep study with spanwise cn_alpha

Run `run_pazy_wing_uvlm_static_sweep.jl`. Edit `velocity_range`,
`angles_of_attack_deg` and `sweep_angles_deg` at its top. By default it holds
the prescribed incidence constant during each static solve and computes
`cn/alpha_local` on the deformed equilibrium wing, without perturbations. It saves
spanwise CSV data, plots and convergence diagnostics in
`dev/pazy/output/static_spanwise_cn_alpha/`, with a separate angle folder such as
`aoa3deg/` for each prescribed incidence. See [STATIC_SPANWISE.md](STATIC_SPANWISE.md)
for coefficient definitions, units, controls and validation.

## S0 steady pitch-range comparison

```powershell
julia +1.13 -t 8 --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/run_pazy_s0_steady_pitch_range.jl
```

The runner follows `dev/Pazy/S0/S0PitchRange.jl`: upright S0 at 3, 5, and 7 degrees,
with the refined structure, an explicit 16-element tip rod, gravity, and the
Test 1 balance mass of 10 g at 40 mm aft of the trailing edge. Speeds are
0.001 m/s and every integer speed from 1 to 60 m/s; the small positive speed
approximates the native script's zero-speed point because UVLM requires U > 0.
AeroBeams uses the current `create_Pazy` defaults: the `NACA0018Pazy` airfoil,
indicial aerodynamics, and `:VLM_tan_fixed` tip correction. UVLM uses a symmetric
4 x 15 panel grid and a 40-row free wake, with incidence imposed through the
freestream. OOP displacement is rotated into the native wind-tunnel frame.

`output/s0_steady_pitch_range/steady_pitch_range.csv` records both solvers'
wingtip response, UVLM convergence residuals, and elapsed time for each case.
The two-panel PNG and PDF use solid lines for native AeroBeams, dashed lines
for AeroBeams + UVLM, and diamonds for the repository wind-tunnel measurements.
Displacement data are from [Avin et al. (2022)][s0-avin]; twist data at 5 and
7 degrees are the estimates of [Riso and Cesnik (2023)][s0-riso] used by the
native script. `--plot-only` regenerates the figure. The existing `--beam-rod`
switch remains accepted and selects the same updated model.

The native correction interpolates
`test/referenceData/sweptPazy/tipLossFunction_VLM_tan_fixed.csv`.
Each benchmark verifies the applied factor at every wing-element midpoint.
Older `output/*_vlm_def/` and `output/s0_fig2_comparison/` folders retain historical
results. Use the numerical source verification below for current results.

## S10 and S20 steady pitch-range comparison

```powershell
julia +1.13 -t 8 --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/run_pazy_swept_steady_pitch_range.jl
```

The six-panel figure in `output/swept_steady_benchmark/` follows
`dev/Pazy/S10/S10SteadyPitchRange.jl` and `dev/Pazy/S20/S20SteadyPitchRange.jl`:
refined structures, explicit 16-element rods, TE tip masses, `NACA0018Pazy`,
`:VLM_tan_fixed`, and the 0.5-degree S20 pitch offset. Both solvers run at
0.001 m/s and every integer speed from 1 to 70 m/s, at root pitches of
0, 1, 3, 5, 7, and 10 degrees, matching the native development scripts.
The UVLM tip angle is the freestream incidence in the deformed tip chord-normal plane.

Displacement and strain markers, including uncertainties, come from each wing's
`static_results.jld2`, using tip column 3 and TE strain gauge 7. The model strain
uses refined element 12 and the 2.25 mm spar thickness, exactly as in `dev/Pazy`.
Tip AoA uses the `steady_tipaoa_aoa*.txt` digitized series selected by those scripts.
[S10 wind-tunnel data][s10-data] and [S20 wind-tunnel data][s20-data] document the
campaigns. `--plot-only` regenerates the figure from the paired results CSV.

Run the independent source verification after both benchmarks:

```powershell
julia +1.13 --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/validation/verify_pazy_steady_sources.jl
```

This executes the numerical sections of the actual `dev/Pazy` scripts,
substituting only the paired speed grids. It checks all native response values
and UVLM convergence flags, and writes source differences, source hashes, and
UVLM/native RMSE and maximum errors to `output/steady_source_comparison/`.
The source scripts and experimental files are left unchanged.

[s0-avin]: https://doi.org/10.2514/1.J060621
[s0-riso]: https://doi.org/10.2514/6.2023-0759
[s10-data]: https://zenodo.org/records/19114860
[s20-data]: https://zenodo.org/records/16354530
