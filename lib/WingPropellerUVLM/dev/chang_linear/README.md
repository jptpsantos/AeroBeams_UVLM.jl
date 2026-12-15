# Chang linear studies

Studies, investigations and plots built on the Chang linear aeroelastic case
in [`examples/chang_linear_aeroelastic`](../../examples/chang_linear_aeroelastic/README.md).
The case itself (`chang_case.jl`, the run scripts, `src/` and the case checks in
its `validation/`) stays there; the scripts here include its `src/` and do not
change it.

Run every script from the repository root with the package project, unless
the table says otherwise:

```powershell
julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/chang_linear/studies/run_chang_windmilling_trim.jl
```

Each script sets its parameters at the top. Where a parameter is `nothing`,
the value comes from `chang_case.jl`. No script reads environment variables.
Results go to `dev/chang_linear/output/`, which git ignores.

## Studies

| Task | Entry point |
|:--|:--|
| Zero-torque windmilling trim of the isolated propeller | `studies/run_chang_windmilling_trim.jl` |
| Powered trim to a target thrust (650 N) | `studies/run_chang_thrusting_trim.jl` |
| Both trims and a comparison summary | `studies/run_chang_propeller_trims.jl` |
| Airspeed stability sweep, stopping at divergence | `studies/run_chang_speed_sweep.jl` |
| Twin-propeller flutter study (time step, core, speed sweep) | `studies/run_chang_twin_flutter_study.jl` |
| UVLM and damping convergence | [`studies/convergence/README.md`](studies/convergence/README.md) |

The convergence entries run in the studies environment
(`--project=lib/WingPropellerUVLM/dev/studies`); see
[`studies/README.md`](studies/README.md) and the convergence README.

## Investigations and validation

| File | Check |
|:--|:--|
| `validation/compare_chang_pylon_frequencies.jl` | Chang RCAS pylon frequencies versus the rigid and assumed-mode pylons |
| `validation/audit_chang_virtual_work.jl` | All-coordinate virtual work of the load transfer |
| `validation/investigate_chang_wing_moment_transfer.jl` | Load map against geometry derivatives at three step sizes |
| `validation/compare_imperial_legacy_loads.jl` | Corrected and legacy Imperial load reconstruction |
| `validation/investigate_twin_propeller_order.jl` | Twin-propeller ordering audit |
| `validation/benchmark_chang_threaded_wake.jl` | Threaded wake commit: timing and exact equality with serial (`--threads=4`) |
| `validation/compare_theta_chord_fix.jl` | Response before and after the `theta_chord` sign fix |
| `validation/analyze_chang_damping.jl` | Exponential-envelope fit of a saved history |
| `validation/test_pitch_mode_identification.jl` | Pitch-mode identification of `pitch_phase_analysis.jl` |
| `validation/verify_independent_convergence.jl` | Smoke run of the two convergence entries |
| `validation/conservative_lumped_modal/` | Evidence and tests for the adopted inertia remap |

[`validation/README.md`](validation/README.md) describes them in more detail.

## Plots of saved histories

These read `output/multi_prop/single_propeller_history.txt` from the case
folder (written by `export_chang_organized_history`) unless `historyFile` at
the top of the script names another one.

| Script | Plot |
|:--|:--|
| `analyze_pitch_phase.jl` | Pitch amplitude and phase fits; the fits are in `pitch_phase_analysis.jl`, also used by the convergence study |
| `plot_pitch_amplitude_phase.jl`, `plot_pitch_amplitude_phase_history.jl` | Pitch amplitude and phase |
| `plot_hub_pitch_mode.jl` | Wing and hub pitch from a history with attachment twist |
| `plot_whirl_mode.jl` | Whirl-like mode of a single-propeller history |
| `export_attachment_twist_from_run.jl` | Attachment twist from a live run, checked against the saved history |
| `moving_block_2.jl` | Moving-block damping; `test/moving_block_damping.jl` checks the studies version against it |

## Notes

| File | Topic |
|:--|:--|
| [`CODE_REVIEW.md`](CODE_REVIEW.md) | Implementation review of 2026-11-10 |
| [`THETA_CHORD_SIGN_FIX.md`](THETA_CHORD_SIGN_FIX.md) | The 2026-12-09 `theta_chord` sign fix |
| [`validation/WING_MOMENT_TRANSFER_REVIEW.md`](validation/WING_MOMENT_TRANSFER_REVIEW.md) | Euler-axis projection of wing moments |
| [`validation/TWIN_PROPELLER_ORDER_REVIEW.md`](validation/TWIN_PROPELLER_ORDER_REVIEW.md) | Propeller ordering in twin runs |
