# Chang investigations and validation tools

These files are focused checks, not alternative production drivers. They
include `src/` of [the case](../../../examples/chang_linear_aeroelastic/README.md);
its own checks stay in its `validation/` folder.

| File | Check |
|:--|:--|
| `compare_chang_pylon_frequencies.jl` | Chang RCAS Tables 3/4/7 versus the retuned rigid and assumed-mode pylons; current defaults and a 30-element case at the published 6.25 m attachment |
| `audit_chang_virtual_work.jl` | All-coordinate virtual work at reference, uniform, and nonuniform wing rotations |
| `investigate_chang_wing_moment_transfer.jl` | Production load-map regression against geometry derivatives at three step sizes |
| `compare_imperial_legacy_loads.jl` | Corrected and retained legacy load reconstruction |
| `analyze_chang_damping.jl` | Simple exponential-envelope fit for a saved history |
| `investigate_twin_propeller_order.jl` | Read-only audit of propeller ordering in twin runs ([review](TWIN_PROPELLER_ORDER_REVIEW.md)) |
| `benchmark_chang_threaded_wake.jl` | Threaded wake commit: timing and exact equality with serial (`--threads=4`) |
| `compare_theta_chord_fix.jl` | Twin-propeller response before and after the `theta_chord` sign fix |
| `test_pitch_mode_identification.jl` | Pitch-mode identification of `../pitch_phase_analysis.jl` |
| `verify_independent_convergence.jl` | Smoke run of the two convergence entries |
| `conservative_lumped_modal/` | Evidence and regression tests for the adopted inertia remap |

The virtual-work, investigation, and load-comparison scripts run
or construct a case themselves. The damping tool, the twin-propeller audit and
the theta_chord comparison read the history files set at the top of each
script. See [the moment-transfer review](WING_MOMENT_TRANSFER_REVIEW.md)
for the Euler-axis projection and its validation.

Run the pylon frequency comparison from the repository root with the studies
environment, which provides plotting dependencies:

```powershell
julia --project=lib/WingPropellerUVLM/dev/studies lib/WingPropellerUVLM/dev/chang_linear/validation/compare_chang_pylon_frequencies.jl
```

Tables, full nonspinning spectra, model settings, and PNG/SVG comparisons are
written to `output/validation/chang_pylon_comparison/`. Missing pylon torsion and
higher pylon bending modes are marked as not retained; isolated-wing reference
frequencies are compared only to the bare-wing model.
