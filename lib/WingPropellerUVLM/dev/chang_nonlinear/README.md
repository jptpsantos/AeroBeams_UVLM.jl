# Chang nonlinear studies

Studies and longer verification runs built on the nonlinear AeroBeams Chang
case in
[`examples/chang_aerobeams_coupled`](../../examples/chang_aerobeams_coupled/README.md).
The case itself (`chang_aerobeams_case.jl`, the run scripts, `src/` and the
focused tests run by its `validation/runtests.jl`) stays there; the scripts
here include its `src/` without changing it.

Run every script from the repository root in the examples environment:

```powershell
julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/chang_nonlinear/run_speed_sweep.jl
```

Each script sets its parameters at the top and starts from the values of
`chang_aerobeams_case.jl`. No script reads environment variables. Results go to
`dev/chang_nonlinear/output/`, which git ignores.

| Script | Purpose |
|:--|:--|
| `run_speed_sweep.jl` | Mean-trim and pulse runs at several airspeeds; perturbation growth rates |
| `run_short_test_reduced.jl` | Short 0.3 s reduced-pylon run with one propeller at 83% span, as the linear single-propeller case |
| `validation/compare_wing_modes.jl` | 8/16/32-element dry-wing modes against the Chang reference |
| `validation/run_verification_responses.jl` | Longer unloaded-start responses in both support formulations |
| `validation/check_gyroscopic_whirl.jl` | Gyroscopic coupling and dry whirl modes of the three supports (about 8 min; `reuseDryResponses` reuses saved responses) |

[`validation/verification_report.md`](validation/verification_report.md) is
the record of the completed verification; the `.log` files beside it are the
executed runs it cites.
