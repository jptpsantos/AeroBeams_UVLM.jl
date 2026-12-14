# Chang parameter studies

These entry points reuse the case model in
`examples/chang_linear_aeroelastic/src` without changing its source. Each
writes generated data below `dev/chang_linear/output/`.

| Entry point | Purpose |
|:--|:--|
| `run_chang_windmilling_trim.jl` | Find the isolated-propeller zero-torque RPM |
| `run_chang_thrusting_trim.jl` | Find the RPM for a requested positive thrust |
| `run_chang_propeller_trims.jl` | Both trims and a comparison summary |
| `run_chang_speed_sweep.jl` | March consecutive airspeeds and stop at divergence/failure |
| `run_chang_twin_flutter_study.jl` | Twin-propeller time-step, core and speed stages |
| [`convergence/`](convergence/README.md) | Aerodynamic-first UVLM and gated damping convergence |

Run all files from the repository root with the local package project. For
example:

```powershell
julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/chang_linear/studies/run_chang_speed_sweep.jl
```

Each script sets its parameters at the top; a parameter left as `nothing`
takes the value of `chang_case.jl`. The scripts read no environment variables.
