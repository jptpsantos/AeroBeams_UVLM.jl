# Pazy study checks

From the repository root, with the shared `lib/WingPropellerUVLM/examples`
environment instantiated under Julia 1.13 or newer:

```powershell
julia +1.13 --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/test/runtests.jl
julia +1.13 --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/test/runtests.jl --full
```

The default suite checks stability statistics, flutter-sweep routing,
spectrograms, LCO output routing, bifurcation analysis and plots, including a
small coupled bifurcation smoke test. `--full` also runs the static-solver
acceleration and spanwise cn_alpha checks, the independent and continuous LCO
sweeps, and the LCO diagnostics. These are implementation checks, not flutter
convergence studies.

The checks of the case itself (coordinate and load transfer, virtual work,
Newton load updates, model options, linear analysis, animation paths) are in
`examples/pazy_aerobeams_coupled/test/`.

Every test file can also run directly. Optional switches:

- `test_pazy_stepped_bifurcation.jl --physical`: stepped physical continuation.
- `test_pazy_bifurcation.jl --parallel`: distributed sweep consistency.
- `test_pazy_stability_sweep.jl --plots`: stability plot smoke check.
- `test_static_acceleration.jl`: Anderson mixing, wake reuse, geometry cap and warm starts of the
  static solver and of the static sweep reach the same equilibria as the original fixed-relaxation
  algorithm with fewer UVLM steps. Included in `--full`.
- `test_static_spanwise_cn_alpha.jl --plots`: constant-incidence equilibrium,
  local-angle cn/alpha ratios, load conservation, optional derivative modes and convergence gates,
  with an optional plot smoke check. Included in `--full`.
- `--keep-output` (bifurcation, bifurcation plots, continuous LCO): keep the
  generated figures in the system temporary folder and print their location.

The physical, parallel and plotting switches are opt-in even with `--full`; they can also be passed
to `runtests.jl`. Each script runs in a separate module within that process.
Shared moving-block damping tests live in the package's `test/` directory and
are covered by its study suite, rather than being duplicated here.
