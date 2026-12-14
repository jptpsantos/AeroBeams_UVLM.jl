# Chang case checks

Reduced end-to-end checks of the case. Run each from the repository root with
`--project=lib/WingPropellerUVLM`.

| File | Check |
|:--|:--|
| `verify_chang_structural_model.jl` | Mass/stiffness integrity and published modal frequencies |
| `verify_chang_runner.jl` | Primary runner, configured export directory, and one-/two-propeller CSV ordering |
| `verify_chang_context.jl` | Configuration isolation, automatic settings, and interleaved trials in one session |
| `verify_chang_solver_combinations.jl` | All four integrator/coupling combinations on a reduced case |
| `verify_chang_isolated_wing.jl` | The isolated-wing variant |

The load-transfer audits, pylon frequency comparison, damping tools and the
inertia-remap evidence are in
[`dev/chang_linear/validation`](../../../dev/chang_linear/validation/README.md).
