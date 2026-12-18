# Code style and layout

WingPropellerUVLM follows the structure and notation of the AeroBeams code in
this repository. The AeroBeams sources `src/Beam.jl`, `src/Model.jl`,
`src/Element.jl`, `src/Core.jl` and `src/SystemSolver.jl` are the reference;
they are not edited from here.

## Layout

| Folder | Contents | Rule |
|:--|:--|:--|
| `src` | The package: UVLM backend, wing–propeller geometry and kinematics, structural integrators | Public objects are built by `create_*` constructors and run by `solve!` |
| `examples/<case>` | One folder per case: a case file with the reference values, run scripts, the case's own `src` and `validation` | A case never includes anything from `dev` |
| `test` | Package tests and the example tests, laid out as in AeroBeams | See [Tests](#tests) |
| `dev/<case>` | Studies, sweeps, investigations and their notes, built on the cases | May include the cases; produces nothing a case needs |
| `dev/studies` | The `WingPropellerUVLMStudies` package (convergence workflow), with its own environment | Run with `--project=lib/WingPropellerUVLM/dev/studies` |

Code shared by a case and the studies goes in `examples` (for example
`examples/MovingBlockDamping.jl`), not in `dev`.

Generated results go in an `output` folder of the case or study that writes
them (`dev/studies` writes into `dev/chang_linear/output`). Every `output`
folder under `lib/WingPropellerUVLM` is ignored by git.

## Run scripts

A run script is read from top to bottom like an AeroBeams example:

1. a header comment with what it runs, the `julia --project=...` command, and
   the units;
2. the parameters, grouped under short comments, one per line with its unit
   or allowed values in a trailing comment;
3. the settings: the case-file values with the given parameters merged in
   (`given_settings`, `override_settings`); a parameter left as `nothing`
   keeps the case-file value;
4. `create_*` of the problem, then `solve!`, then output and plots.

Scripts take no environment variables, command-line flags or `main()`
wrappers for their parameters, and do not call `Pkg.activate`: the
environment is chosen with `--project`. To change a run, edit the parameter
at the top.

Functions that a test or another script also needs go in their own file, and
the run script includes that file: a case `src` file (for example
`wing_propeller_aeroelastic/src/shaft_trim.jl`, run by `run_trim.jl`) or a
module file in `dev` (for example `dev/pazy/PazyLCOSweep.jl`, run by
`run_pazy_LCO.jl`). Tests include that file, not the run script. A few `dev`
files that define a study for its tests, such as
`chang_convergence_aeroelastic.jl`, keep their parameters at the top and run
only under `if abspath(PROGRAM_FILE) == @__FILE__`.

Two uses of `ARGS` remain, and neither sets a run parameter: test-suite
options (`--full`, `--keep-output`, `--plots`), and the arguments a study
passes to the worker process it starts (`run_chang_convergence_monitored.jl`,
`dev/pazy/wake_interface/run_study.jl`). `dev/studies/setup.jl` activates the
studies environment in order to install it. `run_chang_isolated_wing.jl` still
calls `Pkg.activate`; convert it when it is next edited.

Run-script parameters use `camelCase` without unit suffixes (`freestreamSpeed`,
`azimuthStep`); the unit is in the header or the comment. Case-file keys keep
their unit suffixes (`freestream_speed_mps`, `end_time_s`, `azimuth_step_deg`).
Inputs are SI with angles in degrees. The Pazy runner is the exception: its
parameters follow the keywords of AeroBeams' `create_Pazy` and are converted
at the parameter (`sweepAngle = deg2rad(10.0)`), as in the AeroBeams examples.
The wing wake length is given in mean chords and the propeller wake length in
rotor revolutions.

## Tests

Example tests follow AeroBeams:

- `test/examples/<category>/<Name>.jl` is a small, fast case script;
- `test/<category>Tests.jl` runs it with `include_example` and compares its
  outputs with `matches_test_data`;
- the reference data is in `test/newTestDataGenerators/<category>/<Name>/`.

Reference data is regenerated only after an intended change of results, with
`julia lib/WingPropellerUVLM/test/newTestDataGenerators/generateNewTestData.jl`,
and the change is stated in the commit. A reorganization, a rename or a
notation edit must leave every result unchanged.

Before committing, run from the repository root the suites that cover the
change (the same as CI):

```powershell
julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/test/runtests.jl
julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/test/runtests.jl
julia --project=lib/WingPropellerUVLM/dev/studies lib/WingPropellerUVLM/dev/studies/test/runtests.jl
julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/pazy_aerobeams_coupled/test/runtests.jl --full
julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/examples/nonlinear_wing_propeller/validation/runtests.jl
```

Start a fresh Julia process after changing source; a running session keeps
the methods it already loaded.

## Names and layout of code

| Item | Convention |
|:--|:--|
| Types/modules | `UpperCamelCase`, such as `UVLMDynamicProblem` |
| Functions | `snake_case`; constructors are `create_TypeName`, as in AeroBeams |
| Mutation | `!` on mutating functions |
| Descriptive variables | `camelCase`, such as `acceptedLoad`, `beamNodes`, `nodeIndex` |
| Main objects | Explicit `problem`, `model`, `workspace`, `aeroSolver`, `operatingPoint` |
| Constants | Uppercase names and mathematical constants |
| Layout | Four spaces, explicit loops, spaces around binary operators, compact comma-separated lists, `keyword=value` |

Keep code direct: no wrappers, configuration layers or dependencies added
only for uniformity. Prefer a local, readable correction. When changing
notation or organization, keep the numerical expressions, accumulation order,
tolerances, units and discretization unchanged.

## Mathematical notation

Mathematical definitions take priority over a mechanical naming rule:

| Notation | Meaning and constraint |
|:--|:--|
| `r`, `r_ref_A`, `r_spun_A` | Position vectors; the suffix identifies the stated basis/configuration |
| `u`, `udot`, `uddot` | Translational displacement and its time derivatives where those are the actual quantities |
| `p`, `pdot`, `pddot` | AeroBeams Wiener–Milenković rotation parameters and parameter derivatives; `pdot` is not automatically spatial angular velocity |
| `θ`, `ψ`, existing Euler-angle names | Actual Euler/modal angles; keep the implemented rotation order and signs |
| `q`, existing generalized-state names | Mixed structural coordinates; do not rename a mixed vector as a translational `u` or a rotation `p` |
| `F`, `M`, `V`, `Ω` | Forces, moments, velocities and angular velocities in their documented contexts |
| Structural `M`, `C`, `K` | Assembled linear mass/damping/stiffness matrices; distinct from a moment vector `M` |
| AeroBeams beam `S`, `I` | Sectional stiffness and inertia, passed through the AeroBeams definitions |
| `Γ`, `dΓdt` | Circulation and its time derivative |
| `_A`, `_b`, `_S`, `_U`, `_n`, `_np1`, `_n1`, `_n2` | Basis, time-level and node subscripts; keep them |

## Coordinate bases

The UVLM global basis is downstream/span/up. The linear Chang structural basis
is span/downstream/down. Pazy's AeroBeams basis uses its `A_TO_UVLM`
conversion. The nonlinear Chang adapter places its AeroBeams model in the UVLM
global basis and maps sectional directors separately. A UVLM `_A` suffix does
not identify AeroBeams basis A merely by sharing the letter.

Document every coordinate conversion at the interface where it happens, and
keep its signs, axes and physical definitions.

The notation pass of 10 November 2026 that introduced these names is recorded
in [docs/history/notation_2026-11-10](../../docs/history/notation_2026-11-10/NOTATION_VALIDATION.md).
