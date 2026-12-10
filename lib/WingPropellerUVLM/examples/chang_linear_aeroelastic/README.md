# Chang linear aeroelastic example

This example couples the Chang linear wing--propeller structural model to the
free-wake UVLM solver. The source is arranged so the normal workflow starts
from two files: edit `chang_case.jl`, then run `run_chang_linear_aeroelastic.jl`.

## Isolated-wing variant

Edit **`chang_isolated_wing_case.jl`** and run:

```powershell
julia --threads=auto lib/WingPropellerUVLM/examples/chang_linear_aeroelastic/run_chang_isolated_wing.jl
```

This separate case removes all propeller/pylon mass, stiffness, gyroscopic
terms, pitch/yaw DOFs, blade surfaces, and propeller wakes. It retains the
Chang wing's tabulated structural properties and the same UVLM/load-transfer
model. Setting `interaction_on = false` in the original case only isolates
aerodynamic groups and still retains the installed propellers structurally.

The new case inherits shared numerical defaults from `chang_case.jl` and
provides separate editable wing, flow, excitation, and output settings.
`simulation.time_step_s` sets the time step directly, independently of RPM;
`CHANG_TIME_STEP_S` overrides it. The final time is the last whole step at or
before `end_time_s`, as in the original solver.

The smooth moment pulse acts on the nearest free wing node to
`excitation.wing_impulse_eta` (default: tip), using structural DOF 4 for torsion,
5 for out-of-plane bending, or 6 for in-plane bending. Its magnitude is in N m.
Trim start and averaging duration are specified in seconds through
`impulse_start_s` and `trim_average_duration_s`
(`CHANG_IMPULSE_START_S` / `CHANG_TRIM_AVERAGE_DURATION_S`). The wing is held at
zero perturbation while its aerodynamic baseline develops; later loads have
that mean subtracted. This is a perturbation response about the reference
wing, without a separate deflected static-trim solve.

CSV history, summary, and the two-panel tip-displacement/twist plot go to
`output/isolated_wing/`. Existing `CHANG_*` overrides, both time integrators,
both coupling schemes, wing image symmetry, and optional wake animation
remain available. Run `validation/verify_chang_isolated_wing.jl` with
`--project=lib/WingPropellerUVLM` for the reduced wing-only checks.

## Plot saved CSV histories as PDF

Run the standalone plotting script from the repository root; it reads saved
histories without rerunning the simulation:

```powershell
julia --project=. lib/WingPropellerUVLM/examples/chang_linear_aeroelastic/plot_time_histories_csv.jl [input.csv] [output.pdf]
```

The bracketed arguments are optional placeholders. With no arguments, the
editable `INPUT_CSV` selects the isolated-wing V50 history. `OUTPUT_PDF = nothing`
saves a PDF beside the effective input CSV, using the same basename; set it to
a path or supply the second argument to choose another destination.

The defaults follow the plotting properties in `src/chang_plotting.jl`.
`PANELS = :auto` detects complete `propeller_N_pitch_deg` and
`propeller_N_yaw_deg` column pairs and chooses the original system layout:

| CSV system | Panels |
|:--|:--|
| Bare wing | Tip displacement and twist |
| One propeller | Tip displacement, twist, propeller pitch, and yaw |
| Two propellers | Pitch and yaw for each propeller |

Edit the following settings in the plotting script:

| Setting | What to adjust |
|:--|:--|
| `WING_PANELS` | Wing CSV columns, scales, offsets, labels, and individual plot settings |
| `BARE_WING_OPTIONS` | Extra top/right margins for automatic bare-wing plots |
| `SINGLE_PROPELLER_WING_OPTIONS` | Reference wing limits for one propeller: displacement +/-0.3% with 0.1% ticks, twist +/-0.2 degrees |
| `PROPELLER_PANEL_OPTIONS` | Pitch/yaw limits, initially +/-7.5 degrees |
| `PROPELLER_ETA` | Attachment positions from the saved case, for two-propeller span ordering |
| `TIME_COLUMN`, `TIME_SCALE`, `TIME_OFFSET` | Time column and conversion |
| `TIME_LIMIT_S` | `nothing` for the full recorded interval; `5.0` for the original `(0, 5)` second window |
| `AXES_OPTIONS` | Shared axes, fonts, lines, grids, legends, and margins |
| `FIGURE_OPTIONS`, `FIGURE_LAYOUT` | Figure styling and layout; `size = nothing` derives `(1000, 500 * number_of_panels)` |

The shared style uses black lines of width 6, tick font size 20, axis label
font size 24, and left/bottom/top/right margins of 22/12/5/5 mm. Automatic
bare-wing plots use top/right margins of 10/15 mm and automatic y limits.
The fixed wing-propeller limits can crop a response; set the corresponding
`ylims = :auto` and, where necessary, `yticks = :auto` in
`SINGLE_PROPELLER_WING_OPTIONS` or `PROPELLER_PANEL_OPTIONS` to show its full range.

For two propellers, `PROPELLER_ETA = nothing` keeps numbered labels such as
"Propeller 1" and "Propeller 2". Set it to `[eta_1, eta_2]`, corresponding to
the CSV's propellers in increasing numeric index order, to sort and label the
panels inboard then outboard. Attachment positions are not stored in these
CSV files, so the script does not infer them from the current case settings.

Set `PANELS = WING_PANELS` to plot only the wing, or supply an explicit vector
of panel entries for custom columns and layouts. Each panel's `options`
override `AXES_OPTIONS`. In automatic single-propeller mode,
`SINGLE_PROPELLER_WING_OPTIONS` additionally override the wing templates'
limits. The default displacement scale is `-100 / SPAN_M`, with `SPAN_M = 7.5`,
giving percent span with the Chang sign convention. To plot metres, set the
scale to `1.0`, update the label, and adjust the limits as needed. All CSV
columns ending in `_deg` are already in degrees; do not convert them again.

For repeated plotting in a Julia REPL, include the script and call its API:

```julia
include("lib/WingPropellerUVLM/examples/chang_linear_aeroelastic/plot_time_histories_csv.jl")
CSVTimeHistoryPlots.plot_time_histories("input.csv";
    output_path = "output.pdf",
    panels = :auto,  # Or CSVTimeHistoryPlots.WING_PANELS / a custom vector.
    propeller_eta = nothing,  # Or saved-case positions, e.g. [0.25, 0.75].
    figure_options = CSVTimeHistoryPlots.FIGURE_OPTIONS,
    axes_options = CSVTimeHistoryPlots.AXES_OPTIONS,
    layout = nothing,  # One panel per row, matching the detected system.
)
```

## Directory map

| Path | Purpose |
|:--|:--|
| `chang_case.jl` | Editable physical inputs, numerical controls, and output settings |
| `run_chang_linear_aeroelastic.jl` | Primary partitioned aeroelastic simulation |
| `src/` | Structural assembly, UVLM coupling/integration, trim, plotting, and output helpers |
| `studies/` | Trim and airspeed study entry points |
| `studies/convergence/` | Rigid-aerodynamic and gated aeroelastic convergence workflow |
| `validation/` | Focused structural, load-transfer, and damping checks |
| `output/` | Generated results; everything except `.gitignore` is ignored |

The [complete technical code walkthrough](TECHNICAL_CODE_WALKTHROUGH.md)
traces every active model-building, UVLM, load-transfer, integration, coupling,
wake, mutation, and output stage, including exact time levels and verification
findings.

The [library and coupling guide](../../../../docs/src/wing-propeller-uvlm-library-guide.md)
documents the coordinate systems, accepted-state UVLM transaction, structural
load transfer, and partitioned coupling in detail.

## How to read the main script

The runner loads one complete `config`, calls `solve!(create_ChangProblem(config))`, and exposes
`chang_run` and `results` for inspection. All case settings, environment
overrides, and automatic values are resolved before model construction.

| Object | Contents |
|:--|:--|
| `chang_run.config` | Active geometry, flow, finite-core, wake, excitation, integration, coupling, output, and structural settings |
| `chang_run.model` | Configuration, derived parameters, structural matrices, and aerodynamic load model |
| `chang_run.workspace` | This run's mutable UVLM system, wake, geometry, and load buffers |
| `chang_run.solution` | Accepted structural histories and coupling diagnostics |
| `chang_run.results` | Extracted responses and output paths |

`src/ChangAeroelastic.jl` defines the example module and the build/solve/save
workflow. `src/chang_workspaces.jl` provides `build_chang_workspace(model)`,
which allocates fresh aerodynamic storage. The geometry and load-transfer
functions receive `model` and `workspace` explicitly. Loading the module
defines functions; it does not construct or run a case.

The structural integrator and coupling strategy are independent. The defaults
are `:newmark_beta` and one-exchange `:loose_explicit`; generalized-alpha and
`:implicit_predictor_corrector` coupling remain selectable. During implicit
subiterations the solver restores one beginning-of-step UVLM snapshot and
keeps the wake fixed, then advances the accepted wake exactly once. Numerical
integration remains in `src/chang_simulation.jl`. Tabulated Chang mass and
stiffness distributions remain reference data in
`src/chang_model_parameters.jl`.

Loose coupling evaluates one aerodynamic trial at target time `t[n+1]` and
the target propeller azimuth, but with the known structural state `U[n]`. That
load advances the selected structural integrator to `n+1`; there are no
aero-structural subiterations. Implicit coupling predicts an `n+1` structural
state, restores the same aerodynamic snapshot before every correction, and
accepts only a self-consistent state/load pair. In both modes wake convection,
wake shedding, and active-row advancement happen once per physical step.

### Use the API or run multiple cases

With the WingPropellerUVLM project active, load the module once and build each
case from fresh defaults:

```julia
include("lib/WingPropellerUVLM/examples/chang_linear_aeroelastic/src/ChangAeroelastic.jl")
using .ChangAeroelastic

defaults = chang_case_defaults()
defaults = merge(defaults, (
    simulation = merge(defaults.simulation, (; freestream_speed_mps = 80.0)),
    coupling = merge(defaults.coupling, (; state_tolerance = 1e-6)),
))
config = load_chang_configuration(defaults; env = Dict{String,String}())
problem = create_ChangProblem(config)
solve!(problem)   # problem.solution, problem.results
```

Omit `env` to apply the existing `CHANG_*` environment overrides. Resolve
settings again after changing inputs so automatic wake counts and impulse
timing use the new case. Environment changes after loading do not affect the
resolved configuration. Each run owns a copy of its settings and fresh
aerodynamic storage, so successive cases do not overwrite one another.

For an audit that only needs the model and geometry, use
`model = build_chang_model(config)` and
`workspace = build_chang_workspace(model)`. Then call, for example,
`update_aero_geometry_for_state!(model, workspace, state, time)`.
Treat model data as read-only after construction; build a new model when
changing the case. The primary runner reloads `chang_case.jl` on each
invocation, including when rerun in the same IDE session.

## Run the primary case

From the repository root:

```powershell
julia --threads=auto lib/WingPropellerUVLM/examples/chang_linear_aeroelastic/run_chang_linear_aeroelastic.jl
```

The default case uses a 30-by-10 wing grid, a 10-by-10 grid per propeller blade,
85 m/s, and the corrected Imperial near-field loads. It writes a CSV history,
a text summary, and (by default) a PNG under `output/`. Wake animation is off
by default because retained geometry and GIF files can be large.

With more than one Julia thread (`--threads=4` or `--threads=auto`) the wake
convection after each accepted step runs in parallel
(`src/chang_threaded_wake.jl`). Each wake vertex keeps the serial order of its
source contributions, so the results are bit-identical to `--threads=1`.
`test/chang_threaded_wake.jl` and `validation/benchmark_chang_threaded_wake.jl`
check this. The earlier separate fast runner (`run_chang_linear_aeroelastic_fast.jl`)
was folded into this path; its version is available at tag `pre-cleanup-2026-12-10`.

`export_chang_organized_history(chang_run)` optionally writes the one- or
two-propeller CSV/text layout under `<configured output directory>/multi_prop/`.
It uses plain file output and requires no CSV/DataFrames packages. The returned
`df` is a NamedTuple of column vectors, so access such as `df.time_s` remains
available; DataFrame-specific indexing requires an explicit conversion by the
caller.

For a quick path and coupling check:

```powershell
$env:CHANG_END_TIME_S = "0.001"
$env:CHANG_WING_SPAN_PANELS = "4"
$env:CHANG_WING_CHORD_PANELS = "2"
$env:CHANG_PROP_RADIAL_PANELS = "2"
$env:CHANG_PROP_CHORD_PANELS = "2"
$env:CHANG_PLOT_RESULTS = "false"
$env:CHANG_ANIMATE_WAKE = "false"
julia --threads=1 lib/WingPropellerUVLM/examples/chang_linear_aeroelastic/run_chang_linear_aeroelastic.jl
```

## Configuration

Edit the plain values in the numbered groups in `chang_case.jl`:

| Group | What to adjust |
|:--|:--|
| `wing` | Wing dimensions and mesh |
| `propeller` | Blade geometry, mesh, installation, RPM, and pitch offset |
| `simulation` | Air density, speed, flow angles, duration, azimuth step, interaction, and load models |
| `aerodynamic` | Fixed core radius or core factors, elastic axis, and modal load arm |
| `wake` | Retained wake row counts |
| `excitation` | Trim revolutions, averaging window, and pitch impulse |
| `integration` | Structural integrator, Newmark/generalized-alpha parameters, and stop limits |
| `coupling` | Iteration limit, convergence tolerances, and relaxation |
| `output` | Directory, filename label, plots, and animation |
| `structural` | Damping, pylon properties, and rotor mass/inertia inputs |

The file returns these groups through `chang_case_defaults()`. The runner uses
`load_chang_configuration()` to turn them into the complete active `config`.

The `wing.symmetric` setting controls wing image symmetry:

```julia
symmetric = true,  # Inside the wing tuple: false disables wing image symmetry.
```

The main solver reads this setting.
The independent convergence workflow defines `physical.wing_symmetric` in
`studies/convergence/chang_convergence_aerodynamic.jl`; its aeroelastic stage
inherits the saved aerodynamic setting.
`CHANG_WING_SYMMETRIC=true/false` overrides it for the main solver; the
fixed-radius study reads the case file and passes the setting to its children.
The separate factor-based aerodynamic scripts use `CHANG_AERO_WING_SYMMETRIC`
(default false), and their gated aeroelastic stage inherits it from metadata.

The mesh remains on the modelled side, from y=0 to the specified span.
`mirror_wing=false` creates no additional grid. When symmetry is enabled,
Biot–Savart evaluations add wing and wing-wake images across the X-Z plane:
`(x,y,z) -> (x,-y,z)`, with reversed vortex-edge traversal and the same
circulation and core radius. Images have no independent circulation unknowns
or structural DOFs. Propeller blade symmetry is always false; all physical
blades are explicitly discretized. Wing images can influence propellers
when aerodynamic interaction is enabled.

The Imperial nodal load transfer acts on the explicitly modelled wing; it
does not double structural loads. Generic `body_forces` postprocessing does
include image force/moment totals for symmetric surfaces, so use a consistent
reference area when interpreting those coefficients. A wing-only image is
not a fully symmetric wing–propeller configuration: an unmirrored propeller,
sideslip, or asymmetric excitation can break symmetry of the complete flow.

The `aerodynamic.core_radius_m` setting selects a fixed radius in metres:

```julia
core_radius_m = 1e-3,  # 1 mm, shared by the wing, blades, and shed wakes.
```

This radius remains fixed during mesh refinement, deformation, and wake
convection. It takes precedence over `segment_core_factor` and
`chord_core_factor`. Set `core_radius_m = nothing` to restore
`max(segment_core_factor * ds, chord_core_factor * c)`. A fixed radius must
be finite and positive; in factor mode, at least one factor must be positive.
The 1 mm setting is a numerical trial, not a calibrated Chang vortex radius.
It does not change where the solver enables finite-core induction.

The windmilling and powered trim scripts inherit this setting. Override it
with `CHANG_TRIM_CORE_RADIUS_M` (a radius or `nothing`) if needed. The existing
factor-based convergence studies explicitly select `nothing` so their core
factors remain effective. The separate speed sweep also retains its factor
defaults; use `CHANG_SWEEP_CORE_RADIUS_M` to give that study a fixed radius.

Restart Julia once after updating the source. Subsequent edits to
`core_radius_m` in `chang_case.jl` are picked up when rerunning the main script.

Environment parsing, automatic values, and input checks live in
`src/chang_configuration.jl`. Automated studies can override the visible
defaults through the existing environment variables; a set environment value
takes precedence over the corresponding setting in the file:

| Variable | Case default | Meaning |
|:--|--:|:--|
| `CHANG_WING_SPAN_PANELS` | `30` | Wing spanwise panels and beam elements |
| `CHANG_WING_CHORD_PANELS` | `10` | Wing chordwise panels |
| `CHANG_PROP_RADIAL_PANELS` | `10` | Radial panels per blade |
| `CHANG_PROP_CHORD_PANELS` | `10` | Chordwise panels per blade |
| `CHANG_ROTATION_RPM` | `1217.6962` | RPM at the trim reference speed |
| `CHANG_TRIM_SPEED_MPS` | `65` | RPM reference speed |
| `CHANG_SPEED_MPS` | `85` | Aeroelastic flow speed |
| `CHANG_AOA_DEG` | `3` | Angle of attack |
| `CHANG_AZIMUTH_STEP_DEG` | `5` | Rotor increment and aerodynamic time step |
| `CHANG_END_TIME_S` | `3` | Requested duration |
| `CHANG_INTERACTION` | `false` | Wing--propeller aerodynamic interaction |
| `CHANG_NEAR_FIELD_FORCE_MODEL` | `imperial` | `imperial` or `legacy_imperial_segments` |
| `CHANG_PROP_MOMENT_PROJECTION` | `exact_virtual_work` | Exact or fixed-axis modal projection |
| `CHANG_TIME_INTEGRATOR` | `newmark_beta` | `newmark_beta` or `generalized_alpha` |
| `CHANG_NEWMARK_ALPHA` | `0.05` | Newmark damping parameter (`gamma=0.5+alpha`) |
| `CHANG_COUPLING_SCHEME` | `loose_explicit` | One exchange or `implicit_predictor_corrector` iterations |
| `CHANG_COUPLING_VERBOSE` | `false` | Print residuals for every implicit subiteration |
| `CHANG_CORE_RADIUS_M` | See `chang_case.jl` | Fixed radius in metres; `nothing` selects core factors |
| `CHANG_PLOT_RESULTS` | `true` | Write/display the response PNG |
| `CHANG_ANIMATE_WAKE` | `false` | Record accepted states and write a GIF |
| `CHANG_OUTPUT_DIR` | `output/` | Result directory |

For example, set `interaction_on = true` in `simulation` to include
aerodynamic influence between the wing and propellers (and between separate
propellers). With `false`, those groups are aerodynamically isolated, while
blades within each propeller still interact. Structural wing–propeller
coupling remains active in both cases. If `CHANG_INTERACTION` is set in the
environment, it takes precedence over this file setting.

For example, the following edits can all be made in `chang_case.jl`:

```julia
# Inside the corresponding group:
core_radius_m = 0.002,                 # aerodynamic: fixed 2 mm radius
maximum_rows_wing = 120,                # wake
maximum_rows_propeller = 144,           # wake
time_integrator = :newmark_beta,         # integration
newmark_alpha = 0.05,                    # integration
rho_inf = 0.8,                          # integration
scheme = :implicit_predictor_corrector,  # coupling
state_tolerance = 1.0e-6,               # coupling
maximum_iterations = 20,                # coupling
```

`maximum_rows_wing = nothing` retains automatic sizing: the configured
`wing_rows_per_chord_panel` times the **active** wing chordwise panel count,
including mesh overrides. Set an integer to choose the row count explicitly.
Wake length is controlled by retained age (approximately row count times time
step); its spatial extent evolves with convection. Changing the azimuth step
also changes retained wake age at a fixed row count.

`impulse_start_s = nothing` starts the pulse after `trim_revolutions` at the
active rotor speed. Set a time in seconds for an explicit start. Output
`label = nothing` derives the filename label from the selected force model.

Existing numerical overrides such as `CHANG_FCORE_SEGMENT_FACTOR`,
`CHANG_WAKE_ROWS_WING`, `CHANG_TIME_INTEGRATOR`, `CHANG_GA_RHO_INF`,
`CHANG_COUPLING_SCHEME`, and `CHANG_COUPLING_TOL_U` take precedence over file
settings. Independent trim/convergence study grids and validation-specific
inputs remain in their study scripts; the groups above configure the primary
aeroelastic runner.

## Studies

| Task | Entry point |
|:--|:--|
| Zero-torque windmilling trim | `studies/run_chang_windmilling_trim.jl` |
| Powered thrust trim | `studies/run_chang_thrusting_trim.jl` |
| Airspeed stability sweep | `studies/run_chang_speed_sweep.jl` |
| UVLM and damping convergence | [`studies/convergence/README.md`](studies/convergence/README.md) |

For example:

```powershell
julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/examples/chang_linear_aeroelastic/studies/run_chang_windmilling_trim.jl
```

The independent convergence workflow uses two entry files under
`studies/convergence/`: `chang_convergence_aerodynamic.jl` defines its own
inputs and checks CT/CQ; `chang_convergence_aeroelastic.jl` reads its verified
selection and checks damping. Neither reads `chang_case.jl`. The older
convergence scripts and notes (`studies/convergence/archive/`) were removed;
they remain available in git at tag `pre-cleanup-2026-12-10`.

## Validation

Run `validation/verify_chang_context.jl` to check configuration isolation,
automatic settings, and interleaved aerodynamic trials with different models
in one Julia session.

Run `validation/verify_chang_solver_combinations.jl` for reduced end-to-end
checks of all four integrator/coupling combinations, one wake-row commit per
accepted physical step, finite histories, implicit subiterations, and a
coarse/half-step loose-versus-implicit history diagnostic. The latter is not a
damping or formal time-convergence study because changing azimuth step also
changes wake and trim sampling.

Run the structural modal and matrix checks with:

```powershell
julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/examples/chang_linear_aeroelastic/validation/verify_chang_structural_model.jl
```

Wing moments use the instantaneous axes of the implemented Euler rotation
order. Propeller wrenches use the interpolated attachment angles before their
generalized moments are distributed to wing nodes. `CHANG_PROP_MOMENT_PROJECTION`
selects only the propeller pitch/yaw modal projection.

`validation/audit_chang_virtual_work.jl` asserts work-conjugate load transfer for
all wing coordinates at the reference, uniformly rotated, and nonuniformly
deformed states. It also checks all propeller modal coordinates when their
projection is `exact_virtual_work`. The extended
`validation/investigate_chang_wing_moment_transfer.jl` checks eleven deformation
scenarios at three finite-difference step sizes; the
[moment-transfer review](validation/WING_MOMENT_TRANSFER_REVIEW.md) gives the
derivation. `validation/conservative_lumped_modal/` retains the evidence for
the spatial-inertia remap used by the production model.

The wing DOF `theta_chord` is the physical right-hand rotation about the chord
axis. With `w` pointing down this gives `dw/dy = -theta_chord`. Before 2026-12-09
the beam element used `+dw/dy`, which bent the wing the wrong way under moments
about the chord axis such as the shaft torque. [THETA_CHORD_SIGN_FIX.md](THETA_CHORD_SIGN_FIX.md)
documents the fix, the legacy copies, and a before/after comparison
(`validation/compare_theta_chord_fix.jl`).

`VALIDATION_PASSED=true` means a requested time march completed with finite
states and converged partitioned steps. It is a runtime integrity check, not by
itself proof of grid convergence or agreement with a flutter boundary.
