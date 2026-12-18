# Studies of the wing–propeller aeroelastic cases

Studies built on [`examples/wing_propeller_aeroelastic`](../../examples/wing_propeller_aeroelastic)
(`run_case.jl`). Results go to `output/`, which git ignores.

## Finite-core study

`run_core_study.jl` measures how the vortex-core radius changes the
aerodynamic loads of a `run_case.jl` configuration, to choose `coreRadius`
(or the factor law) for the aeroelastic runs. Its parameters at the top mirror
those of `run_case.jl`: case, attachment, speed, symmetry, interaction and wake
length.

Each study case marches the configuration with the structure held undeformed
(`structural_load = :perturbation`, released after the end time), so only the
aerodynamic discretization changes between cases. The wing lift, the wing root
bending moment and each rotor's force, torque, CT and CQ are read at every
accepted step from the same imperial nodal forces that load the structure.
They are averaged over the last `averagedRevolutions`, and the change between
the last two revolutions checks that the loads are periodic.

The default families vary each fixed core from 0.25% to 4% of the blade chord
(0.49 to 7.9 mm; `run_case.jl` uses 1%):

| Family | Changed from the reference mesh (wing 10 chordwise, blades 10×10, 5°) |
|---|---|
| Reference | core only |
| Blade chordwise mesh | 5 and 15 chordwise blade panels |
| Time step | 2.5° azimuth step (half the shed wake row length) |
| Factor law | radius = factor × spanwise/radial edge length, per surface |

A core is acceptable where the loads of interest change little with the core
and also with the mesh and time step at that core. A core comparable to the
blade panel chord or to the first shed wake row (about 0.1·V·Δt behind the
trailing edge) smooths the surface's own near wake and changes the loads.

From the repository root:

```powershell
julia -t 8 --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/wing_propeller_aeroelastic/run_core_study.jl
julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/wing_propeller_aeroelastic/plot_core_study.jl
```

Cases already in `core_study_summary.csv` are skipped, so an interrupted study
resumes. Each case also saves its load history under `histories/`. Results
depend on `interaction`: the Chang case file leaves it off; set
`interaction = true` for a separate study of the coupled loads.

## Whirl-flutter verification plan

[`WHIRL_FLUTTER_ANALYSIS_PLAN.md`](WHIRL_FLUTTER_ANALYSIS_PLAN.md) compares the
identified whirl-mode damping of the saved Chang twin-propeller histories with
Chang's flutter speeds. It sets out the verification phases (reference,
structure, propeller aerodynamics, solver numerics, physical assumptions,
final sweep), each with the parameters still to be decided and an exit
criterion.

## Whirl damping method study

[`WHIRL_DAMPING_METHOD_STUDY.md`](WHIRL_DAMPING_METHOD_STUDY.md) asks how the two
flutter points of an eigenvalue analysis (inboard- and outboard-dominated whirl
modes) are obtained from time histories, and which damping method to use. The
reference is the eigenvalue model of the Chang wing in `main_vgf_chang.jl`
(outside this repository; its folder is set at the top of the script). The
scripts run its exact free responses through moving block and ERA:

```
julia +release lib/WingPropellerUVLM/dev/wing_propeller_aeroelastic/eigen_vs_time_domain.jl
julia +release lib/WingPropellerUVLM/dev/wing_propeller_aeroelastic/plot_eigen_vs_time_domain.jl
```

They use the global Julia 1.11 environment, which has the model's packages. The
first script takes about 20 minutes, most of it in the eigenvalue tracking.
They read the original model files, without the four corrections of the port in
[`../chang_eigenvalue`](../chang_eigenvalue/README.md); the comparison of the
damping methods does not depend on them.
[`WhirlIdentification.jl`](WhirlIdentification.jl) holds the moving-block
validity check and ERA used on the UVLM histories. The other study scripts are:
- [`damping_method_study.jl`](damping_method_study.jl), a two-pylon whirl model;
- [`whirl_mode_eigenanalysis.jl`](whirl_mode_eigenanalysis.jl), in-vacuo whirl
  modes of the `run_case` structure.
