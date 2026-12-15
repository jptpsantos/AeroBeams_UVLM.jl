# Bare Chang wing: edit chang_isolated_wing_case.jl, or the impulse parameters
# below, then run this script.
if Base.active_project() != normpath(joinpath(@__DIR__,"..","..","Project.toml"))
    import Pkg
    Pkg.activate(normpath(joinpath(@__DIR__,"..","..")))
end

if !isdefined(@__MODULE__,:ChangAeroelastic) ||
   !isdefined(ChangAeroelastic,:load_chang_isolated_wing_configuration)
    include(joinpath(@__DIR__,"src","ChangAeroelastic.jl"))
end
using .ChangAeroelastic
using WingPropellerUVLM: override_settings

# Wing moment impulse (sin^2 pulse). A parameter left as nothing takes the
# value of chang_isolated_wing_case.jl. Time in seconds, moments in N m.
impulseMagnitude = nothing # Peak moment; 0 gives the unperturbed response.
impulseStart = nothing
impulseDuration = nothing
impulseEta = nothing # Loaded beam node: nearest free node to this span fraction, 1 = tip.
impulseDof = nothing # Moment component: 4 = torsion, 5 = bending, 6 = in-plane.

function run_chang_isolated_wing_example()
    settings = override_settings(ChangAeroelastic.chang_isolated_wing_case_defaults();
        excitation=(; impulse_magnitude_nm=impulseMagnitude,impulse_start_s=impulseStart,
            impulse_duration_s=impulseDuration,wing_impulse_eta=impulseEta,
            wing_impulse_dof=impulseDof))
    return solve!(create_ChangProblem(load_chang_isolated_wing_configuration(settings)))
end

# Also runs when included from the IDE; the case file is reread on every run.
chang_isolated_wing_run = run_chang_isolated_wing_example()
results = chang_isolated_wing_run.results
