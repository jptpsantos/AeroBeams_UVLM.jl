# Xu and Bohnisch wing-propeller cases (wing_propeller_aeroelastic), on a small mesh.
# Run from the repository root:
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/test/regression/xu_bohnisch.jl [--generate]

include(joinpath(@__DIR__,"regression_data.jl"))
include(joinpath(@__DIR__,"..","..","examples","wing_propeller_aeroelastic","src","WingPropellerAeroelastic.jl"))
using .WingPropellerAeroelastic

# Small mesh and wake, loose explicit coupling; the response is the transient of the aerodynamic loads from rest
# 10 wake rows: 0.13 revolutions at 5 deg, and the wing chords given for each case
function small_case_parameters(parameters,wing_chords)
    return merge(parameters,(;
        wing=merge(parameters.wing,(; structural_elements=10,spanwise_panels=10,chordwise_panels=3)),
        propeller=merge(parameters.propeller,(; radial_panels=3,chordwise_panels=2)),
        simulation=merge(parameters.simulation,(; end_time_s=0.015)),
        aerodynamic=merge(parameters.aerodynamic,(; core_radius_m=nothing,segment_core_factor=0.05,chord_core_factor=0.02)),
        wake=(; wing_chords,propeller_revolutions=0.13)))
end

xu = small_case_parameters(xu_case_defaults(),0.4)
# Bohnisch at the fixed blade pitch beta75 = 40 deg
bohnisch = small_case_parameters(bohnisch_case_defaults(),0.33)
bohnisch = merge(bohnisch,(; propeller=merge(bohnisch.propeller,(; trim_condition=nothing,beta75_deg=40.0))))

for (name,parameters,create_case) in (("xu",xu,create_Xu),("bohnisch",bohnisch,create_Bohnisch))
    problem = solve!(create_WingPropellerProblem(create_case(parameters),parameters))
    check_regression_data(name,(
        "time" => problem.time,
        "displacement" => problem.results.displacement_history,
        "velocity" => problem.results.velocity_history))
end
