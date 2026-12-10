# Xu and Bohnisch wing-propeller cases (wing_propeller_aeroelastic), on a small mesh.
# Run from the repository root:
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/test/regression/xu_bohnisch.jl [--generate]

include(joinpath(@__DIR__,"regression_data.jl"))
include(joinpath(@__DIR__,"..","..","examples","wing_propeller_aeroelastic","run_case.jl"))

# Small mesh and wake; the response is the transient of the aerodynamic loads from rest
function small_wing_propeller_configuration(configuration)
    defaults = wing_propeller_case_defaults()
    return merge(defaults,(;
        configuration,
        wing=merge(defaults.wing,(; structural_elements=10,spanwise_panels=10,chordwise_panels=3)),
        propeller=merge(defaults.propeller,(; radial_panels=3,chordwise_panels=2)),
        simulation=merge(defaults.simulation,(; end_time_s=0.015)),
        wake=merge(defaults.wake,(; maximum_rows_wing=10,maximum_rows_propeller=10))))
end

for configuration in (:xu,:bohnisch)
    caseRun = run_wing_propeller_case(small_wing_propeller_configuration(configuration))
    check_regression_data(string(configuration),(
        "time" => caseRun.time,
        "displacement" => caseRun.results.displacement_history,
        "velocity" => caseRun.results.velocity_history))
end
