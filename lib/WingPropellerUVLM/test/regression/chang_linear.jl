# Chang linear wing-propeller case, single and twin propeller, on a small mesh.
# Run from the repository root:
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/test/regression/chang_linear.jl [--generate]

include(joinpath(@__DIR__,"regression_data.jl"))
include(joinpath(@__DIR__,"..","..","examples","chang_linear_aeroelastic","src","ChangAeroelastic.jl"))
using .ChangAeroelastic

# Small mesh, short wake, and a pitch impulse after a quarter-revolution trim average
function small_chang_configuration(attachmentEta)
    defaults = chang_case_defaults()
    twin = length(attachmentEta) == 2
    smallDefaults = merge(defaults,(;
        wing=merge(defaults.wing,(; spanwise_panels=6,chordwise_panels=2)),
        propeller=merge(defaults.propeller,(; radial_panels=3,chordwise_panels=2,attachment_eta=attachmentEta)),
        simulation=merge(defaults.simulation,(; end_time_s=0.04,impulse_propeller_indices=twin ? [2] : [1])),
        wake=merge(defaults.wake,(; maximum_rows_wing=10,maximum_rows_propeller=10)),
        excitation=merge(defaults.excitation,(; trim_revolutions=0.25,trim_average_revolutions=0.25,impulse_start_s=0.015,impulse_duration_s=0.01)),
        output=merge(defaults.output,(; directory=mktempdir(),label="regression",plot_results=false,animate_wake=false))))
    return load_chang_configuration(smallDefaults; env=Dict{String,String}())
end

# Accepted displacement states (one row per time step) and coupling iterations
function chang_outputs(attachmentEta)
    changRun = solve!(create_ChangProblem(small_chang_configuration(attachmentEta)))
    solution = changRun.solution
    accepted = filter(i -> isassigned(solution.displacement_history,i),eachindex(solution.displacement_history))
    return ("displacement" => solution.displacement_history[accepted],
        "coupling_iterations" => solution.coupling_iterations)
end

check_regression_data("chang_linear_single",chang_outputs([0.83]))
check_regression_data("chang_linear_twin",chang_outputs([0.42,0.83]))
