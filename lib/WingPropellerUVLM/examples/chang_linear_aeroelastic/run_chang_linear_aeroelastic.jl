# Chang wing–propeller aeroelastic response.
# Edit chang_case.jl for the case, numerical controls, and output.
# CHANG_* environment variables override those defaults when config is loaded.

import Pkg
let project = normpath(joinpath(@__DIR__,"..",".."))
    if Base.active_project() != joinpath(project,"Project.toml")
        Pkg.activate(project)
    end
end

if !isdefined(@__MODULE__,:ChangAeroelastic) ||
   !isdefined(ChangAeroelastic,:load_chang_configuration)
    include(joinpath(@__DIR__,"src","ChangAeroelastic.jl"))
end
using .ChangAeroelastic
using .ChangAeroelastic: export_chang_organized_history

function run_chang_example()
    config = load_chang_configuration()
    eta = sort(config.propeller.attachment_eta)
    if length(eta) == 2 && !haskey(ENV,"CHANG_OUTPUT_LABEL")
        placement = get(Dict((0.18,0.83)=>"BF",(0.28,0.83)=>"BE",(0.42,0.83)=>"BD"),
            Tuple(eta),"eta_" * join(eta,"_"))
        speed = config.simulation.freestream_speed_mps
        rpm = config.propeller.rotation_rpm
        interaction = config.simulation.interaction_on ? "interaction_on" : "interaction_off"
        label = join((config.output.label,placement,"$(speed)mps","$(rpm)rpm",interaction),"_")
        config = merge(config,(; output=merge(config.output,(; label))))
    end
    return solve!(create_ChangProblem(config))
end

# Inspect chang_run.model, chang_run.workspace, or chang_run.solution as needed.
#if abspath(PROGRAM_FILE) == @__FILE__
chang_run = run_chang_example()
results = chang_run.results
historyLabel = length(chang_run.config.propeller.attachment_eta) == 2 ?
    chang_run.config.output.label * "_history" : nothing
organized = export_chang_organized_history(chang_run; history_label=historyLabel)
#end
