module WingPropellerUVLMStudies
import WingPropellerUVLM
include("Convergence.jl")
include(joinpath(@__DIR__,"..","..","..","examples","MovingBlockDamping.jl"))
include("moving_block_adapter.jl")
include("StudySettings.jl")
include("StudyRunner.jl")
include("ChangProblem.jl")
const LOADED_SOURCE = Ref{String}("")

function __init__()
    LOADED_SOURCE[] = Convergence.SOURCE()
end

export AerodynamicConvergenceStudy,AeroelasticConvergenceStudy
export create_AerodynamicConvergenceStudy,create_AeroelasticConvergenceStudy
export study_settings,canonical_settings,legacy_settings,solve!,inspect_selection
export create_ChangModel,create_ChangDynamicProblem,ChangDynamicProblem
end

