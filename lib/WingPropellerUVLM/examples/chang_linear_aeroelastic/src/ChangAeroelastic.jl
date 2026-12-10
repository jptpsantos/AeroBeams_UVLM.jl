module ChangAeroelastic

using LinearAlgebra
using StaticArrays
using WingPropellerUVLM:
    Uniform,Freestream,Reference,RotationMatrix,
    initialize_wing_propeller_uvlm_system,get_nodal_properties_chang,
    grid_to_surface_panels,generate_panel_grid_and_interpolate,linear_interpolate_1d,
    copy_surfaces_to_previous!,propagate_system!,advance_wake!,snapshot_uvlm,restore_uvlm!,
    near_field_forces!,legacy_imperial_segment_forces!,imperial_nodal_forces,imperial_nodal_positions,
    generalized_alpha_parameters,newmark_beta_parameters,
    validate_structural_time_integrator,validate_aeroelastic_coupling_scheme,
    structural_integration_parameters,PartitionedCouplingOptions,
    loose_explicit_aeroelastic_step,partitioned_aeroelastic_step,smooth_hann_pulse_load
using WingPropellerUVLM: add_direct_node_wrench!,assemble_wing_propeller_structure,beam_constitutive_matrix
using WingPropellerUVLM: given_settings,override_settings
import WingPropellerUVLM: solve!
import WingPropellerUVLM as W

export chang_case_defaults,load_chang_configuration,given_settings,override_settings,ChangModel,
    chang_isolated_wing_case_defaults,load_chang_isolated_wing_configuration,
    build_chang_model,build_chang_workspace,ChangProblem,create_ChangProblem,solve!,
    assemble_structural_model,update_aero_geometry_for_state!,
    assemble_structural_aero_load!,aero_load_for_state!

# Includes define functions only. A case is constructed explicitly below.
# Read the interactive case only when defaults are requested. Callers passing
# an explicit configuration (including convergence studies) never read it.
function chang_case_defaults(; keywords...)
    scope = Module(gensym(:ChangCaseDefaults))
    Base.include(scope,joinpath(@__DIR__,"..","chang_case.jl"))
    constructor = Base.invokelatest(getproperty,scope,:chang_case_defaults)
    return Base.invokelatest(constructor; keywords...)
end

"""Read the separate bare-wing case, leaving the wing-propeller inputs unchanged."""
function chang_isolated_wing_case_defaults()
    scope = Module(gensym(:ChangIsolatedWingDefaults))
    Base.include(scope,joinpath(@__DIR__,"..","chang_isolated_wing_case.jl"))
    constructor = Base.invokelatest(getproperty,scope,:chang_isolated_wing_case_defaults)
    return Base.invokelatest(constructor,chang_case_defaults())
end

function load_chang_isolated_wing_configuration(settings=chang_isolated_wing_case_defaults())
    isempty(settings.propeller.attachment_eta) ||
        error("The isolated-wing variant must have no propeller attachments")
    return load_chang_configuration(settings)
end
include("chang_configuration.jl")
include("chang_model_parameters.jl")
include("chang_structural_model.jl")
include("chang_uvlm_coupling.jl")
include("chang_workspaces.jl")
include("chang_threaded_wake.jl")
include("chang_simulation.jl")
include("chang_postprocessing.jl")

"""One case's resolved settings, derived model data, and structural matrices.

Mutable aerodynamic state is allocated separately by build_chang_workspace.
Treat model data as read-only after construction; build a new model to change a case.
"""
struct ChangModel{C,P,S,A,F}
    config::C
    parameters::P
    structural::S
    aerodynamic_options::A
    near_field_force_function::F
end

"""Build a model with its own copy of the resolved configuration."""
function build_chang_model(config)
    config = deepcopy(config)
    validate_configuration(config)
    parameters = build_chang_model_parameters(config)
    structural = assemble_structural_model(parameters)
    aerodynamic_options = chang_aerodynamic_options(config)
    forceFunction =
        config.simulation.near_field_force_model == :legacy_imperial_segments ?
        legacy_imperial_segment_forces! : near_field_forces!
    return ChangModel(config,parameters,structural,aerodynamic_options,forceFunction)
end

# Plotting dependencies are loaded only for runs requesting visual output.
function load_chang_visualization(output)
    if (output.plot_results || output.animate_wake) && !isdefined(@__MODULE__,:Plots)
        if isnothing(Base.find_package("Plots"))
            # The library project keeps plotting optional. Use the examples environment.
            push!(LOAD_PATH,normpath(joinpath(@__DIR__,"..","..")))
            try
                @eval using Plots
            finally
                pop!(LOAD_PATH)
            end
        else
            @eval using Plots
        end
    end
    if output.plot_results && !isdefined(@__MODULE__,:plot_chang_time_histories)
        include(joinpath(@__DIR__,"chang_plotting.jl"))
    end
    if output.animate_wake && !isdefined(@__MODULE__,:record_chang_animation_frame!)
        include(joinpath(@__DIR__,"chang_animation.jl"))
    end
    return nothing
end

"""One Chang case: built by `create_ChangProblem`, filled by `solve!`."""
mutable struct ChangProblem
    config
    model
    workspace
    wake
    animation
    excitation
    integration
    solution
    results
end

"""
    create_ChangProblem(config=load_chang_configuration(); model=build_chang_model(config))

Build the model, a fresh aerodynamic workspace, and the solver options of one
Chang case. Call `solve!(problem)` to march it; afterwards `problem.solution`
holds the accepted response and `problem.results` the extracted output.
"""
function create_ChangProblem(config=load_chang_configuration(); model=build_chang_model(config))
    # Optional plotting/animation methods are defined during this call.
    load_chang_visualization(model.config.output)
    return Base.invokelatest(new_chang_problem,model)
end

function new_chang_problem(model)
    config = model.config
    parameters,structural = model.parameters,model.structural
    println("Aeroelastic near-field force model: $(config.simulation.near_field_force_model)")
    if parameters.Npropellers == 0
        println("Isolated wing: no propeller/pylon structural or aerodynamic contributions")
    else
        println("Propeller moment projection: $(config.simulation.propeller_moment_projection)")
    end
    report_and_validate_structural_model(structural)
    println("Matrices after BCs. Total DOFs (free): $(structural.ndof_free)")
    if isnothing(config.aerodynamic.core_radius_m)
        println(
            "Finite-core radius: max($(config.aerodynamic.segment_core_factor) Δs, " *
            "$(config.aerodynamic.chord_core_factor) c)"
        )
    else
        println("Fixed finite-core radius: $(config.aerodynamic.core_radius_m) m")
    end
    workspace = build_chang_workspace(model)
    wake = chang_wake_context(workspace; interaction_on=config.simulation.interaction_on)
    animation = chang_animation_options(workspace.system,workspace.iwake,config.output)
    excitation = chang_excitation_options(config,parameters)
    integration = chang_integration_options(config,structural,parameters)
    report_chang_solver_options(excitation,integration)
    return ChangProblem(config,model,workspace,wake,animation,excitation,integration,
        nothing,nothing)
end

"""
    solve!(problem::ChangProblem)

Converge each structural/aerodynamic step, advance its wake once, then write
the selected output. Returns the problem.
"""
function solve!(problem::ChangProblem)
    load_chang_visualization(problem.config.output)
    return Base.invokelatest(solve_chang_problem!,problem)
end

function solve_chang_problem!(problem)
    (; config,model,workspace) = problem
    parameters = model.parameters
    output_directory,output_label = chang_output_paths(config.output)
    aerodynamic_load = (snapshot,state,step) ->
        aero_load_for_state!(model,workspace,snapshot,state,step)
    problem.solution = solve_chang_aeroelastic!(
        workspace.system,model.structural;
        time=parameters.t,
        time_steps=parameters.dt,
        freestream_history=workspace.fs_vec,
        aerodynamic_load,
        wake=problem.wake,excitation=problem.excitation,
        integration=problem.integration,animation=problem.animation
    )
    problem.results = write_chang_results(
        problem.solution;
        wing=config.wing,propeller=config.propeller,simulation=config.simulation,
        time=parameters.t,time_steps=parameters.dt,
        wing_node_count=parameters.nnodes,dofs_per_node=parameters.ndof,
        density=parameters.ref.rho,visualization=config.output,
        output_directory,output_label
    )
    return problem
end

end # module
