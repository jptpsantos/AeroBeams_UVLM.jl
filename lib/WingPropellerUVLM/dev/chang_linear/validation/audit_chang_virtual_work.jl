# Run a short case, then verify aerodynamic load transfer by virtual work.
# A script including this file may define auditSettings, auditPropellerPitch and
# auditPropellerYaw (degrees) first; otherwise the values below apply.

const EXAMPLE_DIR = normpath(joinpath(@__DIR__,".."))
if !isdefined(@__MODULE__,:ChangAeroelastic)
    include(joinpath(EXAMPLE_DIR,"..","..","examples","chang_linear_aeroelastic","src","ChangAeroelastic.jl"))
end
using .ChangAeroelastic

if !@isdefined(auditSettings)
    auditSettings = override_settings(chang_case_defaults();
        wing=(; spanwise_panels=4,chordwise_panels=2),
        propeller=(; radial_panels=2,chordwise_panels=2),
        simulation=(; end_time_s=0.01),
        output=(; plot_results=false,animate_wake=false,
            directory=joinpath(EXAMPLE_DIR,"output","validation","virtual_work")))
end
@isdefined(auditPropellerPitch) || (auditPropellerPitch = nothing)
@isdefined(auditPropellerYaw) || (auditPropellerYaw = nothing)
chang_run = solve!(create_ChangProblem(load_chang_configuration(auditSettings)))

using LinearAlgebra
using StaticArrays
using WingPropellerUVLM: imperial_nodal_forces,imperial_nodal_positions

# Inspect the objects returned by the run; the adapter receives them explicitly.
(; model,workspace,solution) = chang_run
structural = model.structural
(; ndof_wing_free) = structural
(;
    span_length,nnodes,ndof,chord,xle_distribution,
    span_nodes,Npropellers,prop_attach_nodes,t
) = model.parameters
(; system,surface_interaction_id,T_pivot_A_current,prop_surface_indices) = workspace
elastic_axis_fraction = model.aerodynamic_options.elastic_axis_fraction

base_state = copy(solution.displacement_history[solution.last_step+1])
base_time = t[solution.last_step+1]
if !isnothing(auditPropellerPitch)
    base_state[ndof_wing_free+1] = deg2rad(auditPropellerPitch)
end
if !isnothing(auditPropellerYaw)
    base_state[ndof_wing_free+2] = deg2rad(auditPropellerYaw)
end
base_kinematics = update_aero_geometry_for_state!(model,workspace,base_state,base_time)
generalized_load = assemble_structural_aero_load!(model,workspace,base_kinematics)
nodal_forces = imperial_nodal_forces(system)

function vortex_positions_at(state)
    update_aero_geometry_for_state!(model,workspace,state,base_time)
    return imperial_nodal_positions(system)
end

function virtual_work_load(index; state=base_state,step=1.0e-7)
    plusState = copy(state)
    minusState = copy(state)
    plusState[index] += step
    minusState[index] -= step
    plusPositions = vortex_positions_at(plusState)
    minusPositions = vortex_positions_at(minusState)

    work = 0.0
    for surface_index in eachindex(nodal_forces)
        for vertexIndex in eachindex(nodal_forces[surface_index])
            derivative =
                (
                    plusPositions[surface_index][vertexIndex] -
                    minusPositions[surface_index][vertexIndex]
                ) / (2 * step)
            work += dot(nodal_forces[surface_index][vertexIndex],derivative)
        end
    end
    return work
end

attachment_node = prop_attach_nodes[1]
indices = Tuple{String,Int}[]
for node = 2:nnodes
    prefix = node == attachment_node ? "attachment" : "wing_node_$node"
    attachment_start = ndof * (node - 2)
    append!(
        indices,
        [
            ("$(prefix)_span_translation",attachment_start + 1),
            ("$(prefix)_chord_translation",attachment_start + 2),
            ("$(prefix)_vertical_translation",attachment_start + 3),
            ("$(prefix)_span_rotation",attachment_start + 4),
            ("$(prefix)_chord_rotation",attachment_start + 5),
            ("$(prefix)_vertical_rotation",attachment_start + 6)
        ]
    )
end
for propeller_index = 1:Npropellers
    prefix = propeller_index == 1 ? "propeller" : "propeller_$propeller_index"
    offset = ndof_wing_free + 2 * (propeller_index - 1)
    append!(indices,[("$(prefix)_pitch",offset + 1),("$(prefix)_yaw",offset + 2)])
end

function audit_state_virtual_work(state; label)
    kinematics = update_aero_geometry_for_state!(model,workspace,state,base_time)
    mappedLoad = assemble_structural_aero_load!(model,workspace,kinematics)
    errors = Dict{String,Float64}()
    maximum_checked_error = 0.0
    println("\nstate=$label")
    println("quantity,generalized_load,virtual_work_load,scaled_error")
    try
        for (name,index) in indices
            workLoad = virtual_work_load(index; state)
            assembledLoad = mappedLoad[index]
            scale = max(abs(assembledLoad),abs(workLoad),1.0)
            error = abs(assembledLoad - workLoad) / scale
            errors[name] = error
            println("$name,$assembledLoad,$workLoad,$error")
            # Wing projection is exact for either propeller modal option.
            # The retained fixed-axis modal option is intentionally approximate.
            if index <= ndof_wing_free ||
               model.config.simulation.propeller_moment_projection == :exact_virtual_work
                maximum_checked_error = max(maximum_checked_error,error)
                @assert error <= 1.0e-6 "$label: virtual-work mismatch for $name ($error)"
            end
        end
    finally
        update_aero_geometry_for_state!(model,workspace,base_state,base_time)
    end
    println("maximum_checked_virtual_work_error = $maximum_checked_error")
    return (; errors,maximum_checked_error)
end

println("\nChang aerodynamic load-transfer virtual-work audit")
println("propeller_moment_projection = $(model.config.simulation.propeller_moment_projection)")
println("attachment_node = $attachment_node")
println(
    "audit_propeller_angles_deg = " *
    "($(rad2deg(base_state[ndof_wing_free + 1])), " *
    "$(rad2deg(base_state[ndof_wing_free + 2])))"
)
reference_audit = audit_state_virtual_work(base_state; label="reference")
errors = reference_audit.errors
maximum_error = reference_audit.maximum_checked_error

# Frozen forces isolate load transfer from the circulation solver. Exercise
# both uniform and nonuniform rotations at the directly attached node.
for pattern in (:uniform,:nonuniform)
    trial_state = copy(base_state)
    for node = 2:nnodes
        offset = ndof * (node - 2)
        eta = span_nodes[node] / span_length
        trial_state[offset+1:offset+3] .= (0.001eta,-0.002eta^2,0.003eta)
        trial_state[offset+4:offset+6] .=
            pattern == :uniform ? fill(deg2rad(1.0),3) :
            deg2rad(5.0) .* [sin(pi * eta / 2),-0.7eta^2,0.6sin(pi * eta)]
    end
    for propeller_index = 1:Npropellers
        offset = ndof_wing_free + 2 * (propeller_index - 1)
        trial_state[offset+1:offset+2] .= deg2rad.([4.0,3.0])
    end
    audit = audit_state_virtual_work(trial_state; label=string(pattern))
    global maximum_error = max(maximum_error,audit.maximum_checked_error)
end
println("maximum_scaled_virtual_work_error = $maximum_error")
