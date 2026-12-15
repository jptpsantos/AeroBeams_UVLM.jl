# Configuration-independent adapter between the full six-DOF beam and the
# unchanged UVLM backend. Wing surface motion/loads may be interpolated along
# beam elements; each propeller remains attached to exactly one beam node.

function _general_wing_geometry(case,stations)
    geometry = case.wing.geometry
    span_nodes = case.wing.span_nodes
    span = last(span_nodes) - first(span_nodes)
    fraction = (stations .- first(span_nodes)) ./ span
    chord = geometry.root_chord .+
            (geometry.tip_chord - geometry.root_chord) .* fraction
    xle = geometry.xle_root .+
          (geometry.xle_tip - geometry.xle_root) .* fraction
    return chord,xle
end

function _beam_interpolation_support(span_nodes,position)
    position <= first(span_nodes) && return ((1,1.0),)
    position >= last(span_nodes) && return ((length(span_nodes),1.0),)
    right = searchsortedfirst(span_nodes,position)
    isapprox(position,span_nodes[right]; atol=1.0e-12,rtol=0.0) &&
        return ((right,1.0),)
    left = right - 1
    rightWeight = (position - span_nodes[left]) /
                  (span_nodes[right] - span_nodes[left])
    return ((left,1 - rightWeight),(right,rightWeight))
end

"""Work-conjugate projection for the implemented wing Euler-angle sequence."""
function _generalized_wing_moment(moment,theta_x,theta_z)
    sine_x,cosine_x = sincos(theta_x)
    sine_z,cosine_z = sincos(theta_z)
    return SVector(
        -sine_z * cosine_x * moment[1] +
        cosine_z * cosine_x * moment[2] + sine_x * moment[3],
        cosine_z * moment[1] + sine_z * moment[2],
        -moment[3]
    )
end

function _update_general_uvlm_geometry!(case,structural,uvlm,state,time,finite_core)
    wingKinematics = full_beam_aerodynamic_kinematics(structural,state)
    span_nodes = collect(Float64,case.wing.span_nodes)
    aero_span = collect(range(
        first(span_nodes),
        last(span_nodes);
        length=case.aerodynamic.spanwise_panels + 1
    ))
    chord_aero,xle_aero = _general_wing_geometry(case,aero_span)
    interpolate(values) = linear_interpolate_1d(span_nodes,values,aero_span)
    u_x = interpolate(wingKinematics.u_x)
    u_y = interpolate(wingKinematics.u_y)
    u_z = interpolate(wingKinematics.u_z)
    theta_x = interpolate(wingKinematics.theta_x)
    theta_y = interpolate(wingKinematics.theta_y)
    theta_z = interpolate(wingKinematics.theta_z)
    span = last(span_nodes) - first(span_nodes)
    gridWing = generate_panel_grid_and_interpolate(
        span,
        chord_aero,
        xle_aero,
        case.aerodynamic.spanwise_panels,
        case.aerodynamic.chordwise_panels,
        u_x,
        u_y,
        u_z,
        theta_x,
        theta_y,
        theta_z;
        elastic_axis_fraction=case.wing.geometry.elastic_axis_fraction
    )

    attachments = direct_propeller_hub_positions(
        case.wing,
        case.propellers,
        structural,
        state;
        kinematics=wingKinematics
    )
    hubs = similar(attachments)
    # Point whose pylon pitch/yaw motion defines the rotor motion and the arm of
    # the rotor force in the pylon load: the hub, unless the case gives an
    # assumed-mode load point (Chang: half the pylon length)
    hubCenter = uvlm.hub_center_prop_A
    loadCenter = hasproperty(case.aerodynamic,:load_offset) ?
                 SVector{3,Float64}(case.aerodynamic.load_offset) : hubCenter
    load_points = similar(attachments)
    pitch_axes = Vector{SVector{3,Float64}}(undef,length(case.propellers))
    yaw_axes = similar(pitch_axes)
    for (index,propeller) in enumerate(case.propellers)
        node = propeller.attachment_node
        nodeRotation =
            RotationMatrix(wingKinematics.theta_z[node],3) *
            RotationMatrix(wingKinematics.theta_x[node],1) *
            RotationMatrix(wingKinematics.theta_y[node],2)
        pitch = wingKinematics.propeller_pitch[index]
        yaw = wingKinematics.propeller_yaw[index]
        pitchRotation = RotationMatrix(pitch,2)
        whirlRotation = pitchRotation * RotationMatrix(yaw,3)
        spinRotation = RotationMatrix(-structural.angular_speeds[index] * time,1)
        pitch_axes[index] = nodeRotation * SVector(0.0,1.0,0.0)
        yaw_axes[index] = -nodeRotation * pitchRotation * SVector(0.0,0.0,1.0)
        pivot = attachments[index] + nodeRotation * uvlm.prop_pivot_offset_from_ea_A
        # The rotor keeps its static offset hubCenter from the pivot; pitch/yaw
        # rotate it about the pivot as the load point loadCenter moves. With
        # loadCenter = hubCenter this is the rigid rotation pivot + R W (spin + hub).
        hubs[index] = pivot + nodeRotation *
                              (hubCenter + (whirlRotation * loadCenter - loadCenter))
        load_points[index] = pivot + nodeRotation * (whirlRotation * loadCenter)
        uvlm.T_pivot_A_current[index] = pivot
        for blade in eachindex(uvlm.grids_prop_ref[index])
            referenceGrid = uvlm.grids_prop_ref[index][blade]
            currentGrid = uvlm.grids_prop_current[index][blade]
            for chordIndex in axes(referenceGrid,2),radialIndex in axes(referenceGrid,3)
                spunPoint = spinRotation * SVector{3}(referenceGrid[:,chordIndex,radialIndex])
                modalPoint = spunPoint + loadCenter
                currentGrid[:,chordIndex,radialIndex] = pivot + nodeRotation *
                    (spunPoint + hubCenter + (whirlRotation * modalPoint - modalPoint))
            end
        end
    end

    _,_,wingSurface = grid_to_surface_panels(
        gridWing;
        ratios=uvlm.ratio_wing,
        fcore=finite_core
    )
    uvlm.system.surfaces[1] = wingSurface
    surfaceOffset = 1
    for index in eachindex(case.propellers)
        for blade in eachindex(uvlm.grids_prop_current[index])
            surfaceOffset += 1
            uvlm.system.surfaces[surfaceOffset] = grid_to_surface_panels(
                uvlm.grids_prop_current[index][blade];
                fcore=finite_core
            )[3]
        end
    end
    return (;
        wing=wingKinematics,
        aero_span,
        chord_aero,
        xle_aero,
        u_x,
        u_y,
        u_z,
        theta_x,
        theta_y,
        theta_z,
        hubs,
        load_points,
        attachments,
        pitch_axes,
        yaw_axes
    )
end

_unit_axis(axis) = SVector(axis == 1,axis == 2,axis == 3) .* 1.0

"""
    _general_uvlm_surface_velocities(case, structural, uvlm, state, state_velocity, time)

Vertex velocities of the surfaces of `_update_general_uvlm_geometry!`, in the
order of `uvlm.system.surfaces`: the exact time derivative of that geometry for
the structural `state` moving at `state_velocity`, with the rotors spinning.

Wing station: `ẋ = u̇ + ω × (R p)`, `R = R_z R_x R_y`, with
`ω = θ̇_z e_z + θ̇_x R_z e_x + θ̇_y R_z R_x e_y`.
Blade point `x = r_P + N (s + h + W m - m)`, `m = s + c`, `r_P = r_A + N p_P`:
`ẋ = ṙ_A + ω_N × (x - r_A) + N (W ṡ + ω_W × (W m))`, with `ṡ = -Ω e_x × s`,
`W = R_y(pitch) R_z(yaw)` and `ω_W = pitch' e_y + yaw' R_y(pitch) e_z`.
"""
function _general_uvlm_surface_velocities(case,structural,uvlm,state,state_velocity,time)
    q = full_beam_aerodynamic_kinematics(structural,state)
    # The structural-to-aerodynamic map is linear: it maps velocities as well.
    qdot = full_beam_aerodynamic_kinematics(structural,state_velocity)
    span_nodes = collect(Float64,case.wing.span_nodes)
    ns,nc = case.aerodynamic.spanwise_panels,case.aerodynamic.chordwise_panels
    aero_span = collect(range(first(span_nodes),last(span_nodes); length=ns + 1))
    chord_aero,_ = _general_wing_geometry(case,aero_span)
    interpolate(values) = linear_interpolate_1d(span_nodes,values,aero_span)
    names = (:u_x,:u_y,:u_z,:theta_x,:theta_y,:theta_z)
    station = NamedTuple{names}(map(name -> interpolate(getproperty(q,name)),names))
    rate = NamedTuple{names}(map(name -> interpolate(getproperty(qdot,name)),names))
    e_x,e_y,e_z = _unit_axis(1),_unit_axis(2),_unit_axis(3)
    eaFraction = case.wing.geometry.elastic_axis_fraction

    # Euler rotation R_z R_x R_y and its spatial angular velocity
    rotation_and_omega(θx,θy,θz,θx_dot,θy_dot,θz_dot) = begin
        Rz = RotationMatrix(θz,3)
        Rzx = Rz * RotationMatrix(θx,1)
        (Rzx * RotationMatrix(θy,2),θz_dot * e_z + θx_dot * (Rz * e_x) + θy_dot * (Rzx * e_y))
    end

    wingVelocity = zeros(3,nc + 1,ns + 1)
    for i = 1:ns+1
        R,ω = rotation_and_omega(station.theta_x[i],station.theta_y[i],station.theta_z[i],
            rate.theta_x[i],rate.theta_y[i],rate.theta_z[i])
        u_dot = SVector(rate.u_x[i],rate.u_y[i],rate.u_z[i])
        chord = chord_aero[i]
        for j = 1:nc+1
            arm = R * SVector((j - 1) * chord / nc - chord * eaFraction,0.0,0.0)
            wingVelocity[:,j,i] = u_dot + cross(ω,arm)
        end
    end
    velocities = Array{Float64,3}[wingVelocity]

    hubCenter = uvlm.hub_center_prop_A
    loadCenter = hasproperty(case.aerodynamic,:load_offset) ?
                 SVector{3,Float64}(case.aerodynamic.load_offset) : hubCenter
    for (index,propeller) in enumerate(case.propellers)
        node = propeller.attachment_node
        N,ω_N = rotation_and_omega(q.theta_x[node],q.theta_y[node],q.theta_z[node],
            qdot.theta_x[node],qdot.theta_y[node],qdot.theta_z[node])
        rA_dot = SVector(qdot.u_x[node],qdot.u_y[node],qdot.u_z[node])
        P = RotationMatrix(q.propeller_pitch[index],2)
        W = P * RotationMatrix(q.propeller_yaw[index],3)
        ω_W = qdot.propeller_pitch[index] * e_y + qdot.propeller_yaw[index] * (P * e_z)
        Ω = structural.angular_speeds[index]
        spinRotation = RotationMatrix(-Ω * time,1)
        for referenceGrid in uvlm.grids_prop_ref[index]
            velocity = similar(referenceGrid,Float64)
            for chordIndex in axes(referenceGrid,2),radialIndex in axes(referenceGrid,3)
                s = spinRotation * SVector{3}(referenceGrid[:,chordIndex,radialIndex])
                m = s + loadCenter
                # Point relative to the attachment node, x - r_A
                arm = N * (uvlm.prop_pivot_offset_from_ea_A + s + hubCenter + (W * m - m))
                s_dot = -Ω * cross(e_x,s)
                velocity[:,chordIndex,radialIndex] = rA_dot + cross(ω_N,arm) +
                    N * (W * s_dot + cross(ω_W,W * m))
            end
            push!(velocities,velocity)
        end
    end
    return velocities
end

# Velocity panels of the vertex velocities, with each surface's panel layout:
# their points are the velocities of the matching surface points. The ratios are
# those of grid_to_surface_panels in _update_general_uvlm_geometry!.
function _general_uvlm_velocity_panels(uvlm,velocities)
    length(velocities) == uvlm.nsurf || throw(DimensionMismatch("One velocity grid per surface is required"))
    return [i == 1 ?
            WingPropellerUVLM.update_surface_panels!(similar(uvlm.system.surfaces[i]),velocities[i];
                ratios=uvlm.ratio_wing) :
            WingPropellerUVLM.update_surface_panels!(similar(uvlm.system.surfaces[i]),velocities[i])
            for i in eachindex(velocities)]
end

function _general_uvlm_structural_load(case,structural,uvlm,kinematics)
    forces = imperial_nodal_forces(uvlm.system)
    positions = imperial_nodal_positions(uvlm.system)
    wing_dof_count = WING_DOFS_PER_NODE * structural.node_count
    globalLoad = zeros(size(structural.M_global,1))
    elastic_axis_fraction = case.wing.geometry.elastic_axis_fraction

    # Wing surface-to-beam interpolation remains independent of the direct
    # propeller attachment rule. Each aerodynamic station distributes its
    # work-conjugate wrench to the enclosing beam element.
    for station in eachindex(kinematics.aero_span)
        elasticAxis = SVector(
            kinematics.xle_aero[station] +
            elastic_axis_fraction * kinematics.chord_aero[station] +
            kinematics.u_x[station],
            kinematics.aero_span[station] + kinematics.u_y[station],
            kinematics.u_z[station]
        )
        totalForce = SVector(0.0,0.0,0.0)
        totalMoment = SVector(0.0,0.0,0.0)
        for chordIndex in axes(forces[1],1)
            force = forces[1][chordIndex,station]
            totalForce += force
            totalMoment += cross(
                positions[1][chordIndex,station] - elasticAxis,
                force
            )
        end
        generalizedMoment = _generalized_wing_moment(
            totalMoment,
            kinematics.theta_x[station],
            kinematics.theta_z[station]
        )
        wrench = (
            totalForce[2],
            totalForce[1],
            -totalForce[3],
            generalizedMoment[1],
            generalizedMoment[2],
            generalizedMoment[3]
        )
        for (node,weight) in _beam_interpolation_support(
            case.wing.span_nodes,
            kinematics.aero_span[station]
        )
            add_direct_node_wrench!(globalLoad,weight .* wrench,node)
        end
    end

    for (index,propeller) in enumerate(case.propellers)
        totalForce = SVector(0.0,0.0,0.0)
        totalMoment = SVector(0.0,0.0,0.0)
        hub = kinematics.hubs[index]
        for surface_index in uvlm.prop_surface_indices[index]
            for vertex in eachindex(forces[surface_index])
                force = forces[surface_index][vertex]
                totalForce += force
                totalMoment += cross(positions[surface_index][vertex] - hub,force)
            end
        end
        # Transfer the hub wrench to the beam node (physical arm) and to the
        # pylon pivot (arm of the pitch/yaw load point, work-conjugate to the mode)
        nodeMoment = totalMoment + cross(hub - kinematics.attachments[index],totalForce)
        pivotMoment = totalMoment +
                      cross(kinematics.load_points[index] - uvlm.T_pivot_A_current[index],totalForce)
        node = propeller.attachment_node
        generalizedMoment = _generalized_wing_moment(
            nodeMoment,
            kinematics.wing.theta_x[node],
            kinematics.wing.theta_z[node]
        )
        structuralWrench = (
            totalForce[2],
            totalForce[1],
            -totalForce[3],
            generalizedMoment[1],
            generalizedMoment[2],
            generalizedMoment[3]
        )
        add_direct_node_wrench!(globalLoad,structuralWrench,node)
        propellerStart = wing_dof_count + 2 * (index - 1)
        globalLoad[propellerStart+1] = dot(pivotMoment,kinematics.pitch_axes[index])
        globalLoad[propellerStart+2] = dot(pivotMoment,kinematics.yaw_axes[index])
    end
    return globalLoad[structural.free_dofs]
end

"""
Create transactional UVLM callbacks for the common time-domain solver. Every
implicit trial is restored to the same beginning-of-step wake, and the wake is
advanced exactly once after the accepted structural state.

`surface_velocity` sets the surface velocity seen by the UVLM.
`:finite_difference` differences the accepted and trial surfaces (mean velocity
over the step). `:analytic` uses the exact vertex velocities of the trial state,
from the state velocity the time march passes to `set_state_velocity`. The
trailing-edge velocity that places the shed wake keeps the surface difference.
"""
function make_uvlm_aerodynamic_coupling(
    case,
    structural,
    uvlm,
    time_steps;
    interaction::Bool=true,
    finite_core=uvlm.fcore,
    near_field_force_function=near_field_forces!,
    surface_velocity::Symbol=:finite_difference
)
    length(time_steps) > 0 || throw(ArgumentError("time_steps must not be empty"))
    surface_velocity in (:finite_difference,:analytic) ||
        throw(ArgumentError("surface_velocity must be :finite_difference or :analytic"))
    analytic = surface_velocity == :analytic
    # Velocity of an end-of-step state, set by the time march at each step
    stateVelocity = Ref{Any}(nothing)
    set_state_velocity = function (step,state_velocity)
        stateVelocity[] = state_velocity
        return nothing
    end
    snapshot = Ref{Any}(nothing)
    last_kinematics = Ref{Any}(nothing)
    # Last trial evaluated in this step: (state,step,time) and its load
    lastTrial = Ref{Any}(nothing)
    lastLoad = Ref{Any}(nothing)

    begin_step = function (step,state,time)
        copy_surfaces_to_previous!(uvlm.system,uvlm.nsurf)
        snapshot[] = snapshot_uvlm(uvlm.system)
        lastTrial[] = nothing
        return nothing
    end
    load = function (state,step,time)
        isnothing(snapshot[]) && throw(ArgumentError(
            "begin_step must be called before evaluating an aerodynamic load"
        ))
        restore_uvlm!(uvlm.system,snapshot[])
        kinematics = _update_general_uvlm_geometry!(
            case,
            structural,
            uvlm,
            state,
            time,
            finite_core
        )
        last_kinematics[] = kinematics
        velocityPanels = nothing
        if analytic
            isnothing(stateVelocity[]) && throw(ArgumentError(
                "surface_velocity = :analytic needs the state velocity: pass set_state_velocity to the time march"))
            velocityPanels = _general_uvlm_velocity_panels(uvlm,_general_uvlm_surface_velocities(
                case,structural,uvlm,state,stateVelocity[](state),time))
        end
        propagate_system!(
            uvlm.system,
            uvlm.fs_vec[step],
            time_steps[step];
            additional_velocity=nothing,
            repeated_points=uvlm.repeated_points,
            nwake=uvlm.iwake,
            eta=0.1,
            calculate_influence_matrix=true,
            near_field_analysis=true,
            derivatives=false,
            near_field_force_function,
            interaction_id=uvlm.surface_interaction_id,
            interaction,
            advance_wake=false,
            surface_velocity_panels=velocityPanels
        )
        structuralLoad = _general_uvlm_structural_load(case,structural,uvlm,kinematics)
        lastTrial[] = (copy(state),step,time)
        lastLoad[] = copy(structuralLoad)
        return structuralLoad
    end
    # Returns the aerodynamic load of the accepted state. The UVLM is solved
    # again only if the last trial was not this state (e.g. loose explicit);
    # the implicit scheme accepts its last trial, which is already in the system.
    commit_step = function (step,state,time,time_step)
        trial = lastTrial[]
        acceptedLoad = !isnothing(trial) && trial[1] == state && trial[2] == step && trial[3] == time ?
                       copy(lastLoad[]) : load(state,step,time)
        # With more than one Julia thread, the bit-identical threaded wake
        # convection of chang_linear_aeroelastic
        advance = Threads.nthreads() > 1 ? ChangAeroelastic.advance_threaded_wake! : advance_wake!
        advance(
            uvlm.system,
            uvlm.fs_vec[step],
            time_step;
            additional_velocity=nothing,
            repeated_points=uvlm.repeated_points,
            nwake=uvlm.iwake,
            interaction_id=uvlm.surface_interaction_id,
            interaction
        )
        commit_wake_rows!(uvlm.iwake,uvlm.nwake)
        return acceptedLoad
    end
    return (; load,begin_step,commit_step,set_state_velocity,last_kinematics)
end
