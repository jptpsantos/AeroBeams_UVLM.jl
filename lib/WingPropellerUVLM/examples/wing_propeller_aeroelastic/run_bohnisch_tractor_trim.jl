# Rigid installed-rotor trim for the single-rotor Bohnisch tractor flutter setup.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/examples/wing_propeller_aeroelastic/run_bohnisch_tractor_trim.jl
include(joinpath(@__DIR__,"src","shaft_trim.jl"))
using WingPropellerUVLM: initialize_wing_propeller_uvlm_system, Uniform,
    update_propeller_grids!, commit_wake_rows!

# Airspeeds (m/s) and the reference blade pitch at 75% radius (deg) that brackets each trim
referencePitch = Dict(155.0=>42.55,160.0=>43.46,165.0=>44.35,170.0=>45.20)
speeds = nothing # nothing: every speed of referencePitch, in increasing order

function bohnisch_tractor_loads(freestreamSpeed,beta75; revolutions=4)
    revolutions >= 2 || throw(ArgumentError("At least two revolutions are required to check wake drift"))
    case = create_Bohnisch(; propeller_beta75_deg=beta75,trim_condition=nothing,tractor=false)
    rotor = only(case.propellers)
    geometry = case.wing.geometry
    spanNodes = case.wing.span_nodes
    span = last(spanNodes)
    chord = geometry.root_chord
    omega = propeller_angular_speed(rotor,case.operating_condition)
    stepsPerRevolution = 72
    dt = (2pi / stepsPerRevolution) / omega
    # UVLM +x points downstream. The tractor pivot and hub are upstream.
    pivotOffset = SVector(-0.2,0.0,0.0)
    hubOffset = SVector(-0.4,0.0,0.0)
    fcore = (c,ds) -> max(0.5 * ds,0.02 * c)
    fs = Freestream(freestreamSpeed,0.0,0.0,SVector(0.0,0.0,0.0))
    ref = Reference(span * chord,chord,span,
        SVector(geometry.elastic_axis_fraction * chord,0.0,0.0),
        freestreamSpeed,case.operating_condition.air_density)
    aero = initialize_wing_propeller_uvlm_system(;
        xle=[0.0,0.0],yle=[0.0,span],zle=[0.0,0.0],chord_geo=[chord,chord],
        theta_geo=[0.0,0.0],phi_geo=[0.0,0.0],
        ns_wing=case.aerodynamic.spanwise_panels,nc_wing=case.aerodynamic.chordwise_panels,
        mirror_wing=false,symmetric_wing=false,spacing_s_wing=Uniform(),spacing_c_wing=Uniform(),
        R_prop=rotor.radius,c_prop=rotor.blade_chord,ns_prop=rotor.radial_panels,
        nc_prop=rotor.chordwise_panels,blade_twists_prop=rotor.blade_twists,Nb_prop=rotor.blades,
        Npropellers=1,span_nodes=spanNodes,prop_attach_nodes=[rotor.attachment_node],
        chord=fill(chord,length(spanNodes)),xle_distribution=zeros(length(spanNodes)),
        ref,fs,dt=[dt],nnodes=length(spanNodes),
        prop_pivot_offset_from_ea_A=pivotOffset,hub_center_prop_A=hubOffset,
        elastic_axis_fraction=geometry.elastic_axis_fraction,
        maximum_wake_rows_wing=5 * case.aerodynamic.chordwise_panels,
        maximum_wake_rows_propeller=36,fcore)
    system = aero.system
    rigidNodes = zeros(length(spanNodes))
    rigidPylon = zeros(2)
    surfaces = only(aero.prop_surface_indices)
    thrust = zeros(revolutions)
    torque = zeros(revolutions)
    for revolution = 1:revolutions
        for step = 1:stepsPerRevolution
            copy_surfaces_to_previous!(system,aero.nsurf)
            time = ((revolution-1) * stepsPerRevolution + step) * dt
            update_propeller_grids!(aero.grids_prop_current,aero.T_pivot_A_current,
                aero.grids_prop_ref,rigidPylon,[rotor.attachment_node],aero.ea_x_aero,
                aero.attach_node_y,rigidNodes,rigidNodes,rigidNodes,rigidNodes,
                pivotOffset,hubOffset,omega,time,1,aero.blade_counts_prop)
            for (blade,surface) in enumerate(surfaces)
                system.surfaces[surface] = grid_to_surface_panels(
                    aero.grids_prop_current[1][blade]; fcore)[3]
            end
            propagate_system!(system,fs,dt; additional_velocity=nothing,
                repeated_points=aero.repeated_points,nwake=aero.iwake,eta=0.1,
                calculate_influence_matrix=true,near_field_analysis=true,derivatives=false,
                interaction_id=aero.surface_interaction_id,interaction=true)
            commit_wake_rows!(aero.iwake,aero.nwake)
            hub = only(aero.T_pivot_A_current) + hubOffset
            forces = imperial_nodal_forces(system)
            positions = imperial_nodal_positions(system)
            for surface in surfaces, vertex in eachindex(forces[surface])
                force = forces[surface][vertex]
                # Positive thrust points upstream. Positive +x moment resists the -x spin.
                thrust[revolution] -= force[1] / stepsPerRevolution
                torque[revolution] += cross(positions[surface][vertex] - hub,force)[1] /
                                      stepsPerRevolution
            end
        end
    end
    return (; beta75,thrust=thrust[end],torque=torque[end],power=omega * torque[end],
        thrustDrift=thrust[end]-thrust[end-1],torqueDrift=torque[end]-torque[end-1])
end

function trim_bohnisch_tractor(freestreamSpeed,referencePitch)
    evaluations = Dict{Float64,NamedTuple}()
    function evaluate(pitch)
        return get!(evaluations,pitch) do
            loads = bohnisch_tractor_loads(freestreamSpeed,pitch)
            @printf("V=%.0f beta75=%.6f T=%+.4f Q=%+.5f\n",
                freestreamSpeed,pitch,loads.thrust,loads.torque)
            flush(stdout)
            loads
        end
    end
    function solve(residual,tolerance)
        left,right = evaluate(referencePitch-2),evaluate(referencePitch+4)
        _opposite_sign_or_zero(residual(left),residual(right)) ||
            error("Trim not bracketed at $freestreamSpeed m/s")
        for iteration = 1:20
            abs(residual(left)) <= tolerance && return left
            abs(residual(right)) <= tolerance && return right
            width = right.beta75-left.beta75
            pitch = left.beta75 - residual(left) * width / (residual(right)-residual(left))
            if !(left.beta75 < pitch < right.beta75) || iteration % 5 == 0
                pitch = (left.beta75+right.beta75) / 2
            end
            trial = evaluate(pitch)
            abs(residual(trial)) <= tolerance && return trial
            if _opposite_sign_or_zero(residual(left),residual(trial))
                right = trial
            else
                left = trial
            end
        end
        error("Trim tolerance not reached at $freestreamSpeed m/s")
    end
    return (; freestreamSpeed,windmilling=solve(r -> r.torque,0.25),
        thrusting=solve(r -> r.thrust-750.0,1.0))
end

for speed in (isnothing(speeds) ? sort!(collect(keys(referencePitch))) : speeds)
    result = trim_bohnisch_tractor(speed,referencePitch[speed])
    println(result)
    flush(stdout)
end
