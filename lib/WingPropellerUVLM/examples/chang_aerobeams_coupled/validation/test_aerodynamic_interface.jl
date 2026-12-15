using Test
using LinearAlgebra
using Random

# Run in isolation from the structural solver: these tests exercise geometry,
# virtual work and aerodynamic transactions using frozen forces. They do not
# march a structural simulation and do not load the linear Chang project.
module AerodynamicInterfaceHarness
using LinearAlgebra
const REPOSITORY_ROOT = normpath(joinpath(@__DIR__,"..","..","..","..",".."))
const UVLM_ROOT = normpath(joinpath(@__DIR__,"..","..",".."))
const COUPLED_ENVIRONMENT = normpath(joinpath(@__DIR__,"..","..",".."))
COUPLED_ENVIRONMENT in LOAD_PATH || pushfirst!(LOAD_PATH,COUPLED_ENVIRONMENT)

import WingPropellerUVLM as UVLM
include(joinpath(@__DIR__,"..","..","AeroBeamsCoupling.jl"))
using .AeroBeamsCoupling
include(joinpath(@__DIR__,"..","src","ChangReference.jl"))
const Chang = ChangReference
include(joinpath(@__DIR__,"..","src","AerodynamicInterface.jl"))
end

const CAI = AerodynamicInterfaceHarness
include(joinpath(@__DIR__,"..","chang_aerobeams_case.jl"))

function interface_reference()
    defaults = chang_aerobeams_case_defaults()
    defaults = merge(
        defaults,
        (;
            wing=merge(defaults.wing,(; spanwise_panels=4,chordwise_panels=2)),
            propeller=merge(defaults.propeller,(; attachment_eta=[0.5],radial_panels=3,chordwise_panels=2)),
            simulation=merge(defaults.simulation,(; end_time_s=0.02,interaction_on=true)))
    )
    return CAI.Chang.build_chang_reference(CAI.Chang.resolve_chang_reference(defaults))
end

function reference_poses(reference)
    p = reference.parameters
    positions = hcat(
        (
            [p.xle_distribution[i] + reference.aerodynamic_options.elastic_axis_fraction * p.chord[i],
                p.span_nodes[i],0.0] for i = 1:p.nnodes
        )...
    )
    return (; positions,rotations=[copy(CAI.CHANG_DIRECTORS_TO_U) for _ = 1:p.nnodes])
end

interface_skew(v) = [0.0 -v[3] v[2]; v[3] 0.0 -v[1]; -v[2] v[1] 0.0]

function vortex_positions(grids)
    return [CAI.UVLM.imperial_nodal_positions(CAI.UVLM.grid_to_surface_panels(grid)[3]) for grid in grids]
end

@testset "Chang nonlinear aerodynamic interface" begin
    reference = interface_reference()
    p = reference.parameters
    poses = reference_poses(reference)
    eta = deg2rad.([4.0,3.0])
    time = 0.0123

    @testset "Rigid-wing reference geometry from first principles" begin
        # Undeformed wing: the pose-driven grid must reproduce the package's
        # reference planform. Blades: rigid rotation of the package blade grid
        # about the reduced modal center, written with Rodrigues exponentials.
        grids,geometry = CAI.coupled_grids(reference,poses,eta,time)
        wingReference,_ = CAI.UVLM.wing_to_grid(p.xle,p.yle,p.zle,p.chord_geo,
            p.theta_geo,p.phi_geo,p.ns_wing,p.nc_wing;
            mirror=p.mirror_wing,spacing_s=p.spacing_s_wing,spacing_c=p.spacing_c_wing)
        @test grids[1] ≈ wingReference atol = 1e-12
        @test vortex_positions(grids)[1] ≈ vortex_positions([wingReference])[1] atol = 1e-12
        bladeReference = CAI.UVLM.generate_propeller_blades_grid(p.R_prop,p.c_prop,
            p.ns_prop,p.nc_prop,p.blade_twists_prop,p.Nb_prop)
        L = p.L_pylon
        arm = reference.config.aerodynamic.hub_load_arm_factor * L
        pivot = poses.positions[:,p.prop_attach_nodes[1]]
        center = pivot + [arm - L,0.0,0.0]
        relative = exp(interface_skew([0.0,eta[1],0.0])) * exp(interface_skew([0.0,0.0,-eta[2]]))
        spin = exp(interface_skew([-p.Ω * time,0.0,0.0]))
        for blade = 1:p.Nb_prop
            expected = similar(bladeReference[blade],Float64)
            for k in axes(expected,2),j in axes(expected,3)
                expected[:,k,j] .= center + relative * ([-arm,0.0,0.0] + spin * bladeReference[blade][:,k,j])
            end
            @test grids[1+blade] ≈ expected atol = 1e-12
        end
        @test norm(geometry.hubs[1] - geometry.centers[1]) ≈ arm rtol = 1e-12
        @test norm(geometry.centers[1] - pivot) ≈ L - arm rtol = 1e-12
        @test geometry.pitch_axes[1] ≈ [0.0,1.0,0.0] atol = 1e-14
        @test geometry.yaw_axes[1] ≈ -exp(interface_skew([0.0,eta[1],0.0])) * [0.0,0.0,1.0] atol = 1e-14
    end

    @testset "Finite rotations, quarter-vortex work and wrench balance" begin
        rng = MersenneTwister(92031)
        finite_poses = (;
            positions=poses.positions + 0.04randn(rng,size(poses.positions)),
            rotations=[exp(interface_skew(0.2randn(rng,3))) * r for r in poses.rotations])
        grids,geometry = CAI.coupled_grids(reference,finite_poses,eta,time)
        points = vortex_positions(grids)
        forces = [map(_ -> randn(rng,3),surface) for surface in points]
        loads = CAI.aerodynamic_loads(reference,finite_poses,eta,time,forces,points; geometry)
        @test geometry.vortex_fractions[1,1] != geometry.chord_fractions[1,1]
        @test geometry.vortex_fractions[end,:] == geometry.chord_fractions[end,:]
        translation = randn(rng,size(poses.positions))
        rotation = randn(rng,size(poses.positions))
        delta_eta = randn(rng,length(eta))
        epsilon = 1e-7
        perturbed = []
        for sign in (1.0,-1.0)
            trial = (; positions=finite_poses.positions + sign * epsilon * translation,
                rotations=[
                    exp(sign * epsilon * interface_skew(rotation[:,i])) * finite_poses.rotations[i]
                    for i in eachindex(finite_poses.rotations)
                ])
            moved,_ = CAI.coupled_grids(reference,trial,eta + sign * epsilon * delta_eta,time)
            push!(perturbed,vortex_positions(moved))
        end
        aerodynamic_work = sum(
            dot(forces[s][i],(perturbed[1][s][i] - perturbed[2][s][i]) / (2epsilon))
            for s in eachindex(forces) for i in eachindex(forces[s])
        )
        structural_work =
            sum(loads.wing_loads[1:3,:] .* translation) +
            sum(loads.wing_loads[4:6,:] .* rotation) + dot(loads.rotor_loads,delta_eta)
        @test aerodynamic_work ≈ structural_work rtol = 2e-7 atol = 2e-7
        force_total = sum((f for surface in forces for f in surface))
        moment_total = sum((cross(points[s][i],forces[s][i])
                            for s in eachindex(forces) for i in eachindex(forces[s])))
        wing_moment = sum((
            loads.wing_loads[4:6,i] +
            cross(finite_poses.positions[:,i],loads.wing_loads[1:3,i]) for i = 1:p.nnodes
        ))
        @test vec(sum(loads.wing_loads[1:3,:]; dims=2)) ≈ force_total atol = 1e-12
        @test wing_moment ≈ moment_total atol = 1e-11
    end

    @testset "Independent aerodynamic and structural span meshes" begin
        span = collect(range(0,p.span_length; length=9))
        positions = hcat(
            (
                [_ca_x,station,0.0] for (station,_ca_x) in
                zip(
                    span,
                    [
                        CAI._ca_interp(p.span_nodes,p.xle_distribution,y) +
                        reference.aerodynamic_options.elastic_axis_fraction * CAI._ca_interp(p.span_nodes,p.chord,y)
                        for y in span
                    ]
                )
            )...
        )
        fine = (; positions,rotations=[copy(CAI.CHANG_DIRECTORS_TO_U) for _ in span])
        coarse_grid,_ = CAI.coupled_grids(reference,poses,eta,time)
        fine_grid,_ = CAI.coupled_grids(reference,fine,eta,time; structural_span_nodes=span)
        @test all(coarse_grid[i] ≈ fine_grid[i] for i in eachindex(coarse_grid))
        # Coarser structural stations require genuine two-node interpolation.
        # Check its transpose under finite, nonuniform director rotations.
        rng = MersenneTwister(184)
        nodes = [1,3,5]
        span = p.span_nodes[nodes]
        mixed = (; positions=poses.positions[:,nodes] + 0.03randn(rng,3,3),
            rotations=[exp(interface_skew(0.25randn(rng,3))) * CAI.CHANG_DIRECTORS_TO_U for _ in nodes])
        grid,geometry = CAI.coupled_grids(reference,mixed,eta,time; structural_span_nodes=span)
        points = vortex_positions(grid)
        forces = [map(_ -> randn(rng,3),surface) for surface in points]
        load = CAI.aerodynamic_loads(reference,mixed,eta,time,forces,points; geometry)
        @test count(>(0),geometry.weights[:,2]) == 2
        dr,dw,dq = randn(rng,3,3),randn(rng,3,3),randn(rng,2)
        epsilon = 1e-7
        moved = []
        for sign in (1.0,-1.0)
            trial = (; positions=mixed.positions + sign * epsilon * dr,
                rotations=[exp(sign * epsilon * interface_skew(dw[:,i])) * mixed.rotations[i] for i = 1:3])
            g,_ = CAI.coupled_grids(reference,trial,eta + sign * epsilon * dq,time; structural_span_nodes=span)
            push!(moved,vortex_positions(g))
        end
        aero_work = sum(
            dot(forces[s][i],(moved[1][s][i] - moved[2][s][i]) / (2epsilon))
            for s in eachindex(forces) for i in eachindex(forces[s])
        )
        struct_work =
            sum(load.wing_loads[1:3,:] .* dr) +
            sum(load.wing_loads[4:6,:] .* dw) + dot(load.rotor_loads,dq)
        @test aero_work ≈ struct_work rtol = 2e-7 atol = 2e-7
    end

    @testset "Unique surface IDs and deterministic aerodynamic rollback" begin
        problem = CAI.build_aerodynamic(reference,poses,zeros(2),[0.0,0.0001,0.0002];
            maximum_wake_rows=3,tracking_time_steps=false)
        expected_ids = collect(1:length(problem.model.grids))
        @test problem.model.interactionGroups == vcat(1,fill(2,p.Nb_prop))
        for sys in (problem.state.system,problem.workspace.system,problem.workspace.commitSystem)
            @test sys.surface_id == expected_ids
        end
        grids,_ = CAI.coupled_grids(reference,poses,eta,0.0001)
        accepted = deepcopy(problem.state.system.Γ)
        CAI.UVLM.begin_time_step!(problem)
        first_load = CAI.UVLM.evaluate_trial!(problem; surfaces=grids)
        first_gamma = copy(problem.workspace.system.Γ)
        second_load = CAI.UVLM.evaluate_trial!(problem; surfaces=grids)
        @test problem.workspace.system.Γ == first_gamma
        @test first_load.forces == second_load.forces
        @test problem.state.system.Γ == accepted
        @test problem.workspace.system.surface_id == expected_ids
        CAI.UVLM.rollback_time_step!(problem)
        @test problem.state.timeNow == 0.0
        @test all(iszero,problem.state.system.nwake)
    end
end

@testset "Physical beam-pylon tip virtual work" begin
    reference = interface_reference()
    poses = reference_poses(reference)
    p = reference.parameters
    pivot = poses.positions[:,p.prop_attach_nodes[1]]
    hubs = (positions=reshape(pivot + [-p.L_pylon,0.0,0.0],3,1),
        rotations=[exp(interface_skew([0.12,-0.08,0.06]))])
    time = 0.0123
    grids,geometry = CAI.pylon_coupled_grids(reference,poses,hubs,time)
    points = vortex_positions(grids)
    rng = MersenneTwister(817)
    forces = [map(_ -> randn(rng,3),surface) for surface in points]
    mapped = CAI.pylon_aerodynamic_loads(reference,poses,hubs,time,forces,points; geometry)
    dr,dw = randn(rng,3),randn(rng,3)
    epsilon = 1e-7
    moved = []
    for sign in (1.0,-1.0)
        trial = (positions=hubs.positions .+ sign * epsilon .* reshape(dr,3,1),
            rotations=[exp(sign * epsilon * interface_skew(dw)) * hubs.rotations[1]])
        g,_ = CAI.pylon_coupled_grids(reference,poses,trial,time)
        push!(moved,vortex_positions(g))
    end
    aero_work = sum(
        dot(forces[s][i],(moved[1][s][i] - moved[2][s][i]) / (2epsilon))
        for s in eachindex(forces) for i in eachindex(forces[s])
    )
    structural_work = dot(mapped.pylon_loads[1:3,1],dr) + dot(mapped.pylon_loads[4:6,1],dw)
    @test aero_work ≈ structural_work rtol = 2e-7 atol = 2e-7
    @test isempty(mapped.rotor_loads)
    rotor_only = deepcopy(forces)
    fill!(rotor_only[1],[0.0,0.0,0.0])
    mapped_only = CAI.pylon_aerodynamic_loads(reference,poses,hubs,time,rotor_only,points; geometry)
    @test iszero(mapped_only.wing_loads)
    @test norm(mapped_only.pylon_loads) > 0
end

@testset "Analytic vertex velocities are the time derivative of the grids" begin
    reference = interface_reference()
    p = reference.parameters
    rng = MersenneTwister(2026)
    # Coarser structural stations, so wing stations blend two moving nodes.
    nodes = [1,3,5]
    span = p.span_nodes[nodes]
    base = reference_poses(reference)
    positions0 = base.positions[:,nodes] + 0.03randn(rng,3,3)
    rotations0 = [exp(interface_skew(0.25randn(rng,3))) * CAI.CHANG_DIRECTORS_TO_U for _ in nodes]
    velocities,omegas = randn(rng,3,3),2randn(rng,3,3)
    # Rigid nodal motion with constant velocity and spatial angular velocity.
    poses_at(t) = (; positions=positions0 + t * velocities,
        rotations=[exp(t * interface_skew(omegas[:,i])) * rotations0[i] for i = 1:3])
    eta0,eta_velocity = deg2rad.([4.0,3.0]),[1.5,-2.0]
    time,h = 0.0123,1e-6
    grids,geometry = CAI.coupled_grids(reference,poses_at(0.0),eta0,time; structural_span_nodes=span)
    analytic = CAI.coupled_surface_velocities(reference,poses_at(0.0),(; velocities,omegas),
        eta0,eta_velocity,grids,geometry)
    plus,_ = CAI.coupled_grids(reference,poses_at(h),eta0 + h * eta_velocity,time + h; structural_span_nodes=span)
    minus,_ = CAI.coupled_grids(reference,poses_at(-h),eta0 - h * eta_velocity,time - h; structural_span_nodes=span)
    for s in eachindex(grids)
        difference = (plus[s] - minus[s]) / (2h)
        @test isapprox(analytic[s],difference; rtol=1e-6,atol=1e-6 * maximum(abs,difference))
    end
    # The wing part alone: a rigid translation gives the same velocity everywhere.
    still = CAI.coupled_surface_velocities(reference,poses_at(0.0),
        (; velocities=repeat([1.0,2.0,3.0],1,3),omegas=zeros(3,3)),eta0,zeros(2),grids,geometry)
    @test all(still[1][:,k,j] ≈ [1.0,2.0,3.0] for k in axes(still[1],2),j in axes(still[1],3))

    # Beam pylon: the rotor follows the pylon-tip node rigidly and spins.
    pivot = base.positions[:,p.prop_attach_nodes[1]]
    hub_velocity,hub_omega = randn(rng,3),randn(rng,3)
    hubs_at(t) = (positions=reshape(pivot + [-p.L_pylon,0.0,0.0] + t * hub_velocity,3,1),
        rotations=[exp(t * interface_skew(hub_omega)) * exp(interface_skew([0.12,-0.08,0.06]))])
    wing_at(t) = (; positions=base.positions + t * repeat(velocities[:,1],1,p.nnodes),
        rotations=[exp(t * interface_skew(omegas[:,1])) * r for r in base.rotations])
    grids,geometry = CAI.pylon_coupled_grids(reference,wing_at(0.0),hubs_at(0.0),time)
    analytic = CAI.pylon_surface_velocities(reference,wing_at(0.0),hubs_at(0.0),
        (; velocities=repeat(velocities[:,1],1,p.nnodes),omegas=repeat(omegas[:,1],1,p.nnodes)),
        (; velocities=reshape(hub_velocity,3,1),omegas=reshape(hub_omega,3,1)),grids,geometry)
    plus,_ = CAI.pylon_coupled_grids(reference,wing_at(h),hubs_at(h),time + h)
    minus,_ = CAI.pylon_coupled_grids(reference,wing_at(-h),hubs_at(-h),time - h)
    for s in eachindex(grids)
        difference = (plus[s] - minus[s]) / (2h)
        @test isapprox(analytic[s],difference; rtol=1e-6,atol=1e-6 * maximum(abs,difference))
    end
end
