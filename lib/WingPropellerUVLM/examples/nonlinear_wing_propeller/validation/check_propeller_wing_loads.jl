# Propeller loads acting on the wing: transfer and static wing torsion/bending.
#
# 1. A rotor wrench built from blade vertex forces is transferred to the wing
#    attachment node as [F; M_hub + (r_hub - r_EA) x F] (all supports), the same
#    rule as chang_linear_aeroelastic (assemble_structural_aero_load!).
# 2. The nonlinear static wing response (bending, torsion, in-plane) under that
#    wrench reproduces the linear Chang solution K \ F, for all three supports.
using Test,LinearAlgebra,Random
include(joinpath(@__DIR__,"support_tools.jl"))

"""Blade vertex forces whose resultant is a prescribed hub force and moment."""
function hub_wrench_forces(points,surfaces,hub,force,moment)
    # Least-norm vertex forces f_i with sum f_i = F and sum (r_i - hub) x f_i = M.
    pts = [p for s in surfaces for p in points[s]]
    A = zeros(6,3length(pts))
    for (i,r) in enumerate(pts)
        A[1:3,3i-2:3i] .= Matrix{Float64}(I,3,3)
        d = r - hub
        A[4:6,3i-2:3i] .= [0.0 -d[3] d[2]; d[3] 0.0 -d[1]; -d[2] d[1] 0.0]
    end
    f = A \ vcat(force,moment)
    forces = [map(_ -> zeros(3),surface) for surface in points]
    k = 0
    for s in surfaces,i in eachindex(points[s])
        k += 1
        forces[s][i] = f[3k-2:3k]
    end
    return forces
end

# Chang S coordinates [span, chord, down] of a U rotation vector / moment. Since the
# 2026-12-09 element fix (THETA_CHORD_SIGN_FIX.md) every Chang rotation is a physical
# right-hand rotation, so both map with R_U_S like translations and forces.
s_rotation(φ) = R_U_S' * φ
s_moment(M) = R_U_S' * M

vortex_points(grids) =[CA.UVLM.imperial_nodal_positions(CA.UVLM.grid_to_surface_panels(g)[3]) for g in grids]

# Hub wrench in U = [downstream, span, up]: thrust (-x), normal force (+z),
# side force, and hub pitch/yaw moments of a few hundred N m.
const HUB_FORCE = [-300.0,40.0,150.0]
const HUB_MOMENT = [25.0,-120.0,80.0]
rows = Any[]

@testset "Propeller loads acting on the wing" begin
    for support in (:reduced,:rigid_pylon,:beam_pylon)
        cp = create_NonlinearWingPropellerProblem(support_config(support))
        p = cp.reference.parameters
        poses = CA._aero_wing_poses(cp)
        node = p.prop_attach_nodes[1]
        if support == :beam_pylon
            hubs = CA.pylon_hub_poses(cp.wing.problem,cp.wing.pylon_tip_nodes)
            grids,geometry = CA.pylon_coupled_grids(cp.reference,poses,hubs,0.0)
            points = vortex_points(grids)
            hub = geometry.hubs[1]
            forces = hub_wrench_forces(points,geometry.propeller_surfaces[1],hub,HUB_FORCE,HUB_MOMENT)
            mapped = CA.pylon_aerodynamic_loads(cp.reference,poses,hubs,0.0,forces,points; geometry)
            @test mapped.pylon_loads[:,1] ≈ vcat(HUB_FORCE,HUB_MOMENT) atol = 1e-8
            # The wing receives the rotor only through the pylon beam joint.
            @test norm(mapped.wing_loads) ≈ 0 atol = 1e-12
            wing_loads = zeros(6,cp.wing.node_count)
            wing_loads[:,cp.wing.pylon_tip_nodes[1]] .= mapped.pylon_loads[:,1]
            rotor_loads = Float64[]
        else
            grids,geometry = CA.coupled_grids(cp.reference,poses,cp.eta,0.0)
            points = vortex_points(grids)
            hub,pivot = geometry.hubs[1],geometry.pivots[1]
            @test hub ≈ pivot + [-p.L_pylon,0.0,0.0] atol = 1e-12
            forces = hub_wrench_forces(points,geometry.propeller_surfaces[1],hub,HUB_FORCE,HUB_MOMENT)
            mapped = CA.aerodynamic_loads(cp.reference,poses,cp.eta,0.0,forces,points; geometry)
            # Rule of the linear model: full force, hub moment transported to the elastic axis.
            expected = vcat(HUB_FORCE,HUB_MOMENT + cross(hub - pivot,HUB_FORCE))
            @test mapped.wing_loads[:,node] ≈ expected atol = 1e-8
            @test norm(mapped.wing_loads[:,setdiff(1:end,node)]) ≈ 0 atol = 1e-12
            # Torsion (about span, U y) gets the normal-force arm L*F_z.
            @test mapped.wing_loads[5,node] ≈ HUB_MOMENT[2] + p.L_pylon * HUB_FORCE[3] atol = 1e-8
            center = geometry.centers[1]
            arm = hub - center
            @test mapped.rotor_loads ≈ [dot(geometry.pitch_axes[1],HUB_MOMENT + cross(arm,HUB_FORCE)),
                dot(geometry.yaw_axes[1],HUB_MOMENT + cross(arm,HUB_FORCE))] atol = 1e-8
            wing_loads,rotor_loads = mapped.wing_loads,mapped.rotor_loads
        end

        # Linear reference: Chang wing + this support's linear blocks, S axes.
        # The beam pylon is compared with the reduced-support linear model
        # (same wing wrench).
        linearRotor = support == :beam_pylon ? create_NonlinearWingPropellerProblem(support_config(:reduced)) : cp
        model = linear_support_model(linearRotor)
        M_EA = HUB_MOMENT + cross([-p.L_pylon,0.0,0.0],HUB_FORCE)
        nodeLoad = vcat(R_U_S' * HUB_FORCE,s_moment(M_EA))
        F = zeros(model.NDOF + 2)
        F[p.ndof*(node-1) .+ (1:6)] .= nodeLoad
        if support != :beam_pylon
            F[model.NDOF+1:end] .= rotor_loads
        else
            # Reduced-support generalized loads of the same hub wrench.
            g = CA.coupled_grids(linearRotor.reference,poses,zeros(2),0.0)[2]
            a = [-p.L_pylon * linearRotor.reference.config.aerodynamic.hub_load_arm_factor,0.0,0.0]
            F[model.NDOF+1:end] .= [dot(g.pitch_axes[1],HUB_MOMENT + cross(a,HUB_FORCE)),
                dot(g.yaw_axes[1],HUB_MOMENT + cross(a,HUB_FORCE))]
        end
        x = model.K \ F[p.ndof+1:end]
        linearTip = x[end-2-5:end-2]          # last wing node, S = [span, chord, down, θspan, θchord, θdown]
        linearNode = x[p.ndof*(node-2) .+ (1:6)]

        static_solve!(cp,wing_loads,rotor_loads)
        d = wing_node_deflections(cp)
        tip = cp.wing.wing_node_count
        nonlinearTip = vcat(R_U_S' * d.u[:,tip],s_rotation(d.theta[:,tip]))
        nonlinearNode = vcat(R_U_S' * d.u[:,node],s_rotation(d.theta[:,node]))
        labels = ("tip down (bending) [m]","tip twist [rad]","tip in-plane [m]",
            "attachment twist [rad]","pylon pitch [rad]","pylon yaw [rad]")
        nonlinearAngles = support_angles(cp)
        linearAngles = x[end-1:end]
        values = ((linearTip[3],nonlinearTip[3]),(linearTip[4],nonlinearTip[4]),
            (linearTip[2],nonlinearTip[2]),(linearNode[4],nonlinearNode[4]),
            (linearAngles[1],nonlinearAngles[1]),(linearAngles[2],nonlinearAngles[2]))
        for (label,(l,n)) in zip(labels,values)
            push!(rows,(; support,label,linear=l,nonlinear=n,difference_percent=100 * (n / l - 1)))
        end
        # Wing bending/torsion: same wing wrench; the AeroBeams and Chang wings
        # differ by < 1% in their modes (compare_wing_modes.jl).
        @test nonlinearTip[3] ≈ linearTip[3] rtol = 0.02
        @test nonlinearTip[4] ≈ linearTip[4] rtol = 0.02
        @test nonlinearNode[4] ≈ linearNode[4] rtol = 0.02
        if support != :beam_pylon
            @test nonlinearAngles ≈ linearAngles rtol = 0.02
        end
    end
end

println("\nStatic wing response to the hub wrench F=$HUB_FORCE N, M=$HUB_MOMENT N m (U axes)")
println(rpad("support",13),rpad("quantity",26),lpad("linear Chang",14),lpad("nonlinear",14),lpad("diff %",9))
for r in rows
    println(rpad(String(r.support),13),rpad(r.label,26),lpad(round(r.linear; sigdigits=5),14),
        lpad(round(r.nonlinear; sigdigits=5),14),lpad(round(r.difference_percent; digits=2),9))
end
