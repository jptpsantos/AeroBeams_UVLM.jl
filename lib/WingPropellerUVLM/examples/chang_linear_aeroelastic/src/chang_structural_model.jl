# Chang structural model, assembled by the shared WingPropellerUVLM routine
# assemble_wing_propeller_structure (src/aeroelastic/WingPropellerStructure.jl).
#
# The Chang-specific physics is in chang_model_parameters.jl: the tabulated wing
# stiffness and control-volume nodal inertias, and the assumed-mode pylon
# reduction (S_modal, I_cross, S_root, I_root -> SθP_prop, IθαP_prop, SαP_prop, ...).
# Here those values are only passed to the shared assembly.
#
# Wing structural DOF order per node:
#   [u_span, v_chord, w_vertical_down, theta_span, theta_chord, theta_vertical]
# Propeller DOF order:
#   [pitch_about_span, yaw_about_vertical]

"""Wing stiffness of the Chang tables, in the shared (eta, values) format."""
function chang_wing_stiffness(distribution)
    return (;
        EA=(; eta=distribution.eta,values=distribution.EA),
        EI_in_plane=(; eta=distribution.eta,values=distribution.EIz),
        EI_out_of_plane=(; eta=distribution.eta,values=distribution.EIy),
        EI_coupling=(; eta=distribution.eta,values=distribution.EIzy),
        GJ=(; eta=distribution.eta,values=distribution.GJ)
    )
end

"""Wing and propellers of a Chang case, in the format of assemble_wing_propeller_structure."""
function chang_structural_case(parameters)
    wing = (;
        span_nodes=parameters.span_nodes,
        stiffness=chang_wing_stiffness(parameters.wing_stiffness_distribution),
        mass_model=:lumped_nodal,
        inertia=(; spatial_inertia_blocks=parameters.spatial_inertia_node_blocks),
        # Global stiffness-proportional Rayleigh damping C = βK, with β = 2ξ/ω_ref
        damping=(; global_stiffness_coefficient=2parameters.stiffness_damping_ratio / parameters.stiffness_damping_reference_omega),
        # Clamped root
        boundary_conditions=(; constrained_nodes=[1],constrained_local_dofs=collect(1:6))
    )
    # Assumed-mode pylon: first moments and cross inertias from chang_model_parameters.jl
    propellers = [
        (;
            attachment_node=parameters.prop_attach_nodes[index],
            radius=parameters.R_prop,
            mass=parameters.mP_prop,
            spin_inertia=parameters.Ix_prop,
            pitch_inertia=parameters.Inθ_prop,
            yaw_inertia=parameters.Inψ_prop,
            pitch_stiffness=parameters.Kθ_prop,
            yaw_stiffness=parameters.Kψ_prop,
            damping_ratio=parameters.ξ_prop,
            pitch_first_moment=parameters.SθP_prop,
            yaw_first_moment=parameters.SψP_prop,
            pitch_cross_inertia=parameters.IθαP_prop,
            yaw_cross_inertia=parameters.IψγP_prop,
            wing_pitch_first_moment=parameters.SαP_prop,
            wing_yaw_first_moment=parameters.SγP_prop,
            wing_pitch_inertia=parameters.IαP_prop,
            wing_yaw_inertia=parameters.IγP_prop,
            speed_model=:fixed_omega,
            omega_rad_s=parameters.Ω
        )
        for index = 1:parameters.Npropellers
    ]
    operating_condition = (; freestream_speed=parameters.Vinf)
    return (; wing,propellers,operating_condition)
end

function assemble_structural_model(parameters)
    case = chang_structural_case(parameters)
    return assemble_wing_propeller_structure(case.wing,case.propellers,case.operating_condition)
end

"""Sectional stiffness matrix [EA, EIz, EIzy, EIy, GJ] of the Chang tables at a normalized span station."""
chang_constitutive_matrix_at_eta(distribution,eta) =
    beam_constitutive_matrix(chang_wing_stiffness(distribution),eta,[0.0,1.0],1)

"""
    chang_wing_modal_frequencies(structural; number_of_modes=6)

Return the lowest fixed-root, wing-only undamped natural frequencies in hertz.
The propeller/pylon coordinates are intentionally excluded so these values can
be compared with the published isolated-wing modal targets.
"""
function chang_wing_modal_frequencies(structural; number_of_modes::Int=6)
    return [
        mode.frequency_hz for mode in chang_wing_modal_analysis(
            structural;
            number_of_modes
        )
    ]
end

"""
    chang_wing_modal_analysis(structural; number_of_modes=6)

Solve the fixed-root, wing-only eigenproblem and classify every mode from the
dominant strain-energy family. The families follow the structural DOF order:
out-of-plane bending uses `(w_vertical, theta_chord)`, in-plane bending uses
`(v_chord, theta_vertical)`, torsion uses `theta_span`, and axial deformation
uses `u_span`.
"""
function chang_wing_modal_analysis(structural; number_of_modes::Int=6)
    number_of_modes > 0 || throw(ArgumentError("number_of_modes must be positive"))
    ndof = structural.dofs_per_node
    wingFreeDOFs = (ndof+1):size(structural.M_wing,1)
    wingMass = Symmetric(structural.M_wing[wingFreeDOFs,wingFreeDOFs])
    wingStiffness = Symmetric(structural.K_wing[wingFreeDOFs,wingFreeDOFs])
    solution = eigen(wingStiffness,wingMass)
    positive_indices = findall(>(0.0),real.(solution.values))
    positive_indices = positive_indices[sortperm(real.(solution.values[positive_indices]))]
    count = min(number_of_modes,length(positive_indices))

    familyDOFs = (
        out_of_plane=reduce(vcat,(nodeStart .+ [3,5] for nodeStart = 0:ndof:(length(wingFreeDOFs)-ndof))),
        in_plane=reduce(vcat,(nodeStart .+ [2,6] for nodeStart = 0:ndof:(length(wingFreeDOFs)-ndof))),
        torsion=collect(4:ndof:length(wingFreeDOFs)),
        axial=collect(1:ndof:length(wingFreeDOFs))
    )
    stiffnessMatrix = Matrix(wingStiffness)
    familyCounts = Dict(name => 0 for name in keys(familyDOFs))
    modes = NamedTuple[]

    for eigenIndex in positive_indices[1:count]
        shape = solution.vectors[:,eigenIndex]
        family_energies = map(familyDOFs) do indices
            projectedShape = zeros(eltype(shape),length(shape))
            projectedShape[indices] .= shape[indices]
            return max(real(dot(projectedShape,stiffnessMatrix * projectedShape)),0.0)
        end
        familyNames = collect(keys(family_energies))
        familyValues = collect(values(family_energies))
        family = familyNames[argmax(familyValues)]
        familyCounts[family] += 1
        push!(
            modes,
            (;
                frequency_hz=sqrt(real(solution.values[eigenIndex])) / (2π),
                family,
                family_order=familyCounts[family],
                family_energies
            )
        )
    end

    return modes
end

function chang_structural_diagnostics(structural)
    mass_symmetry_error = norm(structural.M - structural.M',Inf) /
                          max(norm(structural.M,Inf),1.0)
    stiffness_symmetry_error = norm(structural.K - structural.K',Inf) /
                               max(norm(structural.K,Inf),1.0)
    minimum_mass_eigenvalue = minimum(eigvals(Symmetric(structural.M)))
    minimum_stiffness_eigenvalue = minimum(eigvals(Symmetric(structural.K)))
    dampingSymmetricPart = 0.5 .* (structural.C .+ structural.C')
    return (;
        mass_symmetry_error,
        stiffness_symmetry_error,
        minimum_mass_eigenvalue,
        minimum_stiffness_eigenvalue,
        damping_symmetric_part_norm=norm(dampingSymmetricPart,Inf),
        wing_modal_frequencies_hz=chang_wing_modal_frequencies(structural)
    )
end
