# Port check: the state matrix of ChangEigenvalueModel.jl against the original files.
#
# The original model (main_vgf_chang.jl and the files it includes, in
# originalModelFolder) is loaded into a separate module with the four corrections
# applied as text edits; Z(U) of both is compared at a few airspeeds, for the
# machCorrection :fixed (corrections 1-3) and :local (corrections 1-4).
# Supply the same bare-wing M and K to the external model in memory. This
# isolates the independent pylon and aerodynamic assembly. The wing itself
# is tested separately in verify_structure.jl. No external files are changed.
#
# Run from the repository root:
#   julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/chang_eigenvalue/validation/compare_with_original.jl

using LinearAlgebra, Printf
include(joinpath(@__DIR__, "..", "ChangEigenvalueModel.jl"))

# Parameters
originalModelFolder = raw"c:\Users\Acer\Documents\João Tavares\Doutorado EESC\Models\Wing + Propeller\Chang_VFS\wing_prop"
speeds = [10.0, 50.0, 77.0, 100.0]     # m/s
tolerance = 1e-10                      # relative difference of Z allowed

"""Replace each pattern of `pairs` in `source`, which must contain it."""
function edited(source, pairs)
    for (old, new) in pairs
        occursin(old, source) || error("pattern not found in the original: $old")
        source = replace(source, old => new)
    end
    return source
end

# Correction 1: gyroscopic wing blocks with the sign of the propeller block
gyroscopic(s) = edited(s, ["Hs_W[node_dofs, prop_dofs] .= Hlocal" => "Hs_W[node_dofs, prop_dofs] .= -Hlocal",
    "Ds_P[prop_dofs, node_dofs] .= -Hlocal'" => "Ds_P[prop_dofs, node_dofs] .= Hlocal'",
    "Cs_W[node_dofs, node_dofs] .+= Cwing_gyro" => "Cs_W[node_dofs, node_dofs] .-= Cwing_gyro"])
# Correction 2: side force on u (row 1); lateral velocity and acceleration of u enter as −u̇/U
function side_force(s)
    for m in ("P2_local", "P4_local", "Da_p_local", "Ba_p_local")
        s = replace(s, Regex("($(m)\\[\\d), 2\\] = (.*)") => SubstitutionString("\\1, 1] = -(\\2)"))
    end
    for m in ("P1_local", "P2_local", "P3_local", "P4_local", "P5_local", "P6_local")
        s = replace(s, "$(m)[2, " => "$(m)[1, ")
    end
    return s
end
# Correction 3: Peters inflow coupling with the nodal length
inflow(s) = edited(s, ["Woe[3, j] = le *" => "Woe[3, j] = L_node_new[i] *",
    "Woe[4, j] = -le *" => "Woe[4, j] = -L_node_new[i] *"])
# Correction 4: local helical Mach number
local_mach(s) = edited(s, ["comp_factor = 2 + A_P * sqrt(1 - 0.75)" =>
        "comp_factor(x) = 2 + A_P * sqrt(1 - min(Mach^2 * (1 + x^2 / μ^2), 0.75))",
    "sqrt(μ^2 + x^2) * comp_factor)" => "sqrt(μ^2 + x^2) * comp_factor(x))"])

"""Module with the original model, the structural and aerodynamic files passed through the given edits."""
function load_original(model, aeroEdit)
    original = Module(:Original)
    Core.eval(original, :(using LinearAlgebra, QuadGK, SpecialFunctions, FastGaussQuadrature, Hungarian))
    Base.include(original, joinpath(originalModelFolder, "Utilities_corrected.jl"))
    structural = read(joinpath(originalModelFolder, "corrected_structural_matrices_multi_prop_2.jl"), String)
    # Replace only the original's bare-wing assembly. Keep its own attachment,
    # gyroscopic, root elimination and state-space calculations.
    Core.eval(original, :(const wingMass = $(model.wingMass)))
    Core.eval(original, :(const wingStiffness = $(model.wingStiffness)))
    firstWing = first(findfirst("Ks_W = zeros", structural))
    firstMount = first(findfirst("Ms_P = zeros", structural))
    structural = structural[1:firstWing-1] * """
        Ks_W = copy(wingStiffness)
        Ms_W = copy(wingMass)
        Cs_W = zeros(Float64, NDOF, NDOF)
        """ * structural[firstMount:end]
    include_string(original, gyroscopic(structural))
    include_string(original, aeroEdit(read(joinpath(originalModelFolder, "state_space_aeroelastic_corrected_multi_prop.jl"), String)))
    source = read(joinpath(originalModelFolder, "main_vgf_chang.jl"), String)
    cut(from, to) = source[first(findfirst(from, source)):first(findfirst(to, source))-1]
    source = edited(source, ["slug_to_kg = 14.5939" => "slug_to_kg = 14.5939029372064"])
    include_string(original, cut("function interpolate_1d", "@time begin"))
    redirect_stdout(devnull) do
        include_string(original, cut("# --- 1. Global Parameters", "# --- 5. Pre-Analysis"))
    end
    return original
end

for (machCorrection, aeroEdit) in ((:fixed, s -> inflow(side_force(s))), (:local, s -> local_mach(inflow(side_force(s)))))
    model = create_chang_eigenvalue_model(; propellerSpanFractions=[0.42, 0.83], advanceRatio=1.29, machCorrection)
    original = load_original(model, aeroEdit)
    # The original's globals are newer than this loop: read them in the latest world.
    propellers = Base.invokelatest(getglobal, original, :all_propellers)
    original_state_space = Base.invokelatest(getglobal, original, :state_space)
    @printf("machCorrection = :%s\n", machCorrection)
    for U in [0.0; speeds]
        matrices = assemble_structural_matrices(model, U)
        reference = Base.invokelatest(original_state_space, U, propellers; get_structural_matrices=true)
        for (name, A, B) in zip((:M, :K, :C), matrices, reference)
            isapprox(A, B; rtol=tolerance) || error("$name differs at U = $U")
        end
        iszero(U) && continue
        Z = state_space(model, U)
        Zo = Base.invokelatest(original_state_space, U, propellers)
        difference = norm(Z - Zo) / norm(Zo)
        @printf("  U = %5.1f m/s: size %d, relative difference of Z %.1e %s\n", U, size(Z, 1), difference,
            difference <= tolerance ? "ok" : "DIFFERENT")
        difference <= tolerance || error("the port differs from the original with the corrections at U = $U")
    end
end
