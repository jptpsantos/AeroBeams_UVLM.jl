# Structural regression for the Chang V-g-f model. Run from the repository root:
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/chang_eigenvalue/validation/verify_structure.jl
# SI units. No UVLM time march or external model files are required.

using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "ChangEigenvalueModel.jl"))
include(joinpath(@__DIR__, "..", "..", "..", "examples", "wing_propeller_aeroelastic",
    "src", "WingPropellerAeroelastic.jl"))
import .WingPropellerAeroelastic as TD

@testset "Chang wing inertia and physical chord rotation" begin
    for Ne in (20, 30, 60)
        model = create_chang_eigenvalue_model(; numberOfElements=Ne, propellerSpanFractions=Float64[])
        M, K, C = assemble_structural_matrices(model, 0.0)
        @test size(M) == (6Ne, 6Ne)
        @test issymmetric(M) && isposdef(M)
        @test issymmetric(K) && isposdef(K)
        @test iszero(C)
        # Totals independently calculated from Wing Construction, rows 4–19.
        # The (3,4) and (1,5) entries are m*yCG and m*zCG, respectively.
        total = sum(M[i:i+5, i:i+5] for i in 1:6:6Ne)
        @test total[1,1] ≈ 177.32851668 atol=1e-7
        @test total[3,4] / total[1,1] ≈ -0.25538683 atol=1e-7
        @test total[1,5] / total[1,1] ≈ -0.00219760 atol=1e-7
        @test total[4,4] ≈ 50.3782932 atol=1e-6
        # A positive physical moment about the chord raises the tip (w down).
        F = zeros(6Ne)
        F[end-1] = 1.0
        @test (K \ F)[end-3] < 0
        if Ne == 30
            f = sqrt.(eigvals(Symmetric(K), Symmetric(M))[1:5]) ./ (2π)
            @test f ≈ [6.59217, 20.79598, 36.31592, 42.76334, 93.04637] atol=2e-5
        end
    end
end

@testset "Chang V-g-f and time-domain structure at matched J" begin
    for (Ne, stations, J) in ((20, [0.83], 1.33), (30, [0.42, 0.83], 1.375634234120869))
        model = create_chang_eigenvalue_model(; numberOfElements=Ne,
            propellerSpanFractions=stations, advanceRatio=J)
        case = TD.create_Chang(; element_count=Ne, propeller_attachment_eta=stations,
            propeller_advance_ratio=J)
        @test getproperty.(model.propellers, :position_node) == getproperty.(case.propellers, :attachment_node)
        for U in (0.0, 85.0, -85.0)
            operating = merge(case.operating_condition, (; freestream_speed=U))
            reference = TD.build_structural_model(merge(case, (; operating_condition=operating)))
            for clamped in (false, true)
                M, K, C = assemble_structural_matrices(model, U; applyRootBC=clamped)
                @test M ≈ (clamped ? reference.M : reference.M_global) rtol=1e-13
                @test K ≈ (clamped ? reference.K : reference.K_global) rtol=1e-13
                @test C ≈ (clamped ? reference.C : reference.C_global) rtol=1e-13
                @test C == -C'
            end
        end
    end
end
