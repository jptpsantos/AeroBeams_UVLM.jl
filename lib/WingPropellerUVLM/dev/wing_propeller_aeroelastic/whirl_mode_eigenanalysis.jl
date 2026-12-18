# In-vacuo whirl modes of the run_case.jl Chang structural model (no aerodynamics):
# non-rotating and at the windmilling RPM, for the twin configuration and for each
# propeller alone. Shows how far apart the backward-whirl modes of the two
# propellers are and how much each propeller moves in the other's mode.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM lib/WingPropellerUVLM/dev/wing_propeller_aeroelastic/whirl_mode_eigenanalysis.jl

include(joinpath(@__DIR__,"..","..","examples","wing_propeller_aeroelastic","src","WingPropellerAeroelastic.jl"))
using .WingPropellerAeroelastic
using LinearAlgebra,Printf

caseName = :chang
freestreamSpeed = 85.0                 # sets the windmilling RPM (constant advance ratio)
operatingCondition = :windmilling
configurations = [[0.42,0.83],[0.42],[0.83]]
elementCounts = [30,100]               # 100 places the nodes exactly at η = 0.42 and 0.83
frequencyBand = (0.5,20.0)             # Hz
minimumPylonShare = 0.10               # kinetic-energy share of the pylon DOFs to list a mode

function structural_case(eta,elements)
    parameters = override_settings(reference_parameters(caseName);
        simulation=(; freestream_speed_mps=freestreamSpeed))
    case = create_case(caseName,parameters;element_count=elements,
        propeller_attachment_eta=eta,operating_condition=operatingCondition)
    return case,build_structural_model(case)
end

"""Modes of M q̈ + C q̇ + K q = 0 with pylon content: frequency, damping, pylon amplitudes."""
function pylon_modes(structural;rotating=true)
    M,K = structural.M,structural.K
    C = rotating ? structural.C : (structural.C + structural.C')/2   # drop the skew (gyroscopic) part
    n = size(M,1)
    A = [zeros(n,n) I; -(M\K) -(M\C)]
    E = eigen(A)
    w = structural.ndof_wing_free
    p = structural.ndof_propeller_free ÷ 2
    modes = []
    for k in eachindex(E.values)
        f = imag(E.values[k])/2π
        frequencyBand[1] <= f <= frequencyBand[2] || continue
        φ = E.vectors[1:n,k]
        energy = real(φ'*M*φ)
        pylonDOFs = (w+1):n
        share = real(φ[pylonDOFs]'*M[pylonDOFs,pylonDOFs]*φ[pylonDOFs])/energy
        share >= minimumPylonShare || continue
        amplitude = [norm(φ[w+2i-1:w+2i]) for i in 1:p]
        phase = [rad2deg(angle(φ[w+2i]/φ[w+2i-1])) for i in 1:p]   # yaw relative to pitch
        push!(modes,(f=f,ζ=-real(E.values[k])/abs(E.values[k]),share=share,
            amplitude=amplitude ./ maximum(amplitude),phase=phase))
    end
    return sort(modes;by=m -> m.f)
end

for elements in elementCounts, eta in configurations
    case,structural = structural_case(eta,elements)
    span = 7.5
    nodes = getproperty.(case.propellers,:attachment_node)
    stations = round.((nodes .- 1) ./ elements;digits=3)
    rpm = round.(structural.angular_speeds .* 60 ./ 2π;digits=1)
    println("\n=== η requested $(eta), $(elements) elements: nodes $(nodes) (η = $(stations)), RPM $(rpm)")
    for rotating in (false,true)
        println(rotating ? "  rotating (gyroscopic):" : "  non-rotating:")
        for m in pylon_modes(structural;rotating)
            amplitudes = join([@sprintf("P%d %.2f",i,a) for (i,a) in enumerate(m.amplitude)],", ")
            phases = join([@sprintf("P%d %+4.0f°",i,ph) for (i,ph) in enumerate(m.phase)],", ")
            @printf("    %6.3f Hz  pylon energy %3.0f%%  amplitudes %s  yaw-pitch phase %s\n",
                m.f,100m.share,amplitudes,phases)
        end
    end
end
