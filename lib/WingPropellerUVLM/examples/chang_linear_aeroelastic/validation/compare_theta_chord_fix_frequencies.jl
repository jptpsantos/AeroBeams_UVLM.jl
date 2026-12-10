# Wind-off frequencies before/after the 2026-12-09 theta_chord sign fix,
# compared with Chang et al. as reproduced in Santos, Marques and Riso
# (VFS Forum 82, 2026), Tables 2 and 3. Single propeller at 83% semispan,
# 30 beam elements, non-rotating propeller (gyroscopic terms excluded).

using LinearAlgebra
using Printf
const EXAMPLE_DIR = normpath(joinpath(@__DIR__,".."))
include(joinpath(EXAMPLE_DIR,"src","ChangAeroelastic.jl"))
using .ChangAeroelastic
using .ChangAeroelastic: build_chang_model_parameters,assemble_chang_structural_model,
    chang_wing_modal_analysis

function single_propeller_config()
    defaults = chang_case_defaults()
    settings = merge(defaults,(
        wing=merge(defaults.wing,(spanwise_panels=30,)),
        propeller=merge(defaults.propeller,(attachment_eta=[0.83],)),
        simulation=merge(defaults.simulation,(impulse_propeller_indices=[1],))))
    return load_chang_configuration(settings; env=Dict{String,String}())
end

function frequencies(config)
    structural = assemble_chang_structural_model(build_chang_model_parameters(config))
    wing = chang_wing_modal_analysis(structural)
    pick(family,order) = wing[findfirst(m -> m.family == family && m.family_order == order,wing)].frequency_hz
    wingHz = [pick(:out_of_plane,1),pick(:in_plane,1),pick(:out_of_plane,2),pick(:torsion,1),pick(:out_of_plane,3)]
    values = eigen(Symmetric(structural.K),Symmetric(structural.M)).values
    coupledHz = sqrt.(sort(filter(v -> v > 0,values))[1:4]) ./ (2pi)
    return wingHz,coupledHz
end

config = single_propeller_config()
wingFixed,coupledFixed = frequencies(config)
Base.include(ChangAeroelastic,joinpath(EXAMPLE_DIR,"legacy",
    "2026-12-09_theta_chord_slope_convention","src","chang_structural_matrices.jl"))
wingLegacy,coupledLegacy = Base.invokelatest(frequencies,config)

err(a,b) = 100 * (a / b - 1)
println("\nTable 2: isolated wing (Hz)")
println("| Mode | Chang [24] | Paper (present) | Legacy element | err % | Corrected | err % |")
println("|---|---|---|---|---|---|---|")
for (k,(label,chang,paper)) in enumerate(zip(["OOP1","IP1","OOP2","T1","OOP3"],
        [6.63,20.93,36.66,43.50,93.31],[6.65,20.82,36.50,42.93,93.65]))
    @printf("| %s | %.2f | %.2f | %.3f | %+.2f | %.3f | %+.2f |\n",label,chang,paper,
        wingLegacy[k],err(wingLegacy[k],chang),wingFixed[k],err(wingFixed[k],chang))
end
println("\nTable 3: wing + propeller, non-rotating (Hz), modes sorted by frequency")
println("| Mode | Chang [24] | Paper (present) | Legacy element | err % | Corrected | err % |")
println("|---|---|---|---|---|---|---|")
for (k,(label,chang,paper)) in enumerate(zip(["OOP1","pylon yaw","pylon pitch","IP1"],
        [5.89,7.95,8.55,19.51],[5.91,7.96,8.46,18.95]))
    @printf("| %s | %.2f | %.2f | %.3f | %+.2f | %.3f | %+.2f |\n",label,chang,paper,
        coupledLegacy[k],err(coupledLegacy[k],chang),coupledFixed[k],err(coupledFixed[k],chang))
end
