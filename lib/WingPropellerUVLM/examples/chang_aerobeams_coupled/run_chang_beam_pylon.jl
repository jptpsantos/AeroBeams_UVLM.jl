# Same case as run_chang_aerobeams.jl with the pylon modelled as an AeroBeams beam.
# Edit chang_aerobeams_case.jl for every other setting (support can also be set there).

if !isdefined(@__MODULE__,:ChangAeroBeams)
    include(joinpath(@__DIR__,"src","ChangAeroBeams.jl"))
end
using .ChangAeroBeams

base = chang_aerobeams_defaults()
configuration = merge(base,(
    solver=merge(base.solver,(support=:beam_pylon,)),
    output=merge(base.output,(label="chang_aerobeams_beam_pylon",))))
chang_beam_pylon = solve!(create_ChangAeroBeamsProblem(configuration))
