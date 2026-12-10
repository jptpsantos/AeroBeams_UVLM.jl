# Nonlinear AeroBeams Chang wing–propeller response.
# Edit chang_aerobeams_case.jl for the case, numerical controls, and output.

if !isdefined(@__MODULE__,:ChangAeroBeams)
    include(joinpath(@__DIR__,"src","ChangAeroBeams.jl"))
end
using .ChangAeroBeams

configuration = chang_aerobeams_defaults()
chang_aerobeams = solve!(create_ChangAeroBeamsProblem(configuration))
