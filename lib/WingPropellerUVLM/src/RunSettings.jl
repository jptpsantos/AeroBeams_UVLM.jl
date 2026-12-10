# Run-script settings: a parameter left as `nothing` keeps the case-file value.

"""Settings that were given, without the ones left as `nothing`."""
given_settings(settings) = (; (key => value for (key,value) in pairs(settings) if !isnothing(value))...)

"""
    override_settings(settings; section=(; key=value, ...), ...)

Merge the given values into the sections of the nested case `settings`; a value
left as `nothing` keeps the case-file value. A given `segment_core_factor` or
`chord_core_factor` without a `core_radius_m` selects the factor law of the
finite core (`core_radius_m = nothing`).
"""
function override_settings(settings::NamedTuple; sections...)
    for (name,values) in pairs(sections)
        values = given_settings(values)
        if !haskey(values,:core_radius_m) &&
           (haskey(values,:segment_core_factor) || haskey(values,:chord_core_factor))
            values = merge(values,(; core_radius_m=nothing))
        end
        settings = merge(settings,NamedTuple{(name,)}((merge(getproperty(settings,name),values),)))
    end
    return settings
end
