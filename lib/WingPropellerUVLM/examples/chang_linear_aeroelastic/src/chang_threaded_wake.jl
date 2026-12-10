# Threaded wake convection for the Chang time marcher.
#
# Same equations as WingPropellerUVLM.advance_wake!: each receiving wake
# vertex is computed by one task, and the order of its source contributions
# is unchanged, so the result is bit-identical to the serial backend.
# commit_chang_wake! uses it when Julia runs with more than one thread
# (start Julia with, e.g., `--threads=4`).

# Each call owns its accumulation variables. Sending panels and circulation
# are read-only.
function wake_vertex_velocity(isurf,I,data)
    (; surfaces,wakes,ref,fs,circulation,additional_velocity,symmetric,
        repeated_points,nwake,surface_id,wake_finite_core,shedding_locations,
        trailing_vortices,xhat,interaction_id,interaction,offsets) = data
    nw,ns = nwake[isurf],size(surfaces[isurf],2)
    if I[1] <= nw && I[2] <= ns
        rc = W.top_left(wakes[isurf][I])
    elseif I[1] == nw + 1 && I[2] <= ns
        rc = W.bottom_left(wakes[isurf][I[1]-1,I[2]])
    elseif I[1] <= nw && I[2] == ns + 1
        rc = W.top_right(wakes[isurf][I[1],I[2]-1])
    else
        rc = W.bottom_right(wakes[isurf][I[1]-1,I[2]-1])
    end

    velocity = W.freestream_velocity(fs)
    velocity += W.rotational_velocity(rc,fs,ref)
    if !isnothing(additional_velocity)
        velocity += additional_velocity(rc)
    end
    for jsurf in eachindex(surfaces)
        if !interaction && interaction_id[isurf] != interaction_id[jsurf]
            continue
        end
        sameSurface = isurf == jsurf
        js = I[2]
        if !sameSurface && haskey(repeated_points,(isurf,I[2]))
            duplicates = repeated_points[(isurf,I[2])]
            index = findfirst(point -> point[1] == jsurf,duplicates)
            if !isnothing(index)
                sameSurface = true
                js = duplicates[index][2]
            end
        end
        gamma = view(circulation,offsets[jsurf]+1:offsets[jsurf+1])
        velocity += W.induced_velocity(rc,surfaces[jsurf],gamma;
            finite_core=surface_id[isurf] != surface_id[jsurf],
            wake_shedding_locations=shedding_locations[jsurf],
            symmetric=symmetric[jsurf],trailing_vortices=false,xhat)
        if sameSurface && I[1] <= nwake[jsurf] + 1
            velocity += W.induced_velocity(CartesianIndex(I[1],js),wakes[jsurf];
                finite_core=wake_finite_core[jsurf] || surface_id[isurf] != surface_id[jsurf],
                symmetric=symmetric[jsurf],nc=nwake[jsurf],
                trailing_vortices=trailing_vortices[jsurf],xhat)
        else
            velocity += W.induced_velocity(rc,wakes[jsurf];
                finite_core=wake_finite_core[jsurf] || surface_id[isurf] != surface_id[jsurf],
                symmetric=symmetric[jsurf],nc=nwake[jsurf],
                trailing_vortices=trailing_vortices[jsurf],xhat)
        end
    end
    return velocity
end

function fill_wake_surface_velocities!(output,isurf,data,Vte)
    ns = size(data.surfaces[isurf],2)
    for j = 1:ns+1
        rc = data.shedding_locations[isurf][j]
        velocity = W.freestream_velocity(data.fs)
        velocity += W.rotational_velocity(rc,data.fs,data.ref)
        if !isnothing(data.additional_velocity)
            velocity += data.additional_velocity(rc)
        end
        if !isnothing(Vte)
            velocity += Vte[isurf][j]
        end
        output[1,j] = velocity
    end
    vertices = CartesianIndices((2:data.nwake[isurf]+1,1:ns+1))
    if Threads.nthreads() > 1 && length(vertices) > 1
        # Dynamic scheduling also works when invoked from a worker task.
        Threads.@threads :dynamic for index = 1:length(vertices)
            I = vertices[index]
            output[I] = wake_vertex_velocity(isurf,I,data)
        end
    else
        for I in vertices
            output[I] = wake_vertex_velocity(isurf,I,data)
        end
    end
    return output
end

"""Evaluate the wake vertex velocities; callbacks must support concurrent reads."""
function threaded_wake_velocities!(system,fs;
    additional_velocity=nothing,
    repeated_points=W.repeated_trailing_edge_points(system.surfaces),
    nwake=system.nwake,interaction_id=system.surface_id,
    interaction::Bool=true)

    offsets = cumsum(vcat(0,length.(system.surfaces)))
    data = (;
        surfaces=system.surfaces,wakes=system.wakes,ref=system.reference[],fs,
        circulation=system.Γ,additional_velocity,symmetric=system.symmetric,
        repeated_points,nwake,surface_id=system.surface_id,
        wake_finite_core=system.wake_finite_core,
        shedding_locations=system.wake_shedding_locations,
        trailing_vortices=system.trailing_vortices,xhat=system.xhat[],
        interaction_id,interaction,offsets
    )
    for isurf in eachindex(system.surfaces)
        fill_wake_surface_velocities!(system.V[isurf],isurf,data,system.Vte)
    end
    return system.V
end

"""Threaded counterpart of `advance_wake!`: convect the wake and shed one row."""
function advance_threaded_wake!(system,fs,dt;
    additional_velocity=nothing,
    repeated_points=W.repeated_trailing_edge_points(system.surfaces),
    nwake=system.nwake,interaction_id=system.surface_id,
    interaction::Bool=true)

    dt > 0 || throw(ArgumentError("dt must be positive"))
    length(nwake) == length(system.surfaces) || throw(DimensionMismatch(
        "nwake must contain one active-row count per surface"))
    all((0 .<= nwake) .& (nwake .<= size.(system.wakes,1))) ||
        throw(ArgumentError("active wake rows must lie within allocated capacity"))
    system.freestream[] = fs
    system.nwake .= nwake
    threaded_wake_velocities!(system,fs;
        additional_velocity,repeated_points,nwake,interaction_id,interaction)
    W.shed_wake!(system.wakes,system.wake_shedding_locations,system.V,
        dt,system.surfaces,system.Γ,nwake)
    return system
end
