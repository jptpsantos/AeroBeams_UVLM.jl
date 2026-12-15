module AeroBeamsCoupling

using LinearAlgebra
import AeroBeams as AB

export prepare_structural_problem!,set_nodal_wrench!,structural_checkpoint,restore_structural_checkpoint!
export SectionMap,create_SectionMap,section_points!,section_loads!,wm_spatial_angular_kinematics

"""
    SectionMap

Rigid-section map between the beam nodes and the spanwise stations of a vortex
lattice. Station `j` follows the nodes `nodes[j]` with the weights `weights[j]`,
which sum to one. With the offset `o` of a section point from its node, rotated
with the node, the lattice point, its velocity and the nodal loads are

    x = Σ w (r + o),    ẋ = Σ w (ṙ + ω × o),    F = Σ w f,    M = Σ w o × f.

The loads are the transpose of the motion map, so they do the same virtual work
as the vertex forces. With one node per station (identity weights) this is the
one-strip-per-node map of SHARPy.
"""
struct SectionMap
    nodes::Vector{Vector{Int}}
    weights::Vector{Vector{Float64}}
    node_count::Int
end

"""Build a `SectionMap` from a station-by-node weight matrix; zero weights are dropped."""
function create_SectionMap(weights::AbstractMatrix)
    nodes = [findall(!iszero,view(weights,j,:)) for j in axes(weights,1)]
    values = [Float64[weights[j,node] for node in nodes[j]] for j in axes(weights,1)]
    return SectionMap(nodes,values,size(weights,2))
end

"""
    section_points!(grid, map, point)

Fill `grid[:,k,j] = Σ w point(k,j,node)` over the nodes of station `j`.
`point(k,j,node)` is chordwise point `k` of station `j` carried by `node`: its
position `r + o` for the lattice grid, or its velocity `ṙ + ω × o` for the
vertex velocities.
"""
function section_points!(grid,map::SectionMap,point)
    size(grid,1) == 3 && size(grid,3) == length(map.nodes) ||
        throw(DimensionMismatch("The grid must have one spanwise station per map station"))
    fill!(grid,0)
    for j in eachindex(map.nodes),entry in eachindex(map.nodes[j])
        node,weight = map.nodes[j][entry],map.weights[j][entry]
        for k in axes(grid,2)
            x = point(k,j,node)
            for d = 1:3
                grid[d,k,j] += weight * x[d]
            end
        end
    end
    return grid
end

"""
    section_loads!(nodal_loads, map, force, arm, chordwise_count)

Fill the 6-by-node wrenches `[F; M]` with `F = Σ w f` and `M = Σ w o × f`, the
transpose of `section_points!`. `force(k,j)` is the force at chordwise point `k`
of station `j` and `arm(k,j,node)` is its offset `o` from `node`, in the basis
of the nodal loads.
"""
function section_loads!(nodal_loads,map::SectionMap,force,arm,chordwise_count)
    size(nodal_loads) == (6,map.node_count) ||
        throw(DimensionMismatch("Nodal loads must be 6 by the map node count"))
    fill!(nodal_loads,0)
    for j in eachindex(map.nodes),k = 1:chordwise_count
        f = force(k,j)
        for entry in eachindex(map.nodes[j])
            node,weight = map.nodes[j][entry],map.weights[j][entry]
            moment = cross(arm(k,j,node),f)
            for d = 1:3
                nodal_loads[d,node] += weight * f[d]
                nodal_loads[d+3,node] += weight * moment[d]
            end
        end
    end
    return nodal_loads
end

_vee_skew(A) = [A[3,2] - A[2,3],A[1,3] - A[3,1],
    A[2,1] - A[1,2]] ./ 2

"""Spatial angular velocity/acceleration of an exact WM rotation.

`pdot` and `pddot` are parameter rates, not angular vectors. Differentiating
R(p) gives omega=vee(Rdot*R') and alpha=vee(Rddot*R'+Rdot*Rdot').
"""
function wm_spatial_angular_kinematics(p,pdot,pddot)
    R = AB.rotation_tensor_WM(p)
    rotationPath = t -> vec(AB.rotation_tensor_WM(
        p .+ t .* pdot .+ (t^2 / 2) .* pddot))
    Rdot = reshape(AB.ForwardDiff.derivative(rotationPath,0.0),3,3)
    Rddot = reshape(AB.ForwardDiff.derivative(
            t -> AB.ForwardDiff.derivative(rotationPath,t),0.0),3,3)
    omega = _vee_skew(Rdot * R')
    alpha = _vee_skew(Rddot * R' + Rdot * Rdot')
    return (; omega,alpha)
end

"""Prepare the v1 prescribed-data caches before a custom partitioned time loop."""
function prepare_structural_problem!(problem)
    AB.precompute_motion_basis_A!(problem)
    AB.precompute_BCs_history!(problem)
    AB.precompute_distributed_loads!(problem)
    AB.precompute_flap_deflection!(problem)
    AB.update_motion_basis_A!(problem,1)
    AB.update_BCs_state!(problem,1)
    return problem
end

"""Set a six-component dead wrench in basis A on the active nodal BC.

Update both prescribed functions and current state. A steady solve may rebuild
the prescribed histories; a partitioned trial instead consumes the current BC
state without reading a stale precomputed time sample.
"""
function set_nodal_wrench!(bc,wrench,time)
    length(wrench) == 6 || throw(DimensionMismatch("A nodal wrench has six components"))
    all(isfinite,wrench) || throw(ArgumentError("Nonfinite nodal wrench"))
    loadTypes = (:F1A,:F2A,:F3A,:M1A,:M2A,:M3A)
    values = Function[bc.definition.values...]
    for (i,type) in enumerate(loadTypes)
        index = findfirst(==(type),bc.definition.types)
        isnothing(index) && throw(ArgumentError("Nodal load BC is missing $type"))
        value = Float64(wrench[i])
        loadFunction = let value=value
            t -> value
        end
        values[index] = loadFunction
        bc.loadFuns.deadLoadsOnAofTime[i] = loadFunction
    end
    definition = bc.definition
    bc.definition = AB.BCDefinition(definition.name,definition.beam,definition.node,
        definition.types,values,definition.toBeTrimmed)
    AB.update_BC_state!(bc,Float64(time))
    return bc
end

"""Checkpoint mutable structural trial data without copying prescribed histories.

The current Pazy/Chang adapters do not support hinge-axis constraints. Keeping
the original model graph preserves the beam/element/BC aliases and avoids
copying all accepted solution history on every physical step.
"""
function structural_checkpoint(problem)
    isempty(problem.model.hingeAxisConstraints) || throw(ArgumentError(
        "Structural trial checkpoints require a model without hinge-axis constraints"))
    elements = problem.model.assemblyData.elements
    nodes = problem.model.assemblyData.specialNodes
    return (; systemArrays=deepcopy(problem.systemArrays),
        systemSolver=deepcopy(problem.systemSolver),timeState=deepcopy(problem.time.state),
        elementStates=[copy(e.state) for e in elements],
        elementCaches=[deepcopy(e.stateCache) for e in elements],
        nodeStates=[copy(node.state) for node in nodes],
        motionState=deepcopy(problem.model.kinematicsBasisA.state),
        BCs=[(; definition=bc.definition,loadFuns=deepcopy(bc.loadFuns),
            state=deepcopy(bc.state),stateCache=deepcopy(bc.stateCache)) for bc in problem.model.BCs])
end

function restore_structural_checkpoint!(problem,checkpoint)
    problem.systemArrays = checkpoint.systemArrays
    problem.systemSolver = checkpoint.systemSolver
    for field in fieldnames(typeof(problem.time.state))
        setfield!(problem.time.state,field,getfield(checkpoint.timeState,field))
    end
    for (element,state,cache) in zip(problem.model.assemblyData.elements,
        checkpoint.elementStates,checkpoint.elementCaches)
        element.state = state
        element.stateCache = cache
    end
    for (node,state) in zip(problem.model.assemblyData.specialNodes,checkpoint.nodeStates)
        node.state = state
    end
    for field in fieldnames(typeof(checkpoint.motionState))
        getfield(problem.model.kinematicsBasisA.state,field) .= getfield(checkpoint.motionState,field)
    end
    for (bc,saved) in zip(problem.model.BCs,checkpoint.BCs)
        # Keep the BC identities referenced by special nodes, and its active beam.
        bc.definition = saved.definition
        bc.loadFuns = saved.loadFuns
        bc.state = saved.state
        bc.stateCache = saved.stateCache
    end
    return problem
end

end
