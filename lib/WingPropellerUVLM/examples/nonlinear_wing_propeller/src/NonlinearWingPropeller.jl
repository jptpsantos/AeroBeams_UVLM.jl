module NonlinearWingPropeller

using LinearAlgebra
using SparseArrays
using DelimitedFiles
using StaticArrays: SVector

# Resolve the two checked-out packages in the coupled-examples environment.
const REPOSITORY_ROOT = rstrip(normpath(joinpath(@__DIR__,"..","..","..","..","..")),('/','\\'))
const UVLM_ROOT = rstrip(normpath(joinpath(@__DIR__,"..","..","..")),('/','\\'))
const COUPLED_ENVIRONMENT = rstrip(normpath(joinpath(@__DIR__,"..","..")),('/','\\'))
COUPLED_ENVIRONMENT in LOAD_PATH || pushfirst!(LOAD_PATH,COUPLED_ENVIRONMENT)
import AeroBeams as AB
import AeroBeams: solve!
import WingPropellerUVLM as UVLM
import ForwardDiff
include(joinpath(@__DIR__,"..","..","AeroBeamsCoupling.jl"))
using .AeroBeamsCoupling

# Chang reference data owned by this project; chang_linear_aeroelastic is not loaded.
include(joinpath(@__DIR__,"ChangReference.jl"))
const Chang = ChangReference

# Pazy wing with a windmilling propeller: Bohnisch-type, practical or Xu-scaled rotor,
# and the isolated whirl screening of the mount.
include("PropellerScaling.jl")
include("PazyRotor.jl")
include("PazyReference.jl")
include("WhirlScreening.jl")

include("AeroBeamsWing.jl")
include("PazyWing.jl")
# Xu and Bohnisch cases of wing_propeller_aeroelastic on the nonlinear wing.
include("LinearCaseWing.jl")
include("BeamPylon.jl")
include("ReducedRotor.jl")
include("TipRotor.jl")
include("RigidPylon.jl")
include("AerodynamicInterface.jl")
include("CoupledSolver.jl")
include("Studies.jl")

export reference_parameters,
    NonlinearWingPropellerProblem,create_NonlinearWingPropellerProblem,solve!,
    save_nonlinear_wing_propeller,initialize_mean_equilibrium!,
    ReducedRotor,TipRotor,rotor_mechanics,rigid_pylon_properties,rigid_pylon_rotor,coupled_grids,aerodynamic_loads,
    build_wing,wing_node_poses,wing_node_parameters,wing_node_motion,
    xu_parent_data,scale_xu_propeller,windmilling_beta75_deg,propeller_similarity_groups,
    PAZY_BOHNISCH_BLADE,PAZY_PRACTICAL_BLADE,PAZY_NACELLE_PARTS,PAZY_MOUNT_STIFFNESS_NM_PER_RAD,BOHNISCH_NACELLE,
    bohnisch_nacelle,component_nacelle,PAZY_TRIM_CSV,PAZY_TRIM_HEADER,pazy_blade_grid_angles,
    helix_angle_75_deg,practical_design_beta75_deg,pazy_rotor_numerics,pazy_trim_key,pazy_trim_row_matches,
    pazy_windmilling_table,windmilling_advance_ratio,pazy_operating_point,
    houbolt_reed_derivatives,isolated_whirl_matrix,isolated_whirl_eigenvalues,isolated_whirl_mode,
    pazy_speed_range,isolated_whirl_speed,
    mount_frequency_for_whirl_speed,gyroscopic_whirl_frequencies,zero_crossing_frequency,
    PazyReferenceModel,resolve_pazy_config,build_pazy_reference,pazy_wing_sections,beam_pylon_nacelle,
    LinearCaseReferenceModel,linear_case_settings,build_linear_case_reference,linear_case_wing_sections,
    run_speed_sweep,perturbation_growth_rate

end
