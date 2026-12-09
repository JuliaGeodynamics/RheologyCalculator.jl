"""
    RheologyCalculator

Build and solve local rheological models assembled from viscous, elastic, and
plastic elements.

The package core provides the composite containers (`SeriesModel`,
`ParallelModel`), equation generation, solver utilities, and the state-function
interface that concrete rheologies extend. Bundled material models are available
through the `RheologyModels` submodule and can be used as templates for
application-specific material laws.
"""
module RheologyCalculator

using StaticArrays, LinearAlgebra
import ForwardDiff: ForwardDiff
import DiffResults: DiffResults

import Base.IteratorsMD.flatten

include("core/tuple_utils.jl")

include("core/rheology_types.jl")
export AbstractViscosity, AbstractPlasticity, AbstractCapPlasticity, AbstractElasticity

include("core/state_functions.jl")
export viscosity_depends_on_state

include("core/composite.jl")
export SeriesModel, ParallelModel

include("core/kwargs.jl")

include("validation.jl")
export validate

include("equation_system/equations.jl")
include("equation_system/closure_unknowns.jl")
export generate_equations, compute_residual

include("core/others.jl")

include("post_processing/strain_rate_correction.jl")
export effective_strain_rate_correction

include("post_processing/post_calculations.jl")
export volumetric_plastic_strain_rate

include("equation_system/initial_guess.jl")
export initial_guess_x, x_keys

include("equation_system/inspect.jl")
export inspect

include("equation_system/normalize_x.jl")
export normalisation_x

include("equation_system/solver.jl")
export solve, solve_with_jacobian, solve_batch, solve_with_retries, RCSolution, jacobian, NonConvergenceError

include("post_processing/component_partition.jl")
export ComponentPartition, component_partition

include("post_processing/dissipation_partition.jl")
export DissipationPartition, dissipation_partition, shear_heating, rheology_category

include("equation_system/tangent.jl")
export tangent, tangent_tensor, tangent_block, stress_index

include("display/print_rheology.jl")

# Concrete material catalogue (elements + advanced models) as a submodule.
# Accessed via `RheologyCalculator.RheologyModels` or
# `using RheologyCalculator.RheologyModels`.
include("RheologyModels.jl")

end # module RheologyCalculator
