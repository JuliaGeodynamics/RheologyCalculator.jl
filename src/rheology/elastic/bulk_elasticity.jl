"""
    BulkElasticity{T} <: AbstractElasticity

Represents bulk elastic deformation (volumetric compression/expansion only).

# Fields
- `K::T`: The bulk modulus.
"""
struct BulkElasticity{T} <: AbstractElasticity
    K::T
end
@inline _isvolumetric(::BulkElasticity) = true
@inline series_state_functions(::BulkElasticity) = (compute_volumetric_strain_rate,)
@inline parallel_state_functions(::BulkElasticity) = (compute_pressure,)
@inline viscosity_depends_on_state(::BulkElasticity) = false
# No deviatoric strain rate: rigid in a series deviatoric aggregate, so it adds
# nothing to the history tensor. Its `compute_viscosity` (zero) applies as a
# direct block element, which adds no deviatoric stress.
@inline compute_viscosity_series(::BulkElasticity; kwargs...) = Inf
@inline compute_volumetric_strain_rate(r::BulkElasticity; P = 0, P0 = 0, dt = 0, kwargs...) = -(P - P0) / (r.K * dt)
@inline compute_pressure(r::BulkElasticity; θ = 0, P0 = 0, dt = 0, kwargs...) = P0 - r.K * dt * θ
