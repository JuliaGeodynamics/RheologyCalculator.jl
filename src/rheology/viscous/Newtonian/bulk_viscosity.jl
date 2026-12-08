"""
    BulkViscosity{T} <: AbstractViscosity

Represents the bulk viscosity of a material. Bulk viscosity is a material property that characterizes resistance to uniform compression or expansion.

# Fields
- `χ::T`: The value of the bulk viscosity.
"""
struct BulkViscosity{T} <: AbstractViscosity
    χ::T
end
@inline _isvolumetric(::BulkViscosity) = true
@inline series_state_functions(::BulkViscosity) = (compute_volumetric_strain_rate,)
@inline parallel_state_functions(::BulkViscosity) = (compute_pressure,)
@inline viscosity_depends_on_state(::BulkViscosity) = false
# No deviatoric strain rate: rigid in a series deviatoric aggregate. Its
# `compute_viscosity` (zero) applies as a direct block element.
@inline compute_viscosity_series(::BulkViscosity; kwargs...) = Inf

# Sign convention: `P` is positive in compression and `θ` positive in dilation, so
# compressing the material must compact it and the two carry opposite signs.
@inline compute_volumetric_strain_rate(r::BulkViscosity; P = 0, kwargs...) = -P / r.χ
@inline compute_pressure(r::BulkViscosity; θ = 0, kwargs...) = -θ * r.χ
