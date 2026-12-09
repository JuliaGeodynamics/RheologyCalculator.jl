# normalisation factors for the local x vector

"""
    normalisation_x(c::AbstractCompositeModel, char_τ=1.0, char_ε=1.0)
    normalisation_x(eqs, char_τ, char_ε)

Return an `SVector` of normalization factors matching the solver vector layout
for composite model `c` or equation tuple `eqs`.

Stress-like unknowns (`τ`, `P`, `λ`) use `char_τ`; strain-rate-like unknowns
(`ε`, `θ`, plastic strain rates) use `char_ε`.

A vanishing or non-finite characteristic scale is replaced by one, so that no
residual row becomes unmeasurable.
"""
function normalisation_x(c::AbstractCompositeModel, char_τ = 1.0, char_ε = 1.0)
    eqs = generate_equations(c)
    x0 = normalisation_x(eqs, char_τ, char_ε)
    return SA[x0...]
end

@inline function normalisation_x(eqs::NTuple{N, CompositeEquation}, char_τ, char_ε) where {N}
    τ_scale = _nonzero_scale(char_τ)
    ε_scale = _nonzero_scale(char_ε)
    return maptuple(eq -> _normalize_x_value(eq.fn, τ_scale, ε_scale), eqs)
end

@inline _nonzero_scale(s) = (iszero(s) || !isfinite(s)) ? oneunit(s) : abs(s)

for fn in (:compute_stress, :compute_pressure, :compute_lambda, :compute_lambda_parallel, :compute_subbranch_stress_invariant)
    @eval _normalize_x_value(::typeof($fn), char_stress, char_strainrate) = char_stress
end

for fn in (:compute_strain_rate, :compute_volumetric_strain_rate, :compute_plastic_strain_rate, :compute_volumetric_plastic_strain_rate, :compute_block_strain_rate_invariant)
    @eval _normalize_x_value(::typeof($fn), char_stress, char_strainrate) = char_strainrate
end

"""
    correct_xnorm(x, xnorm)

Return a normalization vector compatible with `x`. If `xnorm === nothing`, a
static vector of ones is used.
"""
@inline correct_xnorm(::SVector{N}, xnorm::SVector{N}) where {N} = xnorm
@inline function correct_xnorm(::SVector{N}, xnorm::SVector{M}) where {N, M}
    throw(DimensionMismatch("xnorm0 has $M entries but the solver vector has $N"))
end
@inline correct_xnorm(::SVector{N, T}, ::Nothing) where {N, T} = @SVector ones(T, N)
