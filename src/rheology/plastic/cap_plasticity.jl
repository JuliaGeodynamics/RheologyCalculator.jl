# State functions shared by every AbstractCapPlasticity element. A subtype
# supplies only its struct, compute_F, and compute_Q; everything below is
# expressed in terms of those two and so needs no per-model definition.

# A plastic element counts as yielding within a narrow band below its yield
# surface: roundoff leaves F slightly negative at a converged yield state, and
# treating that state as elastic would drop the consistency equation from the
# Jacobian. The band is a distance in stress space relative to the state: the
# element yields when `F ≥ 0` at `(τ, P)` moved by `δ = yield_band (|τ| + |P|)`
# away from zero in `τ`, or either way in `P` (the surface normal is along `P`
# where `∂F/∂τ = 0`, as at the apex of a cap). The band therefore does not
# depend on the units of `F` (stress, stress², …) or on the scale of the model.
const yield_band = 1.0e-8
@inline function _isyielding(F::Fn, τ, P) where {Fn}
    δ = yield_band * (abs(τ) + abs(P))
    return max(F(τ < 0 ? τ - δ : τ + δ, P), F(τ, P - δ), F(τ, P + δ)) >= 0
end
@inline _isyielding(r::AbstractCapPlasticity, τ, P) = _isyielding((t, p) -> compute_F(r, t, p), τ, P)

@inline _isvolumetric(::AbstractCapPlasticity) = true

@inline series_state_functions(::AbstractCapPlasticity) = (compute_strain_rate, compute_lambda, compute_volumetric_strain_rate)
@inline parallel_state_functions(::AbstractCapPlasticity) = compute_stress, compute_pressure, compute_lambda, compute_plastic_strain_rate, compute_volumetric_plastic_strain_rate

@inline function compute_strain_rate(r::AbstractCapPlasticity; τ = 0, λ = 0, P = 0, kwargs...)
    ε_pl = compute_plastic_strain_rate(r; τ_pl = τ, λ = λ, P_pl = P, kwargs...)
    return ε_pl / 2 * _isyielding(r, τ, P)
end
@inline function compute_volumetric_strain_rate(r::AbstractCapPlasticity; τ = 0, λ = 0, P = 0, kwargs...)
    θ_pl = compute_volumetric_plastic_strain_rate(r; τ_pl = τ, λ = λ, P_pl = P, θ = 0, kwargs...)
    return θ_pl * _isyielding(r, τ, P)
end

# Consistency residual: `F = λ·η_vp` above yield, `λ·η_vp = 0` below it.
@inline function compute_lambda(r::AbstractCapPlasticity; τ = 0, λ = 0, P = 0, kwargs...)
    F = compute_F(r, τ, P)
    if _isyielding(r, τ, P)
        return -F + λ * r.η_vp
    else
        η = iszero(r.η_vp) ? oneunit(r.η_vp) : r.η_vp
        return λ * η
    end
end
@inline compute_stress(r::AbstractCapPlasticity; τ_pl = 0, kwargs...) = τ_pl
@inline compute_pressure(r::AbstractCapPlasticity; P_pl = 0, kwargs...) = P_pl

# The flow rule is the gradient of the potential Q, taken by automatic
# differentiation so a subtype needs only to define Q itself.
@inline function compute_plastic_strain_rate(r::AbstractCapPlasticity; τ_pl = 0, λ = 0, P_pl = 0, ε = 0, kwargs...)
    return λ * ForwardDiff.derivative(x -> compute_Q(r, x, P_pl), τ_pl) - 0 * ε
end

@inline function compute_volumetric_plastic_strain_rate(r::AbstractCapPlasticity; τ_pl = 0, λ = 0, P_pl = 0, θ = 0, kwargs...)
    return -λ * ForwardDiff.derivative(x -> compute_Q(r, τ_pl, x), P_pl) - 0 * θ
end
