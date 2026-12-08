# Initial guess for the local solution vector

"""
    x0 = initial_guess_x(c, vars, args, others)

Compute the initial guess `x0` for the non-linear solver given the composite rheology
model `c`. Internally generates the equation set from `c` and delegates to the
`NTuple{N, CompositeEquation}` method.

# Arguments
- `c::AbstractCompositeModel`: composite rheology model (e.g. `SeriesModel`, `ParallelModel`).
- `vars::NamedTuple`: kinematic input variables held constant during the solve
  (e.g. `(; ε = εᵢⱼ, θ = θ)` for deviatoric and volumetric strain-rate components).
- `args::NamedTuple`: current values of the differentiable unknowns that the solver
  iterates on (e.g. `(; τ = τ, P = P)`).
- `others::NamedTuple`: non-differentiable auxiliary variables required by the state
  functions, such as the time step `dt`, previous elastic stresses `τ0`, previous
  elastic pressure `P0`, or grain size `d`.

# Returns
- `x0::SVector`: static vector of initial guesses, one entry per equation in `c`.
"""
function initial_guess_x(c, vars, args, others)
    eqs = generate_equations(c)
    x0 = initial_guess_x(eqs, vars, args, others)
    return SA[promote(x0...)...]
end

"""
    x0 = initial_guess_x(eqs, vars, args, others)

Compute the initial guess for the local solution vector `x` given a tuple `eqs` of
`CompositeEquation`s. Each component of `x0` is estimated independently by calling
`estimate_initial_value` on the corresponding equation.

# Arguments
- `eqs::NTuple{N, CompositeEquation}`: equations generated from an `AbstractCompositeModel`,
  one per unknown in the solution vector.
- `vars::NamedTuple`: kinematic input variables held constant during the solve
  (e.g. `(; ε = εᵢⱼ, θ = θ)`).
- `args::NamedTuple`: current values of the differentiable unknowns (e.g. `(; τ = τ, P = P)`).
- `others::NamedTuple`: non-differentiable auxiliary variables (e.g. `dt`, `τ0`, `P0`, `d`).

# Returns
- `x0::NTuple{N}`: tuple of scalar initial guesses, one per equation.
"""
@inline initial_guess_x(eqs::NTuple{N, CompositeEquation}, vars, args, others) where {N} =
    maptuple(eq -> estimate_initial_value(eq, vars, args, others), eqs)

"""
    x_keys = x_keys(c::AbstractCompositeModel)

Return the keys of the local solution vector `x` for the composite model `c`.
Keys correspond to the differentiable unknowns and may be repeated when multiple
equations share the same physical unknown (e.g. `τ` appearing in both deviatoric
and volumetric equations).

# Arguments
- `c::AbstractCompositeModel`: composite rheology model.

# Returns
- Flattened `NTuple` of `Symbol`s (e.g. `(:τ, :P, :ε, ...)`), one per equation.
"""
x_keys(c::AbstractCompositeModel) = x_keys(generate_equations(c))

"""
    x_keys = x_keys(eqs::NTuple{N, CompositeEquation})

Return a flattened tuple of `Symbol`s corresponding to the differentiable keyword argument
keys of each equation in `eqs`. Keys may be repeated when multiple equations share the
same unknown.

# Arguments
- `eqs::NTuple{N, CompositeEquation}`: equations generated from an `AbstractCompositeModel`.

# Returns
- Flattened `NTuple` of `Symbol`s (e.g. `(:τ, :P, :ε, ...)`), one per equation.
"""
@inline x_keys(eqs::NTuple{N, CompositeEquation}) where {N} =
    superflatten(maptuple(eq -> keys(differentiable_kwargs(eq.fn)), eqs))

"""
    estimate_initial_value(eq::CompositeEquation, vars, args, others)

Dispatch the initial-value estimation for a single equation `eq` to the appropriate
method based on the equation's kernel function (`eq.fn`):
- `compute_strain_rate` / `compute_volumetric_strain_rate` → harmonic mean over rheology components.
- `compute_stress` / `compute_pressure` → arithmetic sum over rheology components.
- any other function → returns `0`.

# Arguments
- `eq::CompositeEquation`: a single equation from the composite model, carrying the kernel
  function `eq.fn`, the tuple of rheology components `eq.rheology`, and the element
  indices `eq.el_number`.
- `vars::NamedTuple`: kinematic input variables (e.g. `(; ε = εᵢⱼ, θ = θ)`).
- `args::NamedTuple`: current differentiable unknowns (e.g. `(; τ = τ, P = P)`).
- `others::NamedTuple`: non-differentiable auxiliary variables (e.g. `dt`, `τ0`, `P0`).

# Returns
- `Float64`: scalar initial-guess value for the unknown of `eq`.
"""
estimate_initial_value(eq::CompositeEquation, vars, args, others) = _estimate_initial_value(eq.fn, eq, vars, args, others)
# Fallback: unknown equation type → use 0 as the initial guess.
@inline _estimate_initial_value(::F, eq, vars, args, others) where {F} = 0
# Strain-rate-like unknowns use a harmonic-mean estimate across the element rheologies.
@inline _estimate_initial_value(::typeof(compute_volumetric_strain_rate), eq, vars, args, others) = _estimate_initial_value_harm(eq.fn, eq.rheology, eq.el_number, vars, args, others)
# Series stress seed. A seed of 1 keeps the Jacobian defined when every element
# gives zero stress (a power law has dε/dτ ∝ τ^(n-1), singular at τ = 0).
# With no prescribed strain rate and no elastic history the root is exactly τ = 0,
# so the seed is 0 there: Newton from 1 only reaches it to round-off.
@inline function _estimate_initial_value(::typeof(compute_strain_rate), eq, vars, args, others)
    est = _estimate_initial_value_harm(eq.fn, eq.rheology, eq.el_number, vars, args, others)
    return _unloaded(eq, vars, args, others) ? zero(est) : _load_sign(vars) * est
end

# True when every element's stress at the seed point is zero and the prescribed strain rate vanishes.
@inline function _unloaded(eq, vars, args, others)
    hasfield(typeof(vars), :ε) || return false
    iszero_value(second_invariant_value(vars.ε)) || return false
    s = _accumulate_initial_value(safe_inv, eq.fn, eq.rheology, eq.el_number, vars, args, others)
    return iszero_value(s)
end
# Stress-like unknowns use an arithmetic-sum estimate across the element rheologies.
@inline _estimate_initial_value(::typeof(compute_pressure), eq, vars, args, others) = _estimate_initial_value_arith(eq.fn, eq.rheology, eq.el_number, vars, args, others)

# The unknown of a `compute_stress` equation is the strain rate of a parallel
# branch. The arithmetic estimate sums `compute_strain_rate` over the branch
# elements at the supplied `args.τ`, which vanishes for the usual τ = 0 seed.
# Zero is not a usable seed: it is a singular point of the parallel effective
# viscosity of a power law (η = τ/(2ε̇) ∝ τ^(1-n) → ∞ as τ → 0), so the first
# Newton step is NaN. The prescribed strain-rate invariant is finite and is the
# physical order of magnitude of a branch strain rate.
# The same fallback covers a non-finite estimate, which a branch element
# with zero viscosity produces (τ/(2η) = 0/0 at τ = 0).
@inline function _estimate_initial_value(::typeof(compute_stress), eq, vars, args, others)
    est = _estimate_initial_value_arith(eq.fn, eq.rheology, eq.el_number, vars, args, others)
    return _load_sign(vars) * (_usable_seed(est) ? est : _prescribed_strain_rate(vars))
end

# A block strain-rate invariant starts like the block strain rate; a sub-branch
# stress invariant like the stress of its sub-branch.
@inline _estimate_initial_value(::typeof(compute_block_strain_rate_invariant), eq, vars, args, others) =
    _load_sign(vars) * _prescribed_strain_rate(vars)

@inline function _estimate_initial_value(::typeof(compute_subbranch_stress_invariant), eq::CompositeEquation{false, T, F, R, RT, <:BlockClosure{J}}, vars, args, others) where {T, F, R, RT, J}
    sub = eq.rheology.branches[J]
    return _load_sign(vars) * _estimate_initial_value_harm(compute_strain_rate, sub.leafs, eq.el_number[2][J][1], vars, args, others)
end

# Deviatoric estimates are magnitudes: element laws are evaluated at |τ| and |ε|,
# which keeps fractional power laws real for a negative scalar ε. The estimate
# then takes the sign of a scalar ε; a tensor ε has a non-negative invariant.
@inline _load_sign(vars::NamedTuple) = hasfield(typeof(vars), :ε) ? _load_sign(vars.ε) : 1
@inline _load_sign(ε::Number) = ifelse(signbit(ε), -1, 1)
@inline _load_sign(ε) = 1

@inline _abs_field(nt::NamedTuple, ::Val{k}) where {k} =
    hasfield(typeof(nt), k) ? NamedTuple{(k,)}((abs(getfield(nt, k)),)) : (;)
@inline _deviatoric_magnitudes(nt::NamedTuple) = merge(nt, _abs_field(nt, Val(:τ)), _abs_field(nt, Val(:ε)))

@inline _usable_seed(est) = isfinite(est) && !iszero(primal(est))

# `vars.ε` may be a tensor or an invariant; both reduce to a magnitude here. A
# composite with no prescribed deviatoric strain rate keeps the zero seed.
@inline _prescribed_strain_rate(vars::NamedTuple) =
    hasfield(typeof(vars), :ε) ? abs(second_invariant_value(vars.ε)) : 0

# Base cases for empty rheology tuples.
@inline _estimate_initial_value_harm(fn, rheology::Tuple{}, el_number, vars, args, others) = 1
@inline _estimate_initial_value_arith(fn, rheology::Tuple{}, el_number, vars, args, others) = 1

"""
    _estimate_initial_value_harm(fn, rheology, el_number, vars, args, others)
    _estimate_initial_value_arith(fn, rheology, el_number, vars, args, others)

Estimate an initial value for one unknown by evaluating `counterpart(fn)`
independently on each rheology component and combining the results:

| Entry point | Unknown | Combination |
|---|---|---|
| `_estimate_initial_value_harm`  | strain-rate-like | harmonic mean |
| `_estimate_initial_value_arith` | stress-like      | arithmetic sum |

Elements in series share a stress and add their strain rates, so a strain-rate
unknown combines harmonically; elements in parallel share a strain rate and add
their stresses, so a stress unknown combines arithmetically.

For each component `i`, history-dependent kwargs (e.g. `τ0`, `P0`) are extracted
from `others` using `el_number[i]` and merged with `args` and `vars`. The
combined `NamedTuple` is reduced to scalar invariants by `tensor2invariant`,
and `τ` and `ε` to their magnitudes, before `counterpart(fn)` is called.

# Arguments
- `fn`: the kernel state function whose counterpart supplies the estimate
  (e.g. `compute_strain_rate` → `compute_stress`).
- `rheology::NTuple{N, AbstractRheology}`: the components of the model.
- `el_number`: one integer index per component, selecting its element-local
  history entries from `others`.
- `vars::NamedTuple`: kinematic inputs (e.g. `(; ε = εᵢⱼ, θ = θ)`).
- `args::NamedTuple`: the current differentiable unknowns (e.g. `(; τ, P)`).
- `others::NamedTuple`: nondifferentiable auxiliaries (e.g. `dt`, `τ0`, `P0`, `d`).

# Returns
`1` for an empty rheology tuple, and for the harmonic estimate also when every
component value is zero. Otherwise the combined estimate.
"""
@inline _estimate_initial_value_harm(fn, rheology::NTuple{N, AbstractRheology}, el_number, vars, args, others) where {N} =
    safe_inv_one(_accumulate_initial_value(safe_inv, fn, rheology, el_number, vars, args, others))

@inline _estimate_initial_value_arith(fn, rheology::NTuple{N, AbstractRheology}, el_number, vars, args, others) where {N} =
    _accumulate_initial_value(identity, fn, rheology, el_number, vars, args, others)

# Sum `weight(counterpart(fn)(component))` over the components. Unrolled so each
# component's history extraction and state-function call specialize on its own
# concrete type.
@inline function _accumulate_initial_value(weight::W, fn, rheology::NTuple{N, AbstractRheology}, el_number, vars, args, others) where {W, N}
    fn_c = counterpart(fn)
    vals = maptuple(rheology, el_number) do r, n
        args_local = extract_local_kwargs(others, history_kwargs(r), n)
        weight(fn_c(r, _deviatoric_magnitudes(tensor2invariant(merge(args, args_local, vars)))))
    end
    return sum(vals)
end

"""
    tensor2invariant(x)

Reduce tensor components to their scalar second invariant, dispatching on the type of `x`:

| Type of `x`                          | Behaviour                                                          |
|:-------------------------------------|:-------------------------------------------------------------------|
| `NTuple{N, Real}`                    | Returns `second_invariant(x...)` — scalar invariant of a flat component tuple (e.g. `(τxx, τyy, τxy)`). |
| `NTuple{N1, NTuple{N2, Real}}`       | Applies `tensor2invariant` element-wise; returns an `NTuple{N1}` of invariants, one per inner tuple. |
| `Tuple{}`                            | Returned unchanged.                                                 |
| `Number`                             | Returned unchanged; already a scalar.                              |
| `NamedTuple`                         | Applies `tensor2invariant` to every field value and reconstructs a `NamedTuple` with the same keys. |

# Arguments
- `x`: tensor data in one of the supported forms above.

# Returns
- A scalar, tuple of scalars, or `NamedTuple` of scalars depending on the input type.
"""
@inline tensor2invariant(A::Tuple{}) = A
@inline tensor2invariant(A::NTuple{N, Real}) where {N} = second_invariant(A...)
@inline tensor2invariant(A::NTuple{N1, NTuple{N2, Real}}) where {N1, N2} = maptuple(tensor2invariant, A)
@inline tensor2invariant(a::Number) = a

function tensor2invariant(x::NamedTuple)
    k = keys(x)
    v = values(x)
    invariants = ntuple(Val(length(k))) do i
        @inline
        tensor2invariant(v[i])
    end
    return (; zip(k, invariants)...)
end
