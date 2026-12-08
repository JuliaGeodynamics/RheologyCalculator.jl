"""
    CompositeEquation

Internal representation of one residual equation generated from a composite
rheology model.

Fields store the equation index (`self`), parent equation index, child equation
indices, state function `fn`, rheology tuple, input-variable index, type-local
element numbering for history lookup, and `closure`: `nothing`, or the data
linking the equation to the closure unknowns of a parallel block that carries
elastic history (see `closure_unknowns`).
"""
struct CompositeEquation{IsGlobal, T, F, R, RT, C}
    parent::Int       # i-th element of x to be substracted
    child::T            # i-th element of x to be added
    self::Int         # equation number
    fn::F               # state function
    rheology::R
    ind_input::Int
    el_number::RT
    closure::C

    function CompositeEquation(parent::Int, child::T, self::Int, fn::F, rheology::R, ind_input, ::Val{B}, el_number::RT, closure::C = nothing) where {T, F, R, B, RT, C}
        @assert B isa Bool
        return new{B, T, F, R, RT, C}(parent, child, self, fn, rheology, ind_input, el_number, closure)

    end
end

"""
    generate_equations(c::AbstractCompositeModel)

Generate the tuple of `CompositeEquation`s that defines the residual system for
composite model `c`. The length of this tuple is the expected length of the
solver vector `x`.
"""
@inline generate_equations(c::AbstractCompositeModel) = generate_equations(c, global_series_functions(c))

# Every plastic element's multiplier is the argument `λ`, and every equation reads its
# arguments from one shared set of names: with two plastic elements, an equation that
# does not own a multiplier would read the other element's. Such models are rejected.
_n_plastic(::Type{<:AbstractPlasticity}) = 1
_n_plastic(::Type{<:AbstractRheology}) = 0
_n_plastic(::Type{<:Union{SeriesModel{L, B}, ParallelModel{L, B}}}) where {L, B} =
    sum(_n_plastic, L.parameters; init = 0) + sum(_n_plastic, B.parameters; init = 0)

@noinline function _throw_multiple_plastic(n)
    return throw(
        ArgumentError(
            "the composite holds $n plastic elements; at most one is supported. " *
                "Each plastic element adds a multiplier `λ`, and the equations of a composite " *
                "cannot tell two multipliers apart, so a second plastic element would flow with " *
                "the first one's `λ` and give wrong stresses. Combine the yield surfaces in one " *
                "element instead, e.g. `DruckerPragerCap` for shear failure with a tensile cap."
        )
    )
end

@generated function generate_equations(c::AbstractCompositeModel, fns::NTuple{N, Any}) where {N}
    n_plastic = _n_plastic(c)
    n_plastic > 1 && return :(_throw_multiple_plastic($n_plastic))
    return quote
        @inline
        iparent = 0
        iself = 0
        isGlobal = Val(true)
        # global element numbering (to be followed)
        el_num = global_eltype_numbering(c)
        eqs = Base.@ntuple $N i -> begin
            eqs = generate_equations(c, fns[i], i, isGlobal, isvolumetric(c), el_num; iparent = iparent, iself = iself)
            iself = eqs[end].self
            iparent = 0
            eqs
        end
        superflatten(eqs)
    end
end

# `closure` is the index of the closure unknown that supplies the physical
# argument of the elements of `c`'s own global equation, or `nothing` (see
# `closure_unknowns`); a parent block passes it to its sub-branches.
function generate_equations(c::AbstractCompositeModel, fns_own_global::F, ind_input, ::Val{B}, ::Val, el_num; iparent::Int = 0, iself::Int = 0, closure = nothing) where {F, B}

    @inline foo(::NTuple{N, Any}) where {N} = Val(N)

    iself_ref = Ref{Int}(iself)
    (; branches, leafs) = c
    local_el = el_num[1]

    _, fns_own_local_all = get_own_functions(c)
    fns_own_local = filter_local_functions(c, fns_own_local_all, fns_own_global)
    markers = closure_unknowns(c, fns_own_global)

    nown = 1 # length(fns_own_global)
    Nlocal = foo(fns_own_local)

    fn = counterpart(fns_own_global)

    # The closure unknowns are the first local equations of the block.
    ilocal_childs = generate_ilocal_childs(iself, nown, (markers..., fns_own_local...))
    iparallel_childs = branch_equation_indices(c, fns_own_global, iself, el_num)

    iblock = iself + nown
    e_offset, t_offsets = closure_offsets(markers, branches)
    own_closure = _own_closure(e_offset, iblock, closure)
    sub_closures = maptuple(k -> _closure_index(k, iblock), t_offsets)

    # ichildren = (ilocal_childs..., iparallel_childs...)
    # add globals
    # iself_ref[] += 1
    # global_eqs   = CompositeEquation(iparent, iparallel_childs, iself_ref[], fns_own_global, leafs, Val(false))
    isGlobal = Val(B)
    global_eqs0 = add_global_equations(iparent, ilocal_childs, iparallel_childs, iself_ref, fns_own_global, leafs, branches, ind_input, isGlobal, Val(1), local_el, own_closure)
    closure_eqs = add_closure_equations(markers, c, iblock, e_offset, iparallel_childs, sub_closures, iself_ref, el_num)
    local_eqs = add_local_equations(global_eqs0.self, (), iself_ref, fns_own_local, fns_own_global, leafs, Nlocal, local_el, _local_closure(c, own_closure))
    # need to correct the children of the global equations in absence of local equations (i.e. remove them)
    global_eqs = correct_children(global_eqs0, local_eqs)

    parallel_eqs = generate_equations_unroller(branches, fn, el_num, global_eqs, iself_ref, sub_closures)

    # return  global_eqs, parallel_eqs
    return (global_eqs, closure_eqs..., local_eqs..., parallel_eqs...) |> superflatten
end

# maptuple walks the branches left to right, which is what lets `iself_ref`
# thread the running equation counter from one sibling to the next.
@generated function generate_equations_unroller(branches::NTuple{N, Any}, fn::F, el_num, global_eqs, iself_ref, closures) where {N, F}
    return quote
        Base.@ntuple $N i -> begin
            @inline
            b = branches[i]
            num = el_num[2][i]
            eqs = generate_equations(b, fn, 0, Val(false), isvolumetric(b), num; iparent = global_eqs.self, iself = iself_ref[], closure = closures[i])
            # generate_equations creates its own *local* Ref for `b`'s subtree, so
            # the running counter must be threaded back here explicitly, otherwise
            # every sibling branch starts numbering its own equations from the same
            # base and their `.self` values collide: equation position is assumed to
            # equal `.self` throughout the residual assembly. A branch can
            # legitimately contribute zero equations for a given global function
            # (e.g. a non-volumetric branch during the volumetric pass), in which
            # case the counter is left untouched.
            isempty(eqs) || (iself_ref[] = eqs[end].self)
            eqs
        end
    end
end

generate_equations_unroller(::Tuple{}, ::F, el_num, global_eqs, iself_ref, closures) where {F} = ()

"""
    branch_equation_indices(c, fns_own_global, iself, el_num)

Indices of the equations of the branches of composite `c` in the pass of
`fns_own_global`, when the global equation of `c` is number `iself + 1`. They
follow the global equation of `c` and its local equations (closure unknowns
first).
"""
@inline function branch_equation_indices(c::AbstractCompositeModel, fns_own_global::F, iself, el_num) where {F}
    _, fns_own_local_all = get_own_functions(c)
    nlocal = length(closure_unknowns(c, fns_own_global)) + length(filter_local_functions(c, fns_own_local_all, fns_own_global))
    offsets_parallel = generate_offsets_parallel(c.branches, counterpart(fns_own_global), el_num[2])
    return generate_iparallel_childs(iself, nlocal, 1, offsets_parallel, c.branches)
end

# Index generators, not maps: the tuple argument supplies only its length.
# The results are plain Int tuples, so ntuple(f, Val(N)) infers at any N.
@inline generate_iparallel_childs(iself, nlocal, nown, offsets_parallel, ::NTuple{N, Any}) where {N} =
    ntuple(i -> iself + nlocal + offsets_parallel[i] + 1 + nown, Val(N))

@inline generate_ilocal_childs(iself, nown, ::NTuple{N, Any}) where {N} =
    ntuple(i -> iself + nown + i, Val(N))

"""
    generate_offsets_parallel(branches, fn, el_num)

Cumulative equation count contributed by each of `branches` before it, i.e.
`offsets[i]` is the number of equations occupied by `branches[1:i-1]`'s entire
subtree. A branch that itself has nested branches contributes more than one
equation, so this cannot be assumed to equal `i - 1`.
"""
@generated function generate_offsets_parallel(branches::NTuple{N, Any}, fn, el_num) where {N}
    offsets = map(1:N) do i
        i == 1 && return :(0)
        terms = [:(counts[$j]) for j in 1:(i - 1)]
        return foldl((a, b) -> :($a + $b), terms)
    end

    return quote
        @inline
        counts = Base.@ntuple $N i -> branch_equation_count(branches[i], fn, el_num[i])
        return $(Expr(:tuple, offsets...))
    end
end

@inline branch_equation_count(branch, fn, el_num_i) =
    length(generate_equations(branch, fn, 0, Val(false), isvolumetric(branch), el_num_i; iparent = 0, iself = 0))


correct_children(eqs::CompositeEquation, ::NTuple{N, CompositeEquation}) where {N} = eqs

function correct_children(eqs::CompositeEquation{IsGlobal}, ::Tuple{Tuple{}}) where {IsGlobal}
    (; parent, self, fn, rheology, ind_input, el_number, closure) = eqs
    return CompositeEquation(parent, (), self, fn, rheology, ind_input, Val(IsGlobal), el_number, closure)
end

# eliminate equations
for fn in (:compute_pressure, :compute_volumetric_strain_rate)
    @eval begin
        @inline generate_equations(::AbstractCompositeModel, ::typeof($fn), ::Integer, ::Val, ::Val{false}, el_num = nothing; kwargs...) = ()
    end
end
@inline generate_equations(::Tuple{}; kwargs...) = ()

####

fn_pairs = (
    (compute_strain_rate, compute_stress),
    (compute_volumetric_strain_rate, compute_pressure),
    (compute_lambda, compute_plastic_strain_rate),
)

for pair in fn_pairs
    @eval begin
        @inline counterpart(::typeof($(pair[1]))) = $(pair[2])
        @inline counterpart(::typeof($(pair[2]))) = $(pair[1])
    end
end

@inline get_own_functions(c::NTuple{N, AbstractCompositeModel}) where {N} = maptuple(get_own_functions, c)
@inline get_own_functions(c::SeriesModel) = get_own_functions(c, series_state_functions, global_series_state_functions, local_series_state_functions)
@inline get_own_functions(c::ParallelModel) = get_own_functions(c, parallel_state_functions, global_parallel_state_functions, local_parallel_state_functions)

@inline function get_own_functions(c::AbstractCompositeModel, fn_state::F1, fn_global::F2, fn_local::F3) where {F1, F2, F3}
    fns_own_all = fn_state(c.leafs)
    fns_own_global = fn_global(fns_own_all) |> superflatten |> flatten_repeated_functions
    fns_own_local = fn_local(fns_own_all)
    return fns_own_global, fns_own_local
end

get_own_functions(::Tuple{}) = (), ()

"""
    parallel_local_pass(F)

The global state function whose pass owns the local parallel equation of type
`F`, or `nothing` when the equation belongs to every pass. A parallel composite
is visited once per global function, so an equation with a deviatoric or
volumetric character must declare which visit emits it.
"""
@inline parallel_local_pass(::Type) = nothing
for fn in (:compute_lambda, :compute_lambda_parallel, :compute_plastic_strain_rate)
    @eval @inline parallel_local_pass(::Type{typeof($fn)}) = typeof(compute_stress)
end
@inline parallel_local_pass(::Type{typeof(compute_volumetric_plastic_strain_rate)}) = typeof(compute_pressure)

"""
    filter_local_functions(c, fns_local, fn_global)

The subset of `fns_local` that contributes an equation to the pass driven by
`fn_global`. A dilatant `DruckerPrager` in a parallel composite owns both a
deviatoric and a volumetric local equation; emitting both in either pass would
give the same unknown two equations and leave another with none.

Filtering here, rather than when the equation is built, keeps the local
equation count consistent with the indices handed to parent and sibling
equations.
"""
@inline filter_local_functions(::AbstractCompositeModel, fns::NTuple{N, Any}, ::F) where {N, F} = fns

@generated function filter_local_functions(::ParallelModel, fns::FNS, ::G) where {FNS <: Tuple, G}
    kept = [:(fns[$i]) for (i, F) in enumerate(FNS.parameters) if parallel_local_pass(F) in (nothing, G)]
    return Expr(:tuple, kept...)
end

@inline global_eltype_numbering(c::AbstractCompositeModel) = global_eltype_numbering(c, Ref(0), Ref(0), Ref(0))

@inline function global_eltype_numbering(c::AbstractCompositeModel, counter_v::Base.RefValue, counter_el::Base.RefValue, counter_pl::Base.RefValue)
    n1 = global_eltype_numbering(c.leafs, counter_v, counter_el, counter_pl)
    n2 = global_eltype_numbering(c.branches, counter_v, counter_el, counter_pl)
    return (n1, n2)
end

# maptuple walks left to right, which the counters depend on: each element takes
# the next number in composite order.
@inline global_eltype_numbering(c::NTuple{N, Union{AbstractRheology, AbstractCompositeModel}}, counter_v::Base.RefValue, counter_el::Base.RefValue, counter_pl::Base.RefValue) where {N} =
    maptuple(ci -> global_eltype_numbering(ci, counter_v, counter_el, counter_pl), c)

@inline global_eltype_numbering(::Tuple{}, ::Base.RefValue, ::Base.RefValue, ::Base.RefValue) = ()

global_eltype_numbering(c::AbstractViscosity, counter_v::Base.RefValue, counter_el::Base.RefValue, counter_pl::Base.RefValue) = counter_v[] += 1
global_eltype_numbering(c::AbstractElasticity, counter_v::Base.RefValue, counter_el::Base.RefValue, counter_pl::Base.RefValue) = counter_el[] += 1
global_eltype_numbering(c::AbstractPlasticity, counter_v::Base.RefValue, counter_el::Base.RefValue, counter_pl::Base.RefValue) = counter_pl[] += 1

@inline has_children(::F, branch) where {F} = Val(true)
@inline has_children(::typeof(compute_pressure), branch) = isvolumetric(branch)
@inline has_children(::typeof(compute_volumetric_strain_rate), branch) = isvolumetric(branch)

@inline correct_children(fn::F, branch::AbstractCompositeModel, children) where {F} = correct_children(children, has_children(fn, branch))
@inline correct_children(fn::F, branch::NTuple{N, AbstractCompositeModel}, children) where {F, N} =
    superflatten(maptuple((ch, b) -> correct_children(ch, has_children(fn, b)), children, branch))
@inline correct_children(children, ::Val{true}) = children
@inline correct_children(::Any, ::Val{false}) = ()

function add_global_equations(iparent, ilocal_childs, iparallel_childs, iself_ref, fns_own_global::F, leafs, branches, ind_input, ::Val{B}, ::Val{1}, el_number, closure) where {F, B}
    @inline
    iself_ref[] += 1
    corrected_children = correct_children(fns_own_global, branches, iparallel_childs)
    children = (ilocal_childs..., corrected_children...)
    return CompositeEquation(iparent, children, iself_ref[], fns_own_global, leafs, ind_input, Val(B), el_number, closure)
end

# Left-to-right, so each local equation takes the next number from iself_ref.
@inline add_local_equations(iparent, ilocal_childs, iself_ref, fns_own_local::F1, fns_own_global::F2, leafs, ::Val{N}, el_number, closure = nothing) where {N, F1, F2} =
    maptuple(fns_own_local) do fn_local
    iself_ref[] += 1
    add_local_equation(iparent, ilocal_childs, iself_ref[], fn_local, fns_own_global, leafs, 0, Val(false), el_number, closure)
end

add_local_equations(::Any, ::Any, ::Any, ::F, ::F, ::Any, ::Any, ::Any, closure = nothing) where {F} = ()

function add_local_equation(iparent, ilocal_childs, iself_ref, fns_own_local::F1, ::F2, leafs, num, ::Val{B}, el_number, closure = nothing) where {F1 <: Function, F2 <: Function, B}
    return CompositeEquation(iparent, ilocal_childs, iself_ref, fns_own_local, leafs, num, Val(B), el_number, closure)
end

# The local equations of a sub-branch (plastic multipliers) read the closure
# unknown of the sub-branch; those of a block read none.
@inline _local_closure(::SeriesModel, closure) = closure
@inline _local_closure(::ParallelModel, closure) = nothing

## Exceptions
# lambda has no children or parent equations
# function add_local_equation(iparent, ilocal_childs, iself_ref, fns_own_local::typeof(compute_lambda), ::F, leafs, num, ::Val{B}, el_number) where {F<:Function, B}
#     CompositeEquation(0, (), iself_ref, fns_own_local, leafs, num, Val(true), el_number)
# end

add_local_equation(::Any, ::Any, ::Any, ::typeof(compute_lambda), ::typeof(compute_volumetric_strain_rate), ::Any, ::Any, ::Val{B}, ::Any, closure = nothing) where {B} = ()

"""
    generate_args_template(eqs)
    generate_args_template(eqs, x, others)

Build `NamedTuple` argument templates for each equation. With `x` and `others`,
the returned tuple contains the differentiable value for the equation itself
plus all other differentiable values and nondifferentiable auxiliary fields.
"""
@inline generate_args_template(eqs::NTuple{N, CompositeEquation}) where {N} =
    maptuple(eq -> differentiable_kwargs(eq.fn), eqs)

# Every equation ends up with the same key set: its own unknown bound to its
# entry of `x`, plus every other equation's unknown, plus `others`. The second
# pass is what fills in the keys an equation does not own, taken from whichever
# sibling does.
@generated function generate_args_template(eqs::NTuple{N, Any}, x::AbstractVector, others::NamedTuple) where {N}
    return quote
        args_template = generate_args_template(eqs)
        _check_no_shadowed_unknowns(args_template, others)
        args = Base.@ntuple $N i -> begin
            @inline
            name = keys(args_template[i])
            merge(NamedTuple{name}(x[i]), others)
        end

        Base.@ntuple $N i -> begin
            diffs = Base.@ntuple $N j -> begin
                Base.structdiff(args[j], args[i])
            end
            _with_secant_argument(merge(args[i], diffs...), eqs[i].closure, x)
        end
    end
end

# `merge(..., others)` above lets a field of `others` override an unknown of the
# same name, which would silently replace that entry of `x` in every equation.
@inline function _check_no_shadowed_unknowns(args_template, others::NamedTuple)
    unknowns = superflatten(maptuple(keys, args_template))
    for k in keys(others)
        k in unknowns && _throw_shadowed_unknown(k)
    end
    return nothing
end

@noinline _throw_shadowed_unknown(k::Symbol) = throw(
    ArgumentError(
        "`others` has a field `$k`, but `$k` is an unknown of this model and is solved for. " *
            "Remove `$k` from `others` and give its initial value in `args` (see `x_keys(c)`)."
    )
)

"""
    extract_local_kwargs(others, keys_hist, n)

Return `others` with history fields indexed to element `n`. Fields whose names
appear in `keys_hist` are treated as element-local tuples; tuple-valued fields
not listed in `keys_hist` use their first entry.

A history field must carry one entry per element that claims it; an element
index beyond the field's length is a malformed `others` and raises a
`BoundsError`.

# Example
```julia
others = (; dt = 1e10, τ0 = (1.1, 3.0), d = (4, 2))
extract_local_kwargs(others, (:τ0,), 2) # τ0 = 3.0, d = 4
extract_local_kwargs(others, (:d,), 2)  # τ0 = 1.1, d = 2
```
"""
function extract_local_kwargs(others::NamedTuple, keys_hist::NTuple{M, Symbol}, n::Int) where {M}
    vals_new = extract_local_kwargs(keys(others), values(others), keys_hist, n)
    return NamedTuple{keys(others)}(vals_new)
end

@inline extract_local_kwargs(keys_args::NTuple{N, Symbol}, vals_args::NTuple{N, Any}, keys_hist::NTuple{M, Symbol}, n::Int) where {N, M} =
    maptuple((v, k) -> _extract_local_kwargs(v, k, keys_hist, n), vals_args, keys_args)

@inline _extract_local_kwargs(vals_args::Tuple, name, keys_hist, n) = ismember(name, keys_hist) ? vals_args[n] : vals_args[1]
# An empty history field (e.g. `τ0 = ()` without springs) is passed through to elements that do not claim it.
@inline _extract_local_kwargs(vals_args::Tuple{}, name, keys_hist, n) = ismember(name, keys_hist) ? vals_args[n] : vals_args

@inline _extract_local_kwargs(vals_args, ::Any, ::Any, ::Any) = vals_args

@inline ismember(name::Symbol, keys_hist::NTuple{N, Symbol}) where {N} = name in keys_hist

"""
    evaluate_state_function(eq, args, others)
    evaluate_state_functions(eqs, args, others)

Evaluate one equation, or all equations, by calling each equation's state
function on its rheology elements and summing the element contributions.
Element-local history fields are extracted from `others` before dispatch.
"""
@inline evaluate_state_functions(eqs::NTuple{N, CompositeEquation}, args, others) where {N} =
    maptuple((eq, a) -> evaluate_state_function(eq, a, others), eqs, args)

"""
    evaluate_state_function(eq, args, others)

Evaluate one equation by calling its state function on each rheology element and
summing the element contributions. Element-local history fields are extracted
from `others` before dispatch.
"""
@inline function evaluate_state_function(eq::CompositeEquation, args, others)
    (; fn, rheology, el_number) = eq
    return evaluate_state_function(fn, rheology, args, others, el_number)
end

@inline evaluate_state_function(fn::F, rheology::Tuple{}, args, others, el_number) where {F} = 0

@generated function evaluate_state_function(fn::F, rheology::NTuple{N, AbstractRheology}, args, others, el_number) where {N, F}
    return quote
        @inline
        sum(evaluate_state_function_perleaf(fn, rheology, args, others, el_number))
    end
end

"""
    evaluate_state_function_perleaf(fn, rheology, args, others, el_number)

The per-element contributions that [`evaluate_state_function`](@ref) sums, returned
as a tuple instead.

Each entry is evaluated with exactly the arguments its residual equation uses, so
the value is paired with the correct conjugate: for a `compute_strain_rate`
equation the entries are the elements' strain rates at the node's shared stress,
and for a `compute_stress` equation they are the elements' stresses at the node's
shared strain rate. Post-processing needs the individual terms to form each
element's own dissipation; the residual only needs their sum.
"""
@generated function evaluate_state_function_perleaf(fn::F, rheology::NTuple{N, AbstractRheology}, args, others, el_number) where {N, F}
    return quote
        @inline
        Base.@ntuple $N i -> begin
            keys_hist = history_kwargs(rheology[i])
            args_local = extract_local_kwargs(others, keys_hist, el_number[i])
            args_combined = merge(args, args_local)
            _evaluate_leaf(fn, rheology[i], args_combined)
        end
    end
end

@inline evaluate_state_function_perleaf(fn::F, ::Tuple{}, args, others, el_number) where {F} = ()

@inline evaluate_state_function(fn::F, rheology::Tuple{}, args, others) where {F} = 0.0e0

# Must stay `@generated`: written as a two-tuple walk with a closure this is
# inference-clean and allocation-free in isolation, but allocates once composed
# into `compute_residual`. The flat unrolled body is what keeps the residual
# path free of allocations.
@generated function add_children(residual::NTuple{N, Any}, x::SVector{N}, eqs::NTuple{N, CompositeEquation}) where {N}
    return quote
        @inline
        Base.@ntuple $N i -> residual[i] + add_child(x, eqs, eqs[i].child)
    end
end

@inline add_child(x::SVector{M}, eqs::NTuple{N, CompositeEquation}, child::NTuple{NC}) where {M, N, NC} =
    sum(maptuple(eq_ind -> add_child(x, eqs[eq_ind], eq_ind), child))

add_child(x, ::CompositeEquation, eq_ind) = x[eq_ind]
add_child(::SVector{N, T}, ::CompositeEquation{A, B, typeof(compute_lambda)}, eq_ind) where {N, A, B, T} = zero(T)
add_child(::SVector{N, T}, ::CompositeEquation{A, B, typeof(compute_lambda_parallel)}, eq_ind) where {N, A, B, T} = zero(T)
add_child(::SVector{N, T}, ::CompositeEquation{A, B, typeof(compute_plastic_strain_rate)}, eq_ind) where {N, A, B, T} = zero(T)
add_child(::SVector{N, T}, ::CompositeEquation{A, B, typeof(compute_volumetric_plastic_strain_rate)}, eq_ind) where {N, A, B, T} = zero(T)
# add_child(::SVector{Any, T}, ::CompositeEquation{Any, Any, typeof(compute_plastic_strain_rate)}, eq_ind) where T = zero(T)

add_child(::SVector, ::Tuple{}) = 0.0e0
add_child(::SVector, ::NTuple{N, CompositeEquation}, ::Tuple{}) where {N} = 0.0e0

# if global, subtract the variables
@inline subtract_parent(residual::NTuple{N, Any}, x, eqs::NTuple{N, CompositeEquation}, vars) where {N} =
    maptuple((r, eq) -> r - subtract_parent(x, eq, vars), residual, eqs)

@inline subtract_parent(::SVector, eq::CompositeEquation{true}, vars) = vars[eq.ind_input]
@inline subtract_parent(x::SVector, eq::CompositeEquation{false}, ::NamedTuple) = x[eq.parent]
# exception for lambda
@inline subtract_parent(x::SVector, eq::CompositeEquation{false, T, typeof(compute_lambda)}, ::NamedTuple) where {T} = 0 # x[eq.self]
@inline subtract_parent(x::SVector, eq::CompositeEquation{false, T, typeof(compute_lambda_parallel)}, ::NamedTuple) where {T} = 0 # x[eq.self]

subtract_parent(residual::Number, x::SVector, eq::CompositeEquation, vars) = residual - subtract_parent(x, eq, vars)

"""
    compute_residual(c, x, vars, others)

Evaluate the residual vector for composite model `c` at solver vector `x`.
`vars` contains prescribed inputs: the strain rate `ε`, as a Voigt tuple or a
scalar, and the volumetric strain rate `θ`. `others` contains nondifferentiable
auxiliary fields such as `dt`, `τ0`, `P0`, or other history/state parameters.

The global deviatoric equation of a `SeriesModel` is posed on the second
invariant of `ε + H`, where `H` is the history tensor of
[`effective_strain_rate_correction`](@ref); other composites use the invariant
of `ε`.
"""
function compute_residual(c, x::SVector{N, T}, vars, others) where {N, T}

    eqs = generate_equations(c)
    @assert length(eqs) == length(x)
    args_all = generate_args_template(eqs, x, others)

    # evaluates the self-components of the residual
    residual = evaluate_state_functions(eqs, args_all, others)
    residual = add_children(residual, x, eqs)
    E = assembled_vars_strain_rate(c, eqs, x, vars, others)
    residual = subtract_parent(residual, x, eqs, invariant_vars(vars, E))
    residual = add_closure_residuals(residual, eqs, x, E, others)

    return SA[residual...]
end

"""
    assembled_vars_strain_rate(c, eqs, x, vars, others)

The assembled strain rate `E = ε + H` of [`assembled_strain_rate`](@ref) for the
prescribed `vars.ε`, or `nothing` when `vars` prescribes no deviatoric strain
rate. `H` depends on `x` through the block viscosities, so this is part of the
differentiated residual.
"""
@inline assembled_vars_strain_rate(c, eqs, x, vars::NamedTuple, others) =
    hasfield(typeof(vars), :ε) ? assembled_strain_rate(c, eqs, x, vars.ε, others) : nothing

"""
    invariant_vars(vars, E)

`vars` with the strain rate replaced by the scalar the global deviatoric
equation subtracts: the invariant of the assembled strain rate `E`.
"""
@inline invariant_vars(vars::NamedTuple, ::Nothing) = vars
@inline invariant_vars(vars::NamedTuple, E) = merge(vars, (; ε = differentiable_second_invariant(E)))

"""
    assembled_strain_rate(c, eqs, x, ε, others)

The tensor `E = ε + H` whose invariant the global deviatoric equation solves
for, with `H` the history tensor at solver vector `x`. Composites other than a
`SeriesModel` carry no history correction, so `E = ε`.
"""
@inline assembled_strain_rate(c::SeriesModel, eqs, x, ε, others) = ε .+ _history_tensor(c, eqs, x, ε, others)
@inline assembled_strain_rate(c, eqs, x, ε, others) = ε

function compute_residual(c, x::SVector{N, T}, vars, others, ::Int, ::Int) where {N, T}

    eqs = generate_equations(c)
    args_all = first(generate_args_template(eqs, x, others))

    # evaluates the self-components of the residual
    eq = first(eqs)
    residual = evaluate_state_function(eq, args_all, others)
    residual = add_children(residual, x, eq)
    residual = subtract_parent(residual, x, eq, invariant_vars(vars, assembled_vars_strain_rate(c, eqs, x, vars, others)))

    return residual
end
