# Scheme metrics: rank, recursive exponent, addition counts, error-bound exponent.

_dual_exponent(q::Real) = q == Inf ? 1.0 : q == 1 ? Inf : q / (q - 1)

"""
    growth_factor(s::BilinearScheme; p = Inf, q = 2) -> Float64

The `(p, q)`-growth factor `γ_{p,q}` of [Dumas2026](@cite), Eq. (4):

    γ_{p,q} = ‖ ( Σᵢ ‖U[:,i]‖_{q*} ⋅ ‖V[:,i]‖_{q*} ⋅ |W[j,i]| )_j ‖_p

where `q*` is the dual exponent of `q` (`1/q + 1/q* = 1`). The forward error of the scheme
applied `ℓ` times satisfies `‖Ĉ − AB‖_p ≤ f_{p,q} ‖A‖_q ‖B‖_q ε + O(ε²)` with
`f_{p,q} = O(γ_{p,q}^ℓ)`, the norms being vector norms of the flattened matrices
[Dumas2026](@cite). Lower is better. The default `(p, q) = (∞, 2)` is the case that paper
optimises.

The paper writes the formula for row-major `L, R, P`; the norms do not depend on the order
of the entries, so the value is the same for this package's column-major `U, V, W`. The
result is computed in `Float64`.

```jldoctest
julia> growth_factor(strassen())   # 4 + 2√2
6.828427124746192

julia> growth_factor(strassen(); p = Inf, q = Inf)
12.0
```
"""
function growth_factor(s::BilinearScheme; p::Real = Inf, q::Real = 2)
    (p >= 1 && q >= 1) || throw(ArgumentError("p and q must be ≥ 1, got p = $p, q = $q"))
    qs = _dual_exponent(q)
    U, V, W = Float64.(s.U), Float64.(s.V), Float64.(s.W)
    weights = [norm(view(U, :, i), qs) * norm(view(V, :, i), qs) for i in 1:rank(s)]
    rows = [sum(weights[i] * abs(W[j, i]) for i in 1:rank(s)) for j in axes(W, 1)]
    return norm(rows, p)
end

"""
    error_bound_exponent(s::BilinearScheme; p = Inf, q = 2) -> Float64

`log_k γ_{p,q}` for a square scheme of format ⟨k,k,k⟩, with `γ_{p,q}` from
[`growth_factor`](@ref): applied recursively to `n × n` matrices, the error bound grows like
`n^(log_k γ_{p,q})` [Dumas2026](@cite). Lower is more accurate. Throws an `ArgumentError`
for a non-square format.

```jldoctest
julia> round(error_bound_exponent(strassen()), digits = 3)
2.772
```
"""
function error_bound_exponent(s::BilinearScheme; p::Real = Inf, q::Real = 2)
    n, m, k = s.format
    n == m == k || throw(ArgumentError("error_bound_exponent needs a square format " *
                                       "⟨k,k,k⟩, got ⟨$n,$m,$k⟩"))
    return log(n, growth_factor(s; p, q))
end
