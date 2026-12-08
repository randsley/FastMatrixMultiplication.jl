# Reference evaluator: applies a scheme recursively on blocks. Slow by design; it is the
# oracle that every generated kernel and the recursive driver will be tested against.

"""
    evaluate(s::BilinearScheme, A, B; depth = 1)

Compute `A * B` by applying `s` recursively `depth` times on blocks, and plain `A * B`
(BLAS for floats) on the blocks that remain. With format ⟨n,m,p⟩, `size(A)` must be
divisible by `(n^depth, m^depth)` and `size(B)` by `(m^depth, p^depth)`; there is no
padding or peeling yet.

This is a reference implementation, not a fast one: it allocates freely and sums each
linear combination in index order, ignoring any straight-line program shipped with the
scheme. The element type is `promote_type` of the inputs and the coefficients, so
`Int` inputs with a rational scheme give exact `Rational` results.

Entries are always combined as (combination of `A` blocks) × (combination of `B` blocks),
so the result is correct for non-commuting entries such as matrix blocks.

```jldoctest
julia> A = [1 2; 3 4]; B = [5 6; 7 8];

julia> evaluate(strassen(), A, B) == A * B
true
```
"""
function evaluate(s::BilinearScheme, A::AbstractMatrix, B::AbstractMatrix;
                  depth::Integer = 1)
    depth >= 0 || throw(ArgumentError("depth must be ≥ 0, got $depth"))
    size(A, 2) == size(B, 1) ||
        throw(DimensionMismatch("A is $(size(A)) but B is $(size(B))"))
    depth == 0 && return A * B
    n, m, p = s.format
    M, K = size(A)
    N = size(B, 2)
    (M % n == 0 && K % m == 0 && N % p == 0) ||
        throw(DimensionMismatch("sizes $(size(A)) and $(size(B)) are not divisible by " *
                                "the scheme format ⟨$n,$m,$p⟩ at depth $depth"))
    a, k, b = M ÷ n, K ÷ m, N ÷ p
    T = promote_type(eltype(A), eltype(B), eltype(s.U))
    C = fill!(similar(A, T, M, N), zero(T))
    S = similar(A, T, a, k)
    R = similar(B, T, k, b)
    for r in 1:rank(s)
        _combine!(S, view(s.U, :, r), A, n, a, k)
        _combine!(R, view(s.V, :, r), B, m, k, b)
        P = evaluate(s, S, R; depth = depth - 1)
        for idx in axes(s.W, 1)
            w = s.W[idx, r]
            iszero(w) && continue
            i, j = _blockindex(idx, n)
            view(C, (i-1)*a+1:i*a, (j-1)*b+1:j*b) .+= convert(T, w) .* P
        end
    end
    return C
end

# Block (i, j) of a matrix with `rows` block rows, from a column-major vec index.
_blockindex(idx, rows) = (mod1(idx, rows), (idx - 1) ÷ rows + 1)

# S = Σ_idx coef[idx] * block(X, idx), with blocks of size h × w.
function _combine!(S, coef, X, rows, h, w)
    T = eltype(S)
    fill!(S, zero(T))
    for idx in eachindex(coef)
        c = coef[idx]
        iszero(c) && continue
        i, j = _blockindex(idx, rows)
        S .+= convert(T, c) .* view(X, (i-1)*h+1:i*h, (j-1)*w+1:j*w)
    end
    return S
end
