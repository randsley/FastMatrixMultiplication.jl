# Composition of schemes: the tensor (Kronecker) product of two bilinear schemes.

"""
    kron(s1::BilinearScheme, s2::BilinearScheme) -> BilinearScheme

The tensor product of two schemes: a scheme for ⟨n₁n₂, m₁m₂, p₁p₂⟩ of rank `r₁r₂`. It does
the same multiplications as applying `s1` to blocks and `s2` inside each block product, so
`kron(strassen(), strassen())` is a ⟨4,4,4⟩ scheme of rank 49.

`s1` is the outer (block) level: row `i` of the composed `A` is `i₂ + n₂(i₁-1)`, that is,
row `i₂` of block row `i₁`, and likewise for the columns of `A`, `B` and `C`. Product
`s₂ + r₂(s₁-1)` is the product of product `s₁` of `s1` and product `s₂` of `s2`. The
coefficient type is the promotion of the two.

The result is correct whenever `s1` and `s2` are, because `s2` is valid for the block
entries of `s1`. Its growth factor is the product of theirs (vector `p`-norms are
multiplicative over Kronecker products), so composing never improves the error-bound
exponent.

```jldoctest
julia> s = kron(strassen(), strassen())
BilinearScheme{Int64} "Strassen ⊗ Strassen" ⟨4,4,4⟩ of rank 49

julia> isvalid_scheme(s)
true
```
"""
function Base.kron(s1::BilinearScheme, s2::BilinearScheme)
    n1, m1, p1 = s1.format
    n2, m2, p2 = s2.format
    n, m, p = n1 * n2, m1 * m2, p1 * p2
    T = promote_type(eltype(s1.U), eltype(s2.U))
    r = rank(s1) * rank(s2)
    U = Matrix{T}(undef, n * m, r)
    V = Matrix{T}(undef, m * p, r)
    W = Matrix{T}(undef, n * p, r)
    # Factor X (rows indexed column-major over a × b) from X1 (a1 × b1) and X2 (a2 × b2).
    function fill_factor!(X, X1, X2, a1, b1, a2, b2)
        a = a1 * a2
        for y1 in 1:b1, x1 in 1:a1, y2 in 1:b2, x2 in 1:a2
            row = (x2 + a2 * (x1 - 1)) + a * ((y2 + b2 * (y1 - 1)) - 1)
            X[row, :] = kron(view(X1, x1 + a1 * (y1 - 1), :), view(X2, x2 + a2 * (y2 - 1), :))
        end
        return X
    end
    fill_factor!(U, s1.U, s2.U, n1, m1, n2, m2)
    fill_factor!(V, s1.V, s2.V, m1, p1, m2, p2)
    fill_factor!(W, s1.W, s2.W, n1, p1, n2, p2)
    return BilinearScheme{T}(s1.name * " ⊗ " * s2.name, (n, m, p), U, V, W)
end
