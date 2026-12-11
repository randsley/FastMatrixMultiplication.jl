# BilinearScheme{T}: factor matrices (U, V, W), format <n,m,p>, rank, and coefficient ring.

"""
    BilinearScheme{T}(name, (n, m, p), U, V, W)
    BilinearScheme(name, (n, m, p), U, V, W)

A bilinear algorithm for multiplying an `n × m` matrix `A` by an `m × p` matrix `B` with
`r` multiplications, given by factor matrices with coefficients of type `T`:

- `U` (`nm × r`): row `i + n(k-1)` holds the coefficients of `A[i,k]`;
- `V` (`mp × r`): row `k + m(j-1)` holds the coefficients of `B[k,j]`;
- `W` (`np × r`): row `i + n(j-1)` holds the coefficients of product `s` in `C[i,j]`.

Rows are indexed by Julia's column-major `vec`. Product `s` is
`Mₛ = (Σ U[:,s] ⋅ vec(A)) * (Σ V[:,s] ⋅ vec(B))`, with the `A` combination on the left, and
`vec(C) = W * [M₁, …, Mᵣ]`. Because the left factor only involves `A` and the right only `B`,
a scheme that passes [`verify`](@ref) is also correct when the entries are matrix blocks,
so it can be applied recursively.

The constructor checks the dimensions only; use [`verify`](@ref) to check correctness.

```jldoctest
julia> s = strassen()
BilinearScheme{Int64} "Strassen" ⟨2,2,2⟩ of rank 7

julia> size(s.U), size(s.V), size(s.W)
((4, 7), (4, 7), (4, 7))
```
"""
struct BilinearScheme{T<:Number}
    name::String
    format::NTuple{3,Int}
    U::Matrix{T}
    V::Matrix{T}
    W::Matrix{T}
    function BilinearScheme{T}(name::AbstractString, format::NTuple{3,Integer},
                               U::AbstractMatrix, V::AbstractMatrix,
                               W::AbstractMatrix) where {T<:Number}
        n, m, p = format
        all(>(0), format) || throw(ArgumentError("format must be positive, got $format"))
        r = size(U, 2)
        size(U) == (n * m, r) ||
            throw(DimensionMismatch("U must be $(n*m) × r, got $(size(U))"))
        size(V) == (m * p, r) ||
            throw(DimensionMismatch("V must be $(m*p) × $r, got $(size(V))"))
        size(W) == (n * p, r) ||
            throw(DimensionMismatch("W must be $(n*p) × $r, got $(size(W))"))
        return new{T}(String(name), (Int(n), Int(m), Int(p)),
                      Matrix{T}(U), Matrix{T}(V), Matrix{T}(W))
    end
end

function BilinearScheme(name::AbstractString, format::NTuple{3,Integer},
                        U::AbstractMatrix, V::AbstractMatrix, W::AbstractMatrix)
    T = promote_type(eltype(U), eltype(V), eltype(W))
    return BilinearScheme{T}(name, format, U, V, W)
end

"""
    rank(s::BilinearScheme)

The number of multiplications `r` of the scheme: the length of its decomposition of the
matrix multiplication tensor. This is an upper bound on the tensor's rank, not necessarily
the smallest possible (for example, `rank(kron(strassen(), strassen())) == 49`, while
⟨4,4,4⟩ has decompositions of length 48).

```jldoctest
julia> using LinearAlgebra: rank

julia> rank(strassen())
7
```
"""
LinearAlgebra.rank(s::BilinearScheme) = size(s.U, 2)

function Base.show(io::IO, s::BilinearScheme{T}) where {T}
    n, m, p = s.format
    print(io, "BilinearScheme{", T, "} \"", s.name, "\" ⟨", n, ",", m, ",", p,
          "⟩ of rank ", rank(s))
end
