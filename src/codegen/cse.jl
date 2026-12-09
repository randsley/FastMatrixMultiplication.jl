# Common subexpression elimination for the linear maps of a scheme: greedy pair-sharing, as
# in Benson & Ballard's generator [Benson2015] and PLinOpt's tools.
#
# A linear map is a list of rows, each a sparse combination of variables `1:nvars` stored as
# `var => coef` pairs sorted by variable. The most frequent pair `(cᵢ xᵢ, cⱼ xⱼ)`, up to a
# common factor, is replaced by a new variable `t = aᵢ xᵢ + aⱼ xⱼ` (so `cᵢ xᵢ + cⱼ xⱼ = λ t`)
# in every row that holds it, and the search repeats until no pair occurs twice. Each
# replacement in `k` rows saves `k − 1` additions.

# Sparse rows of a scheme's factor matrices.
_sparse_column(X::AbstractMatrix{S}, q) where {S} =
    Pair{Int,S}[i => X[i, q] for i in axes(X, 1) if !iszero(X[i, q])]
_sparse_row(X::AbstractMatrix{S}, i) where {S} =
    Pair{Int,S}[q => X[i, q] for q in axes(X, 2) if !iszero(X[i, q])]

_exactdiv(a::Integer, b::Integer) = div(a, b)
_exactdiv(a, b) = a / b

# Normalised form of the pair `cᵢ xᵢ + cⱼ xⱼ` (i < j): `λ (aᵢ xᵢ + aⱼ xⱼ)` with
# `λ = sign(cᵢ) gcd(cᵢ, cⱼ)`, so `aᵢ > 0` and `aᵢ, aⱼ` are coprime integers. Integer schemes
# keep integer coefficients, and two pairs that differ by a factor share one key.
function _pairkey(x::Pair{Int,S}, y::Pair{Int,S}) where {S}
    (i, ci), (j, cj) = x, y
    λ = sign(ci) * gcd(ci, cj)
    return (i, j, _exactdiv(ci, λ), _exactdiv(cj, λ)), λ
end

"""
    _cse(rows, nvars) -> (temps, rows)

Greedy pair-sharing on `rows` (vectors of `var => coef` sorted by variable, over variables
`1:nvars`). Returns the new temporaries, `temps[t]` defining variable `nvars + t` as a
two-term combination of earlier variables, and the rewritten rows. Ties are broken by the
lowest pair `(i, j, aᵢ, aⱼ)`, so the result is deterministic.
"""
function _cse(rows::Vector{Vector{Pair{Int,S}}}, nvars::Int) where {S}
    rows = [copy(row) for row in rows]
    temps = Vector{Pair{Int,S}}[]
    counts = Dict{Tuple{Int,Int,S,S},Int}()
    while true
        empty!(counts)
        for row in rows, x in eachindex(row), y in x+1:lastindex(row)
            key, _ = _pairkey(row[x], row[y])
            counts[key] = get(counts, key, 0) + 1
        end
        best, bestcount = (0, 0, zero(S), zero(S)), 1
        for (key, c) in counts
            if c > bestcount || (c == bestcount && c > 1 && key < best)
                best, bestcount = key, c
            end
        end
        bestcount < 2 && break
        i, j, ai, aj = best
        push!(temps, Pair{Int,S}[i => ai, j => aj])
        t = nvars + length(temps)
        for row in rows
            x = findfirst(p -> first(p) == i, row)
            y = findfirst(p -> first(p) == j, row)
            (x === nothing || y === nothing) && continue
            key, λ = _pairkey(row[x], row[y])
            key == best || continue
            deleteat!(row, (x, y))
            push!(row, t => λ)          # t is the largest variable so far: row stays sorted
        end
    end
    return temps, rows
end
