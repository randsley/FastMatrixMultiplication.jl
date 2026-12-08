# Exact verification of the Brent equations (sum_s U_is V_js W_ks = T_ijk) over Rational{BigInt}.

"""
    VerificationResult

Returned by [`verify`](@ref). `failures` lists every elementary pair `(i, k, k′, j)`,
meaning `A = E_ik` and `B = E_k′j`, on which the scheme does not reproduce `A * B`.
"""
struct VerificationResult
    name::String
    format::NTuple{3,Int}
    rank::Int
    failures::Vector{NTuple{4,Int}}
end

Base.isempty(v::VerificationResult) = isempty(v.failures)

function Base.show(io::IO, v::VerificationResult)
    n, m, p = v.format
    print(io, "VerificationResult for \"", v.name, "\" ⟨", n, ",", m, ",", p, "⟩ of rank ",
          v.rank, ": ")
    if isempty(v.failures)
        print(io, "passed (exact, ", (n * m) * (m * p), " elementary pairs)")
    else
        print(io, "FAILED on ", length(v.failures), " of ", (n * m) * (m * p),
              " elementary pairs")
    end
end

"""
    verify(s::BilinearScheme) -> VerificationResult

Check `s` exactly over `Rational{BigInt}`: evaluate it on every pair of elementary
matrices `A = E_ik`, `B = E_k′j` and compare with `A * B`. These `nm ⋅ mp` checks are
equivalent to the Brent equations, so they do not depend on any vectorisation convention
other than the one `BilinearScheme` documents.

```jldoctest
julia> verify(strassen())
VerificationResult for "Strassen" ⟨2,2,2⟩ of rank 7: passed (exact, 16 elementary pairs)
```
"""
function verify(s::BilinearScheme)
    n, m, p = s.format
    U = Rational{BigInt}.(s.U)
    V = Rational{BigInt}.(s.V)
    W = Rational{BigInt}.(s.W)
    failures = NTuple{4,Int}[]
    for j in 1:p, k′ in 1:m, k in 1:m, i in 1:n
        x = U[i+n*(k-1), :] .* V[k′+m*(j-1), :]   # the r products, for A = E_ik, B = E_k′j
        c = W * x
        ok = true
        for jj in 1:p, ii in 1:n
            want = (k == k′ && ii == i && jj == j) ? 1 : 0
            if c[ii+n*(jj-1)] != want
                ok = false
                break
            end
        end
        ok || push!(failures, (i, k, k′, j))
    end
    return VerificationResult(s.name, s.format, rank(s), failures)
end

"""
    isvalid_scheme(s::BilinearScheme) -> Bool

`true` when [`verify`](@ref) finds no failures.

```jldoctest
julia> isvalid_scheme(strassen_winograd())
true
```
"""
isvalid_scheme(s::BilinearScheme) = isempty(verify(s))
