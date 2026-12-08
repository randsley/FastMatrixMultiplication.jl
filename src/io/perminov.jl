# Reader for the JSON scheme format of Perminov's flip-graph catalogue.

# A coefficient: a JSON integer, or a string "a/b" or "a".
_perminov_coef(x::Integer) = BigInt(x) // 1
_perminov_coef(x::AbstractString) = _parse_rational(x)
_perminov_coef(x) = throw(ArgumentError("unexpected coefficient $(repr(x)) of type $(typeof(x))"))

# The rows × cols matrix of coefficients from a JSON array of `rows` arrays of `cols` entries.
function _perminov_matrix(rows_json, rows::Int, cols::Int, key::String, path)
    length(rows_json) == rows ||
        throw(DimensionMismatch("$path: \"$key\" has $(length(rows_json)) rows, expected $rows"))
    X = zeros(Rational{BigInt}, rows, cols)
    for (s, row) in enumerate(rows_json)
        length(row) == cols || throw(DimensionMismatch(
            "$path: row $s of \"$key\" has $(length(row)) entries, expected $cols"))
        for (t, x) in enumerate(row)
            X[s, t] = _perminov_coef(x)
        end
    end
    return X
end

"""
    read_perminov(path; name = basename(path) without ".json", T = Rational{Int})

Read one scheme in the full JSON format of Perminov's flip-graph catalogue
[Perminov2026](@cite) (`schemes/` in github.com/dronperminov/FastMatrixMultiplication),
convert it to the [`BilinearScheme`](@ref) convention, and [`verify`](@ref) it. The format
⟨n₁,n₂,n₃⟩ and the rank come from the file. Throws an `ArgumentError` if the file is over
GF(2) (`"z2": true`), is in the reduced (`_reduced.json`) format, or does not verify, and an
`InexactError` if a coefficient does not fit `T`.

Source convention (from the catalogue's README, and checked on every read by
verification): `"n"` is `[n₁, n₂, n₃]` with `A` of size `n₁ × n₂` and `B` of size `n₂ × n₃`;
`"m"` is the rank; `"u"` (`m × n₁n₂`) and `"v"` (`m × n₂n₃`) hold one row per product, with
`A` and `B` vectorised row-major; `"w"` (`m × n₃n₁`) holds one row per product with `Cᵀ`
vectorised row-major, which is `C` column-major. Coefficients are JSON integers or strings
`"a/b"`. The reader transposes `u`, `v` and `w` and permutes the row-major indices of `A` and
`B` to column-major.

Schemes over GF(2) are refused because their coefficients are only meaningful modulo 2,
and [`verify`](@ref) works over the rationals.
"""
function read_perminov(path::AbstractString;
                       name::AbstractString = replace(basename(path), r"\.json$" => ""),
                       T::Type = Rational{Int})
    d = JSON.parsefile(path)
    haskey(d, "u_fresh") && throw(ArgumentError(
        "$path: reduced (_reduced.json) format, which stores shared subexpressions; " *
        "read the full .json file instead"))
    for key in ("n", "m", "u", "v", "w")
        haskey(d, key) || throw(ArgumentError("$path: missing field \"$key\""))
    end
    get(d, "z2", false) === true && throw(ArgumentError(
        "$path: scheme over GF(2) (\"z2\": true); only schemes over the integers or " *
        "rationals can be verified and used"))
    length(d["n"]) == 3 || throw(ArgumentError("$path: \"n\" must have 3 entries"))
    n, m, p = Int.(d["n"])
    r = Int(d["m"])
    Ut = _perminov_matrix(d["u"], r, n * m, "u", path)
    Vt = _perminov_matrix(d["v"], r, m * p, "v", path)
    Wt = _perminov_matrix(d["w"], r, p * n, "w", path)
    U = similar(Ut, n * m, r)
    V = similar(Vt, m * p, r)
    for k in 1:m, i in 1:n
        U[i+n*(k-1), :] = Ut[:, (i-1)*m+k]
    end
    for j in 1:p, k in 1:m
        V[k+m*(j-1), :] = Vt[:, (k-1)*p+j]
    end
    W = permutedims(Wt)   # row (j-1)n + i of vec(Cᵀ) row-major is i + n(j-1) of vec(C)
    s = BilinearScheme{T}(name, (n, m, p), T.(U), T.(V), T.(W))
    v = verify(s)
    isempty(v) || throw(ArgumentError("scheme read from $path does not verify: $v"))
    return s
end
