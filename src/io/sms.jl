# Reader for SMS matrix files (Lille FMM catalogue, PLinOpt).

# One SMS matrix: header `rows cols R`, then 1-based `i j value` lines (value an integer
# or `a/b`), terminated by `0 0 0`. Lines starting with `#` are comments.
function _read_sms_matrix(path::AbstractString)
    lines = [strip(l) for l in eachline(path)]
    filter!(l -> !isempty(l) && !startswith(l, "#"), lines)
    isempty(lines) && throw(ArgumentError("$path: empty SMS file"))
    header = split(lines[1])
    length(header) >= 2 || throw(ArgumentError("$path: bad SMS header \"$(lines[1])\""))
    rows, cols = parse(Int, header[1]), parse(Int, header[2])
    X = zeros(Rational{BigInt}, rows, cols)
    for l in @view lines[2:end]
        f = split(l)
        length(f) == 3 || throw(ArgumentError("$path: bad SMS entry \"$l\""))
        i, j = parse(Int, f[1]), parse(Int, f[2])
        (i == 0 && j == 0) && break
        X[i, j] = _parse_rational(f[3])
    end
    return X
end

function _parse_rational(s::AbstractString)
    q = split(s, '/')
    length(q) == 1 && return parse(BigInt, q[1]) // 1
    length(q) == 2 && return parse(BigInt, q[1]) // parse(BigInt, q[2])
    throw(ArgumentError("not a rational number: \"$s\""))
end

"""
    read_sms(prefix, (n, m, p); name = basename(prefix), T = Rational{Int})
    read_sms(Lpath, Rpath, Ppath, (n, m, p); name, T = Rational{Int})

Read a ⟨n,m,p⟩ scheme stored as the `L`, `R`, `P` SMS triple used by PLinOpt and the Lille
catalogue (`prefix * "_L.sms"` and so on), convert it to the [`BilinearScheme`](@ref)
convention, and [`verify`](@ref) it. Throws an `ArgumentError` if the converted scheme does
not verify, or an `InexactError` if a coefficient does not fit `T`.

Source convention (established on PLinOpt's ⟨4,4,4⟩:48 files, and checked on every read
by verification): `L` is `r × nm` and `R` is `r × mp`, one row per product; `P` is
`np × r`; and `A`, `B`, `C` are vectorised row-major, so
`vec_row(C) = P * ((L * vec_row(A)) .* (R * vec_row(B)))`. The reader therefore
transposes `L` and `R` and permutes row-major indices to column-major.
"""
function read_sms(prefix::AbstractString, format::NTuple{3,Integer};
                  name::AbstractString = basename(prefix), T::Type = Rational{Int})
    return read_sms(prefix * "_L.sms", prefix * "_R.sms", prefix * "_P.sms", format;
                    name, T)
end

function read_sms(Lpath::AbstractString, Rpath::AbstractString, Ppath::AbstractString,
                  format::NTuple{3,Integer};
                  name::AbstractString = basename(Lpath), T::Type = Rational{Int})
    n, m, p = format
    L, R, P = _read_sms_matrix(Lpath), _read_sms_matrix(Rpath), _read_sms_matrix(Ppath)
    r = size(L, 1)
    size(L) == (r, n * m) || throw(DimensionMismatch("$Lpath: expected $r × $(n*m), got $(size(L))"))
    size(R) == (r, m * p) || throw(DimensionMismatch("$Rpath: expected $r × $(m*p), got $(size(R))"))
    size(P) == (n * p, r) || throw(DimensionMismatch("$Ppath: expected $(n*p) × $r, got $(size(P))"))
    U = similar(L, n * m, r)
    V = similar(R, m * p, r)
    W = similar(P, n * p, r)
    for k in 1:m, i in 1:n
        U[i+n*(k-1), :] = L[:, (i-1)*m+k]
    end
    for j in 1:p, k in 1:m
        V[k+m*(j-1), :] = R[:, (k-1)*p+j]
    end
    for j in 1:p, i in 1:n
        W[i+n*(j-1), :] = P[(i-1)*p+j, :]
    end
    s = BilinearScheme{T}(name, format, T.(U), T.(V), T.(W))
    v = verify(s)
    isempty(v) || throw(ArgumentError("scheme read from $Lpath does not verify: $v"))
    return s
end
