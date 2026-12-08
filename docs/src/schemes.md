# Schemes

## Convention

A [`BilinearScheme`](@ref) for the format ⟨n,m,p⟩ (an `n × m` matrix `A` times an `m × p`
matrix `B`) with `r` multiplications is three factor matrices:

| Matrix | Size | Row index | Meaning |
| :--- | :--- | :--- | :--- |
| `U` | `nm × r` | `i + n(k-1)` | coefficient of `A[i,k]` in product `s` |
| `V` | `mp × r` | `k + m(j-1)` | coefficient of `B[k,j]` in product `s` |
| `W` | `np × r` | `i + n(j-1)` | coefficient of product `s` in `C[i,j]` |

Rows follow Julia's column-major `vec`. Product `s` is
`Mₛ = (Σ U[:,s] ⋅ vec(A)) × (Σ V[:,s] ⋅ vec(B))`, always with the combination of `A` on the
left, and `vec(C) = W ⋅ [M₁, …, Mᵣ]`.

## Verification

[`verify`](@ref) evaluates the scheme over `Rational{BigInt}` on every pair of elementary
matrices `A = E_ik`, `B = E_k′j` and checks the result equals `A ⋅ B` exactly. This is
equivalent to the Brent equations. Every scheme read from a file is verified before it is
returned, and the test suite verifies every built-in.

Because each product is (combination of `A`) × (combination of `B`), a scheme that passes is
also correct when the entries are matrix blocks that do not commute, so it can be applied
recursively. Commutative-only algorithms (Winograd's inner-product trick, Waksman's
algorithm) mix entries of `A` and `B` inside a product and cannot be written in this form.
The tests also evaluate every scheme on random integer matrix blocks, which checks that the
*code* never assumes commuting entries.

## Built-in schemes

| Function | Format | Rank | Coefficients | Source |
| :--- | :--- | ---: | :--- | :--- |
| [`classical_scheme`](@ref)`(n, m, p)` | ⟨n,m,p⟩ | nmp | 1 | |
| [`strassen`](@ref)`()` | ⟨2,2,2⟩ | 7 | ±1 | [Strassen1969](@cite) |
| [`strassen_winograd`](@ref)`()` | ⟨2,2,2⟩ | 7 | ±1 | Winograd variant |
| [`dps48`](@ref)`(:rational)` | ⟨4,4,4⟩ | 48 | ±1, ±1/2, ±1/4, ±1/8 | [Dumas2025](@cite) |
| [`dps48`](@ref)`(:accurate)` | ⟨4,4,4⟩ | 48 | ±1, ±2, ±1/2, ±1/4, ±3/4 | [Dumas2026](@cite) |
| [`dps48`](@ref)`(:accurate_261)` | ⟨4,4,4⟩ | 48 | ±1, ±1/2, ±1/4, ±3/4 | PLinOpt [PLinOpt](@cite), PR #42; forthcoming version of [Dumas2026](@cite) |

The three ⟨4,4,4⟩:48 schemes are read from PLinOpt data files [PLinOpt](@cite) shipped in
`src/schemes/data/plinopt/` under PLinOpt's CeCILL-B licence (see `SOURCES.md` there), with the agreement of
J.-G. Dumas. Their
coefficients are dyadic, so they are exact in binary floating point, but they need 2 to be
invertible: they cannot be used in characteristic 2.

## Reading schemes from files

[`read_sms`](@ref) reads the `L`, `R`, `P` SMS triple used by PLinOpt and the Lille catalogue
[SedoglavicFMM](@cite). In those files `L` and `R` have one row per product and `A`, `B`, `C`
are vectorised row-major; the reader transposes and permutes to the convention above, then
verifies.
