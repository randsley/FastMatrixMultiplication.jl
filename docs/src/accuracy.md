# Numerical accuracy

This page compares the three built-in ⟨4,4,4⟩:48 schemes, [`dps48`](@ref)`(:rational)`
[Dumas2025](@cite), [`dps48`](@ref)`(:accurate)` [Dumas2026](@cite) and
[`dps48`](@ref)`(:accurate_261)` (PLinOpt, to appear in a new version of [Dumas2026](@cite)), with Strassen,
Strassen–Winograd and blocked classical multiplication. The numbers are measured, not taken
from the papers. To reproduce them, run

```
julia --project=benchmark benchmark/accuracy.jl [extra_sms_prefix ...]
```

## Method

- `A` and `B` are `N × N` with `N = 256`, with entries drawn from three distributions:
  uniform on [0,1], uniform on [−1,1], and standard normal. Each cell uses 10 seeds and
  reports the median and the maximum over them.
- **Level ℓ** means the matrix is split `4^ℓ` ways in each dimension: ℓ recursion steps of a
  ⟨4,4,4⟩ scheme, or 2ℓ steps of a ⟨2,2,2⟩ scheme. So schemes are compared at the same
  block size. Blocks that remain (`256 / 4^ℓ`) are multiplied with BLAS. ℓ = 0 is plain
  BLAS `mul!`.
- Errors are in units of `eps(T)`, against a reference product computed in 256-bit
  `BigFloat`:
  - normwise: `e_F = ‖Ĉ − C‖_F / (‖A‖_F ‖B‖_F)`;
  - max-norm: `e_max = max|Ĉ − C| / (max|A| ⋅ max|B|)`.
- Schemes are applied with the reference evaluator [`evaluate`](@ref), which sums each linear
  combination naively in index order. The published straight-line programs for these
  schemes may order the additions differently, which can change the error. These results
  describe the bilinear schemes under naive evaluation.
- `accurate_261` is a later PLinOpt file (2026-12) with different coefficients, to appear in
  a new version of [Dumas2026](@cite). PLinOpt's `accurate_278` file is the same decomposition as `accurate`, up to the order and
  power-of-two scaling of the products. Its errors are identical, so it is not listed.

Environment: Julia 1.13.3, apple-m1, BLAS: libopenblas64_.0.3.30.dylib.

## Theoretical growth factors

For comparison with the measurements, here are the growth factor `γ∞,2` and the error-bound
exponent `log_k γ∞,2` of [Dumas2026](@cite), Eq. (4), as computed by [`growth_factor`](@ref)
and [`error_bound_exponent`](@ref) (lower is better). For Strassen, Strassen–Winograd and the
rational and accurate 48 schemes, the test suite checks all four `(p, q)` cases of the paper's
Table 2 against these functions.

| Scheme | γ∞,2 | log_k γ∞,2 |
| :--- | ---: | ---: |
| Strassen | 6.828 | 2.772 |
| Strassen–Winograd | 8 | 3 |
| DPS 48 rational | 38.162 | 2.627 |
| DPS 48 accurate | 25.456 | 2.335 |
| DPS 48 accurate\_261 | 22.627 | 2.25 |

## Results: Float64

Normwise error `e_F`, median / max over 10 seeds, in units of `eps(Float64)`:

| Scheme | ℓ | uniform [0,1] | uniform [−1,1] | normal |
| :--- | ---: | ---: | ---: | ---: |
| BLAS mul! | 0 | 1.4 / 1.41 | 0.151 / 0.153 | 0.152 / 0.152 |
| classical | 1 | 0.466 / 0.472 | 0.0797 / 0.0799 | 0.0793 / 0.08 |
| classical | 2 | 0.324 / 0.331 | 0.05 / 0.0501 | 0.0499 / 0.05 |
| classical | 3 | 0.314 / 0.321 | 0.0429 / 0.0431 | 0.0429 / 0.0431 |
| Strassen | 1 | 2.2 / 2.24 | 0.311 / 0.315 | 0.317 / 0.321 |
| Strassen | 2 | 3.92 / 4.07 | 0.719 / 0.728 | 0.731 / 0.738 |
| Strassen | 3 | 9.49 / 9.88 | 2.04 / 2.09 | 2.05 / 2.09 |
| Strassen–Winograd | 1 | 0.549 / 0.558 | 0.547 / 0.556 | 0.555 / 0.569 |
| Strassen–Winograd | 2 | 0.788 / 0.808 | 2.26 / 2.33 | 2.25 / 2.35 |
| Strassen–Winograd | 3 | 2.91 / 3.19 | 10.9 / 12.7 | 10.7 / 11.9 |
| DPS 48 rational | 1 | 2 / 2.02 | 0.349 / 0.351 | 0.354 / 0.358 |
| DPS 48 rational | 2 | 3.4 / 3.42 | 0.973 / 0.98 | 0.975 / 0.995 |
| DPS 48 rational | 3 | 7.76 / 7.95 | 3.31 / 3.35 | 3.29 / 3.4 |
| DPS 48 accurate | 1 | 1.35 / 1.36 | 0.248 / 0.249 | 0.253 / 0.254 |
| DPS 48 accurate | 2 | 1.65 / 1.68 | 0.501 / 0.507 | 0.507 / 0.514 |
| DPS 48 accurate | 3 | 2.57 / 2.62 | 1.23 / 1.24 | 1.24 / 1.26 |
| DPS 48 accurate\_261 | 1 | 1.25 / 1.26 | 0.247 / 0.249 | 0.25 / 0.252 |
| DPS 48 accurate\_261 | 2 | 1.44 / 1.45 | 0.494 / 0.499 | 0.497 / 0.502 |
| DPS 48 accurate\_261 | 3 | 2.24 / 2.31 | 1.2 / 1.22 | 1.21 / 1.22 |

Max-norm error `e_max`, median / max over 10 seeds, in units of `eps(Float64)`:

| Scheme | ℓ | uniform [0,1] | uniform [−1,1] | normal |
| :--- | ---: | ---: | ---: | ---: |
| BLAS mul! | 0 | 544 / 576 | 128 / 176 | 18.3 / 23.9 |
| classical | 1 | 192 / 192 | 40 / 48 | 6.79 / 7.97 |
| classical | 2 | 128 / 128 | 24 / 32 | 3.35 / 3.98 |
| classical | 3 | 64 / 128 | 17 / 24 | 3.33 / 3.98 |
| Strassen | 1 | 1.28e+03 / 1.54e+03 | 196 / 225 | 33.7 / 43.8 |
| Strassen | 2 | 3.39e+03 / 3.58e+03 | 526 / 562 | 82.4 / 103 |
| Strassen | 3 | 1.28e+04 / 1.36e+04 | 2.06e+03 / 2.42e+03 | 334 / 408 |
| Strassen–Winograd | 1 | 256 / 320 | 369 / 460 | 61.1 / 86.6 |
| Strassen–Winograd | 2 | 464 / 512 | 1.47e+03 / 2.13e+03 | 225 / 304 |
| Strassen–Winograd | 3 | 2.22e+03 / 2.5e+03 | 8.21e+03 / 1.14e+04 | 1.22e+03 / 1.58e+03 |
| DPS 48 rational | 1 | 1.02e+03 / 1.47e+03 | 163 / 176 | 25.7 / 33.9 |
| DPS 48 rational | 2 | 2.26e+03 / 2.82e+03 | 380 / 420 | 61.1 / 67.7 |
| DPS 48 rational | 3 | 6.37e+03 / 7.1e+03 | 1.27e+03 / 1.39e+03 | 198 / 261 |
| DPS 48 accurate | 1 | 1.18e+03 / 1.54e+03 | 130 / 162 | 20.9 / 25.9 |
| DPS 48 accurate | 2 | 3.26e+03 / 3.78e+03 | 228 / 284 | 34.7 / 45.5 |
| DPS 48 accurate | 3 | 7.49e+03 / 1.13e+04 | 566 / 640 | 82.9 / 114 |
| DPS 48 accurate\_261 | 1 | 640 / 704 | 112 / 124 | 17.7 / 23.2 |
| DPS 48 accurate\_261 | 2 | 960 / 1.09e+03 | 204 / 212 | 30.1 / 35.4 |
| DPS 48 accurate\_261 | 3 | 1.63e+03 / 2.11e+03 | 470 / 503 | 74 / 86.1 |

Float32 gives the same picture. In units of `eps(Float32)`, every normwise cell is within
15% of the Float64 value. The max-norm cells differ more where the errors are only a few
ulps, because there the Float64 values come out as round powers of two (64, 128). Run the
script for the full tables.

## Findings

1. **The accurate variant is clearly more accurate normwise.** At ℓ = 3 its normwise error
   is 2.6 to 3.0 times smaller than the rational scheme's, on all three distributions. It is
   also smaller than Strassen's at the same block size: 3.7 times smaller on [0,1], and
   about 1.7 times smaller on [−1,1] and normal.
2. **The rational scheme is not uniformly better than Strassen.** On [0,1] it beats Strassen
   at every level. On the zero-mean distributions it is worse at every level (3.3 against
   2.0 eps at ℓ = 3).
3. **In max-norm the picture depends on the data.** On zero-mean data the accurate variant
   gives 2.2 to 2.4 times smaller max-norm error than the rational scheme at ℓ = 3. On
   uniform [0,1] data it is slightly worse: median 7.5e3 against 6.4e3 eps, and max 1.1e4
   against 7.1e3. This is under naive evaluation; it does not test the paper's claim about
   its own straight-line program.
4. **The later `accurate_261` coefficients are the best 48 scheme in every column**, and
   much better in max-norm on [0,1] (1.6e3 against 7.5e3 eps at ℓ = 3).
5. **Strassen–Winograd** is the most accurate fast scheme on [0,1] up to ℓ = 2; at ℓ = 3
   both accurate 48 variants overtake it. On zero-mean data it is the least accurate at
   every level, reaching 11 eps normwise at ℓ = 3.
6. **Blocked classical multiplication** is more accurate than one BLAS call. Blocking acts
   like partial pairwise summation. It is the reference that every fast scheme loses to.

All errors stay small in absolute terms: at most 15 eps normwise for every scheme up to
ℓ = 3. The open question is how they grow with more levels and larger `N`. That needs the
fast recursive driver (v0.2), because the reference evaluator is too slow beyond `N` of a
few thousand.
