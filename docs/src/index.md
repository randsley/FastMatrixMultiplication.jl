# FastMatrixMultiplication.jl

Recursive fast matrix multiplication from published bilinear (tensor-decomposition) schemes, such as Strassen and the rational 4x4x4:48 algorithm. Each scheme is verified exactly over the rationals before code generation, and runs on floating-point and exact element types.

## Usage

```julia
using FastMatrixMultiplication
A, B = rand(4096, 4096), rand(4096, 4096)

C = fastmul(A, B)                                  # Strassen–Winograd, BLAS below the cut-off
plan = plan_fastmul(dps48(:accurate_261), A, B)    # programs and workspace for this size
fastmul!(C, A, B, plan)                            # reuses the plan, allocates nothing
```

A plan applies the scheme recursively while the blocks stay at or above the cut-off, and peels off the rows and columns that do not divide. The default cut-off is provisional: until the performance study is done, these docs make no claim that `fastmul` is faster than `mul!` on any machine.

## Prior work

This package builds on earlier work, which it credits:

- Benson and Ballard's code generator for practical fast matrix multiplication [Benson2015](@citet).
- The Lille catalogue of fast matrix multiplication algorithms [SedoglavicFMM](@cite) and the PLinOpt straight-line program tools [PLinOpt](@cite).
- Perminov's flip-graph catalogue of schemes in small formats [Perminov2026](@cite).
- Ian McInerney's Julia prototype of the same name [McInerney2023](@cite).
