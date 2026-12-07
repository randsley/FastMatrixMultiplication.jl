# FastMatrixMultiplication.jl

[![CI](https://github.com/randsley/FastMatrixMultiplication.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/randsley/FastMatrixMultiplication.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Dev docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://randsley.github.io/FastMatrixMultiplication.jl/dev/)

Recursive fast matrix multiplication from published bilinear (tensor-decomposition) schemes, such as Strassen and the rational 4x4x4:48 algorithm. Each scheme is verified exactly over the rationals before code generation, and runs on floating-point and exact element types.

Planned features:

- A `BilinearScheme` type for any `<n,m,p>` tensor decomposition
- Exact verification over the rationals before any code is generated
- Import from Perminov's flip-graph catalogue, the Lille FMM catalogue and PLinOpt
- Recursive execution on blocks with a tuned cut-off to BLAS
- Element types: Float32/64, Complex, BigInt, Rational, and Nemo rings via an extension

The tensor-scheme design follows earlier work by Ian McInerney ([imciner2/FastMatrixMultiplication.jl](https://github.com/imciner2/FastMatrixMultiplication.jl)) and Benson & Ballard's code generator (PPoPP 2015).

Status: early development, not yet registered.
