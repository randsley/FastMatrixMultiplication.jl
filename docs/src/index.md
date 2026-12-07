# FastMatrixMultiplication.jl

Recursive fast matrix multiplication from published bilinear (tensor-decomposition) schemes, such as Strassen and the rational 4x4x4:48 algorithm. Each scheme is verified exactly over the rationals before code generation, and runs on floating-point and exact element types.

## Prior work

This package builds on earlier work, which it credits:

- Benson and Ballard's code generator for practical fast matrix multiplication [Benson2015](@citet).
- The Lille catalogue of fast matrix multiplication algorithms [SedoglavicFMM](@cite) and the PLinOpt straight-line program tools [PLinOpt](@cite).
- Perminov's flip-graph catalogue of schemes in small formats [Perminov2025](@cite).
- Ian McInerney's Julia prototype of the same name [McInerney2023](@cite).
