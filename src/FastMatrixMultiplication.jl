"""
    FastMatrixMultiplication

Recursive fast matrix multiplication from published bilinear (tensor-decomposition) schemes,
such as Strassen and the rational 4x4x4:48 algorithm. Each scheme is verified exactly over the
rationals before use. This is early development: schemes, verification and a reference
evaluator exist; fast kernels and the recursive driver do not yet.
"""
module FastMatrixMultiplication

using LinearAlgebra
import JSON

export BilinearScheme, VerificationResult, verify, isvalid_scheme, evaluate
export recursive_exponent, addition_count, growth_factor, error_bound_exponent
export classical_scheme, strassen, strassen_winograd, dps48
export read_sms, read_perminov
export SchemeProgram, run_program, run_program!

include("schemes/types.jl")
include("schemes/verify.jl")
include("schemes/evaluate.jl")
include("schemes/compose.jl")
include("schemes/analysis.jl")
include("schemes/builtin.jl")
include("io/perminov.jl")
include("io/sms.jl")
include("codegen/cse.jl")
include("codegen/program.jl")
include("recursive.jl")
include("api.jl")

end # module
