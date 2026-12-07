"""
    FastMatrixMultiplication

Recursive fast matrix multiplication from published bilinear (tensor-decomposition) schemes, such as Strassen and the rational 4x4x4:48 algorithm. Each scheme is verified exactly over the rationals before code generation, and runs on floating-point and exact element types.
"""
module FastMatrixMultiplication

include("schemes/types.jl")
include("schemes/verify.jl")
include("schemes/analysis.jl")
include("schemes/builtin.jl")
include("io/perminov.jl")
include("io/sms.jl")
include("codegen/kernels.jl")
include("recursive.jl")
include("api.jl")

end # module
