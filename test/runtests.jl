using FastMatrixMultiplication
using Test
using Aqua
using JET

@testset "FastMatrixMultiplication" begin
    @testset "Code quality (Aqua)" begin
        # stale_deps is off while src/ is still stubs; re-enable once the declared deps are used.
        Aqua.test_all(FastMatrixMultiplication; stale_deps = false)
    end
    @testset "Static analysis (JET)" begin
        JET.test_package(FastMatrixMultiplication; target_modules = (FastMatrixMultiplication,))
    end
end
