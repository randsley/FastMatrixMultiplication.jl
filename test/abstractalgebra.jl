# Tests of the AbstractAlgebra extension, with rings from AbstractAlgebra and Nemo.
# Run in a separate process from runtests.jl, like gpuarrays.jl, so that loading these
# packages cannot change the allocation tests of the main suite.
using Test
using FastMatrixMultiplication
using FastMatrixMultiplication: CombineOp, MultiplyOp, AccumulateOp, _ringprogram
import AbstractAlgebra
using Nemo

const FMM = FastMatrixMultiplication

coefs(p) = reduce(vcat, (o isa CombineOp ? o.coefs : o isa MultiplyOp ? [o.alpha] : [o.coef]
                         for o in p.ops))
structure(o::CombineOp) = (:combine, o.side, o.slot, o.srcs)
structure(o::MultiplyOp) = (:multiply, o.a, o.b, o.dest, o.overwrite)
structure(o::AccumulateOp) = (:accumulate, o.src, o.dest, o.overwrite)

@testset "AbstractAlgebra extension" begin
    @test Base.get_extension(FMM, :FastMatrixMultiplicationAbstractAlgebraExt) !== nothing

    Qx, x = QQ["x"]
    K, a = number_field(x^3 - 2, "a")
    Zy, y = polynomial_ring(ZZ, "y")
    rings_all = Any[ZZ, QQ, Native.GF(7), Native.GF(2), GF(next_prime(ZZ(2)^70)), K, Zy,
                    AbstractAlgebra.GF(7), AbstractAlgebra.QQ, AbstractAlgebra.ZZ,
                    AbstractAlgebra.residue_ring(AbstractAlgebra.ZZ, 6)[1]]
    # Rings where 2 (the only denominator of the built-in schemes besides 4) is a unit.
    halves = Any[QQ, Native.GF(7), GF(next_prime(ZZ(2)^70)), K, AbstractAlgebra.GF(7),
                 AbstractAlgebra.QQ]
    noHalves = Any[ZZ, Native.GF(2), Zy, AbstractAlgebra.ZZ,
                   AbstractAlgebra.residue_ring(AbstractAlgebra.ZZ, 6)[1]]

    @testset "integer schemes map into every ring: $R" for R in rings_all,
            s in (strassen(), strassen_winograd(), classical_scheme(2, 2, 2))
        ref = SchemeProgram{Rational{BigInt}}(s)
        p = _ringprogram(s, R)
        @test p isa SchemeProgram{elem_type(R)}
        @test (p.name, p.format, p.nslots) == (ref.name, ref.format, ref.nslots)
        @test structure.(p.ops) == structure.(ref.ops)
        @test all(c -> AbstractAlgebra.parent(c) == R, coefs(p))
        @test coefs(p) == [R(Integer(c)) for c in coefs(ref)]
        @test _ringprogram(s, R; cse = false).ops |> length ==
              length(SchemeProgram{Rational{BigInt}}(s; cse = false).ops)
    end

    @testset "rational coefficients where the denominator is a unit: $R" for R in halves
        s = dps48(:accurate_261)
        ref = SchemeProgram{Rational{BigInt}}(s)
        p = _ringprogram(s, R)
        @test structure.(p.ops) == structure.(ref.ops)
        # c = n/d in R means d c = n, which also holds after reduction modulo p.
        @test all(R(denominator(c)) * cR == R(numerator(c)) for (c, cR) in zip(coefs(ref), coefs(p)))
        @test any(c -> !isinteger(c), coefs(ref))    # the test does exercise a fraction
    end
    @test _ringprogram(dps48(:accurate_261), Native.GF(7)) |> coefs |> Set ⊆
          Set(Native.GF(7).(0:6))

    @testset "rational coefficients refused where 2 is not a unit: $R" for R in noHalves
        err = try
            _ringprogram(dps48(:accurate_261), R); nothing
        catch e
            e
        end
        @test err isa ArgumentError
        @test occursin("not a unit", sprint(showerror, err))
    end

    @testset "programs as input" begin
        R = Native.GF(7)
        @test structure.(_ringprogram(SchemeProgram(strassen(), Int), R).ops) ==
              structure.(SchemeProgram(strassen(), Int).ops)
        @test coefs(_ringprogram(SchemeProgram(dps48(:accurate_261), Rational{Int}), R)) ==
              coefs(_ringprogram(dps48(:accurate_261), R))
        # A program already over R is kept; one over another ring with the same element
        # type, or with floating-point coefficients, is refused.
        p7 = _ringprogram(strassen_winograd(), R)
        @test coefs(_ringprogram(p7, R)) == coefs(p7)
        @test_throws ArgumentError _ringprogram(p7, Native.GF(11))
        @test_throws ArgumentError _ringprogram(SchemeProgram(strassen(), Float64), R)
    end
end
