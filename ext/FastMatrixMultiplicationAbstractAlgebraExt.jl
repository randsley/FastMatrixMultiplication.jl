# Fast matrix multiplication for AbstractAlgebra matrices (`MatElem`), and so for Nemo's,
# which are AbstractAlgebra matrices too: number fields, polynomial rings, finite fields,
# integers and rationals backed by FLINT.
module FastMatrixMultiplicationAbstractAlgebraExt

using FastMatrixMultiplication: FastMatrixMultiplication, BilinearScheme, SchemeProgram
import AbstractAlgebra
using AbstractAlgebra: elem_type, is_unit

# Ring elements are built from their parent `R`, so scheme coefficients are mapped once, when
# the program is built. A rational coefficient needs its denominator to be a unit of `R`; a
# scheme with 1/2 is refused over ℤ, ℤ[y] or in characteristic 2, as it is for `Int`.
_ringcoef(R, c::Integer, name) = R(c)
function _ringcoef(R, c::Rational, name)
    isone(denominator(c)) && return R(numerator(c))
    d = R(denominator(c))
    is_unit(d) ||
        throw(ArgumentError("scheme \"$name\" has the coefficient $c, but " *
                            "$(denominator(c)) is not a unit in $R"))
    return R(numerator(c)) * inv(d)
end
# Coefficients already in `R` (a program built for this ring) are kept; elements of another
# ring with the same element type, such as GF(7) and GF(11), are refused.
_ringcoef(R, c, name) = (c isa elem_type(R) && AbstractAlgebra.parent(c) == R) ? c :
    throw(ArgumentError("program \"$name\" has the coefficient $c of type $(typeof(c)); " *
                        "only integer and rational coefficients, or elements of $R, can be " *
                        "used in $R"))

function FastMatrixMultiplication._ringprogram(s::BilinearScheme, R; cse::Bool = true)
    p = SchemeProgram{Rational{BigInt}}(s; cse)
    return FastMatrixMultiplication._mapcoefs(c -> _ringcoef(R, c, s.name), p, elem_type(R))
end
function FastMatrixMultiplication._ringprogram(p::SchemeProgram, R; cse::Bool = true)
    return FastMatrixMultiplication._mapcoefs(c -> _ringcoef(R, c, p.name), p, elem_type(R))
end

end # module
