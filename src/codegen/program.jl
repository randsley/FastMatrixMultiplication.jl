# A scheme compiled to a program: an ordered list of block operations over numbered
# workspace slots, run by a small interpreter. One program runs one recursion level; the
# driver supplies what a product does (a `mul!` at a leaf, or a recursive call).

# Operand references: `+i` is block `i` of the input (column-major block index, as in the
# scheme's U, V rows), `-s` is workspace slot `s` of the same side.

"""
    CombineOp{T}

`slot ← Σ coefs[t] ⋅ operand(srcs[t])` on side `side` (`1` for `A`, `2` for `B`). Sources are
input blocks (`> 0`) or slots (`< 0`) of the same side.
"""
struct CombineOp{T}
    side::Int
    slot::Int
    srcs::Vector{Int}
    coefs::Vector{T}
end

"""
    MultiplyOp{T}

Product `r` of the scheme: `operand(a) ⋅ operand(b)`, scaled by `scale`. With one target it is
written straight into that block of `C` (`C_t ← β C_t + scale ⋅ coef ⋅ a b`, `β = 0` on the first
write to the block). With several it goes to product slot `pslot` and is then added to each
target.
"""
struct MultiplyOp{T}
    a::Int
    b::Int
    scale::T
    pslot::Int                # 0 when written straight into C
    targets::Vector{Int}      # C blocks (column-major block index)
    coefs::Vector{T}
    first::Vector{Bool}       # first write to that C block: overwrite, do not accumulate
end

"""
    SchemeProgram{T}(s::BilinearScheme)
    SchemeProgram(s::BilinearScheme, T::Type)

One recursion level of the scheme `s` compiled to a straight-line program over blocks with
coefficients of type `T`: linear combinations of `A` and `B` blocks into workspace slots,
products, and accumulation into `C` blocks. Temporaries are assigned to as few slots as
their lifetimes allow, an operand that is a single block is used in place (its coefficient
folded into the product), and a product that feeds one `C` block is written straight into
it.

The scheme is verified first; an `ArgumentError` is thrown if it fails, or if `T` is an
integer type and a coefficient is not an integer (silently promoting would change the
element type of the result).

```jldoctest
julia> prog = SchemeProgram(strassen(), Float64)
SchemeProgram{Float64} "Strassen" ⟨2,2,2⟩: 7 products, 10 combinations, 1 + 1 + 1 slots

julia> A = rand(4, 4); B = rand(4, 4);

julia> run_program(prog, A, B) ≈ A * B
true
```
"""
struct SchemeProgram{T}
    name::String
    format::NTuple{3,Int}
    ops::Vector{Union{CombineOp{T},MultiplyOp{T}}}
    nslots::NTuple{3,Int}     # A-side, B-side and product slots
end

SchemeProgram(s::BilinearScheme, ::Type{T}) where {T} = SchemeProgram{T}(s)

function SchemeProgram{T}(s::BilinearScheme) where {T}
    isvalid_scheme(s) ||
        throw(ArgumentError("scheme \"$(s.name)\" does not verify; refusing to compile it"))
    _coef(x) = (T <: Integer && !isinteger(x)) ?
        throw(ArgumentError("scheme \"$(s.name)\" has the non-integer coefficient $x, " *
                            "which an integer element type $T cannot hold")) : convert(T, x)
    for X in (s.U, s.V, s.W), x in X
        _coef(x)
    end
    r = rank(s)
    # Stage 1: single-assignment program. Each side's temporaries are numbered 1, 2, …;
    # a temporary's definition is (srcs, coefs) with srcs > 0 input blocks, < 0 temporaries.
    defs = (Tuple{Vector{Int},Vector{T}}[], Tuple{Vector{Int},Vector{T}}[])
    operand = Matrix{Int}(undef, 2, r)     # ref per side and product
    scale = ones(T, r)
    for side in 1:2, q in 1:r
        col = side == 1 ? view(s.U, :, q) : view(s.V, :, q)
        nz = findall(!iszero, col)
        if length(nz) == 1
            operand[side, q] = nz[1]
            scale[q] *= _coef(col[nz[1]])
        else
            push!(defs[side], (nz, T[_coef(col[i]) for i in nz]))
            operand[side, q] = -length(defs[side])
        end
    end
    # Stage 2: schedule (definitions on demand, products in order) and allocate slots.
    lastuse = (zeros(Int, length(defs[1])), zeros(Int, length(defs[2])))
    order = Tuple{Symbol,Int,Int}[]        # (:def, side, temp) or (:mul, q, 0)
    defined = (falses(length(defs[1])), falses(length(defs[2])))
    function define!(side, t)
        defined[side][t] && return
        for src in defs[side][t][1]
            src < 0 && define!(side, -src)
        end
        push!(order, (:def, side, t))
        defined[side][t] = true
    end
    for q in 1:r
        for side in 1:2
            operand[side, q] < 0 && define!(side, -operand[side, q])
        end
        push!(order, (:mul, q, 0))
    end
    for (pos, (kind, x, t)) in enumerate(order)
        if kind === :def
            for src in defs[x][t][1]
                src < 0 && (lastuse[x][-src] = pos)
            end
        else
            for side in 1:2
                o = operand[side, x]
                o < 0 && (lastuse[side][-o] = pos)
            end
        end
    end
    slotof = (zeros(Int, length(defs[1])), zeros(Int, length(defs[2])))
    free = (Int[], Int[])
    nslot = [0, 0, 0]
    function release!(side, pos, refs)
        for o in refs
            o < 0 && lastuse[side][-o] == pos && push!(free[side], slotof[side][-o])
        end
    end
    ops = Union{CombineOp{T},MultiplyOp{T}}[]
    written = falses(size(s.W, 1))
    for (pos, (kind, x, t)) in enumerate(order)
        if kind === :def
            # Take a slot before releasing the sources, so a slot is never both read and
            # written by one operation.
            slot = isempty(free[x]) ? (nslot[x] += 1) : pop!(free[x])
            slotof[x][t] = slot
            srcs, coefs = defs[x][t]
            push!(ops, CombineOp{T}(x, slot,
                                    [o > 0 ? o : -slotof[x][-o] for o in srcs], coefs))
            release!(x, pos, srcs)
        else
            q = x
            targets = findall(!iszero, view(s.W, :, q))
            coefs = T[_coef(s.W[i, q]) for i in targets]
            first = [!written[i] for i in targets]
            written[targets] .= true
            pslot = length(targets) == 1 ? 0 : 1
            pslot == 1 && (nslot[3] = 1)
            ref(side) = (o = operand[side, q]; o > 0 ? o : -slotof[side][-o])
            push!(ops, MultiplyOp{T}(ref(1), ref(2), scale[q], pslot, targets, coefs, first))
            release!(1, pos, (operand[1, q],))
            release!(2, pos, (operand[2, q],))
        end
    end
    all(written) || throw(ArgumentError("scheme \"$(s.name)\" never writes some block of C"))
    return SchemeProgram{T}(s.name, s.format, ops, (nslot[1], nslot[2], nslot[3]))
end

LinearAlgebra.rank(p::SchemeProgram) = count(op -> op isa MultiplyOp, p.ops)

function Base.show(io::IO, p::SchemeProgram{T}) where {T}
    n, m, k = p.format
    print(io, "SchemeProgram{", T, "} \"", p.name, "\" ⟨", n, ",", m, ",", k, "⟩: ",
          rank(p), " products, ", count(op -> op isa CombineOp, p.ops), " combinations, ",
          p.nslots[1], " + ", p.nslots[2], " + ", p.nslots[3], " slots")
end

# Block `idx` (column-major block index) of X split into `rows` block rows of size h × w.
function _block(X, idx, rows, h, w)
    i, j = _blockindex(idx, rows)
    return view(X, (i-1)*h+1:i*h, (j-1)*w+1:j*w)
end

# dst ← Σ coefs[t] ⋅ operand(srcs[t]), where an operand is a block of X (h × w blocks, `rows`
# block rows) or a slot. One column at a time, so each column of dst stays in cache while
# every term is added: one write of dst, one read of each source. Branching on the operand
# kind keeps each inner loop on one concrete array type, with no allocation.
function _combine!(dst, X, rows, h, w, slots, srcs, coefs)
    for j in axes(dst, 2)
        for t in eachindex(srcs)
            o, c = srcs[t], coefs[t]
            if o > 0
                _axpy_column!(dst, c, _block(X, o, rows, h, w), j, t == 1)
            else
                _axpy_column!(dst, c, slots[-o], j, t == 1)
            end
        end
    end
    return dst
end

function _axpy_column!(dst, c, Y, j, overwrite::Bool)
    if overwrite
        @inbounds @simd for i in axes(dst, 1)
            dst[i, j] = c * Y[i, j]
        end
    else
        @inbounds @simd for i in axes(dst, 1)
            dst[i, j] += c * Y[i, j]
        end
    end
    return dst
end

# dst ← β dst + α X, with β = 0 meaning overwrite (never reads dst).
function _accumulate!(dst, X, α, overwrite::Bool)
    if overwrite
        dst .= α .* X
    else
        dst .+= α .* X
    end
    return dst
end

# Default product: 5-argument `mul!`, but straight to `BLAS.gemm!` for BLAS element types on
# strided arrays. On Julia 1.10, `mul!(C, A, B, α, β)` chooses an internal type from the
# run-time values of α and β, so every call dispatches dynamically and allocates; calling
# gemm! avoids that on every Julia version.
_leafmul!(D, X, Y, α, β) = mul!(D, X, Y, α, β)
function _leafmul!(D::StridedMatrix{T}, X::StridedMatrix{T}, Y::StridedMatrix{T}, α,
                   β) where {T<:LinearAlgebra.BlasFloat}
    return BLAS.gemm!('N', 'N', convert(T, α), X, Y, convert(T, β), D)
end

# product!(D, operand_A(oa), operand_B(ob), α, β). An operand is a view of an input block or a
# slot matrix; branching on both keeps every call on concrete types (a Union-typed operand
# would be boxed and dispatched at run time on every product).
function _multiply!(product!::F, D, A, B, oa, ob, (n, m, a, k, b), Aslots, Bslots, α,
                    β) where {F}
    if oa > 0
        X = _block(A, oa, n, a, k)
        ob > 0 ? product!(D, X, _block(B, ob, m, k, b), α, β) : product!(D, X, Bslots[-ob], α, β)
    else
        X = Aslots[-oa]
        ob > 0 ? product!(D, X, _block(B, ob, m, k, b), α, β) : product!(D, X, Bslots[-ob], α, β)
    end
    return D
end

"""
    run_program!(C, A, B, prog, slots; product! = mul!)

Run one level of `prog`: split `A`, `B`, `C` into blocks of the program's format, and compute
`C = A B`, calling `product!(D, X, Y, α, β)` (5-argument `mul!` semantics) for each product.
`slots = (Aslots, Bslots, Pslots)` are vectors of preallocated block-sized matrices, at least
`prog.nslots` of each. The driver passes a recursive `product!`; the default is `mul!`, or
`BLAS.gemm!` directly for BLAS element types on strided arrays. With preallocated slots
the default allocates nothing.
"""
function run_program!(C, A, B, prog::SchemeProgram, slots;
                      product!::F = _leafmul!) where {F}
    n, m, p = prog.format
    a, k, b = size(A, 1) ÷ n, size(A, 2) ÷ m, size(B, 2) ÷ p
    Aslots, Bslots, Pslots = slots
    for op in prog.ops
        if op isa CombineOp
            if op.side == 1
                _combine!(Aslots[op.slot], A, n, a, k, Aslots, op.srcs, op.coefs)
            else
                _combine!(Bslots[op.slot], B, m, k, b, Bslots, op.srcs, op.coefs)
            end
        elseif op.pslot == 0
            D = _block(C, op.targets[1], n, a, b)
            _multiply!(product!, D, A, B, op.a, op.b, (n, m, a, k, b), Aslots, Bslots,
                       op.scale * op.coefs[1], !op.first[1])
        else
            P = Pslots[op.pslot]
            _multiply!(product!, P, A, B, op.a, op.b, (n, m, a, k, b), Aslots, Bslots,
                       op.scale, false)
            for (t, c, f) in zip(op.targets, op.coefs, op.first)
                _accumulate!(_block(C, t, n, a, b), P, c, f)
            end
        end
    end
    return C
end

"""
    run_program(prog, A, B)

Allocating one-level run of `prog`: `A * B` with the program applied once and `mul!` on the
blocks. Sizes must be divisible by the format. Mainly for tests and examples; the recursive
driver is `fastmul!`.
"""
function run_program(prog::SchemeProgram{S}, A::AbstractMatrix, B::AbstractMatrix) where {S}
    n, m, p = prog.format
    size(A, 2) == size(B, 1) || throw(DimensionMismatch("A is $(size(A)) but B is $(size(B))"))
    (size(A, 1) % n == 0 && size(A, 2) % m == 0 && size(B, 2) % p == 0) ||
        throw(DimensionMismatch("sizes $(size(A)) and $(size(B)) are not divisible by " *
                                "the format ⟨$n,$m,$p⟩"))
    T = promote_type(eltype(A), eltype(B), S)
    a, k, b = size(A, 1) ÷ n, size(A, 2) ÷ m, size(B, 2) ÷ p
    C = similar(A, T, size(A, 1), size(B, 2))
    slots = ([similar(A, T, a, k) for _ in 1:prog.nslots[1]],
             [similar(B, T, k, b) for _ in 1:prog.nslots[2]],
             [similar(C, T, a, b) for _ in 1:prog.nslots[3]])
    return run_program!(C, A, B, prog, slots)
end
