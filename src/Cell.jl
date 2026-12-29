@enum OperatorKind::UInt8 Padding Site Flip Bond

"""Immutable event. Site and Flip refer to the same site on both legs."""
struct Operator
    kind::OperatorKind
    sites::NTuple{2,Int}
end
const PAD = Operator(Padding, (1,1))
@inline is_endpoint(op) = op.kind == Site || op.kind == Flip
@inline code(x::Bool, y::Bool) = (Int(x) << 1) | Int(y)
@inline code(state, i, j) = code(state[i], state[j])

abstract type Boundary end
struct Thermal <: Boundary
    β::Float64
end
struct Projector <: Boundary end

"""
A compressed operator string. The initial state and Flip events determine
every time slice. Callback arguments are borrowed for one measurement.
"""
mutable struct Cell{B<:Boundary}
    model::SSEModel
    boundary::B
    initial::Vector{Bool}
    ops::Vector{Operator}
    n::Int
end

expansion_order(c::Cell{Thermal}) = c.n
site_identity_count(c::Cell{Projector}) = c.n
Base.length(c::Cell) = length(c.ops)
Base.firstindex(::Cell) = 1
Base.lastindex(c::Cell) = length(c)
Base.copy(c::Cell) = Cell(c.model, c.boundary, copy(c.initial), copy(c.ops), c.n)

# Compatibility names are computed from the compressed representation.
function Base.getproperty(c::Cell, key::Symbol)
    key === :M && return length(getfield(c, :ops))
    key === :L && return getfield(c, :model).L
    key === :type && return getfield(c, :boundary) isa Thermal ? "finite-T" : "zero-T"
    key === :slices && return snapshots(c, 1:length(c))
    return getfield(c, key)
end
Base.propertynames(c::Cell, private::Bool=false) = (fieldnames(typeof(c))..., :M, :L, :type, :slices)

"""Reconstruct the occupation after p operators (0 ≤ p ≤ M) in a reusable buffer."""
function state_at!(dst::AbstractVector{Bool}, c::Cell, p::Integer)
    0 <= p <= c.M || throw(BoundsError(c, p))
    Base.require_one_based_indexing(dst)
    length(dst) == c.L || throw(DimensionMismatch("expected a buffer of length L"))
    Base.mightalias(dst, c.initial) && throw(ArgumentError("buffer aliases cell.initial"))
    copyto!(dst, c.initial)
    for k in 1:p
        op = c.ops[k]
        if op.kind == Flip
            i = op.sites[1]
            dst[i] = !dst[i]
        end
    end
    return dst
end
state_at(c::Cell, p::Integer) = state_at!(similar(c.initial), c, p)

"""Average occupancy at a thermal boundary, or the projector midpoint."""
density(c::Cell{Thermal}) = count(c.initial) / c.L
density(c::Cell{Projector}) = count(state_at(c, c.M÷2)) / c.L

"""
Open-edge local energy for equal-amplitude trial states. Its expectation is
S − Z_(K+1)/Z_K, the Rayleigh quotient at even full length K.
"""
function boundary_energy(c::Cell{Projector})
    model = c.model
    x = c.initial
    e = -c.L*(model.Ω/2) - model.δ*count(x)
    for j in 2:c.L
        x[j] || continue
        for i in 1:j-1
            x[i] && (e += model.V[i,j])
        end
    end
    return e
end

"""Materialized snapshot for inspecting a time slice. Edits do not change the chain."""
struct CellSlice
    kind::OperatorKind
    sites::NTuple{2,Int}
    in_stat::Vector{Bool}
    out_stat::Vector{Bool}
    value::Float64
end
function Base.getproperty(s::CellSlice, key::Symbol)
    key === :type && return ("0,0","1,a","-1,a","1,b")[Int(getfield(s,:kind))+1]
    return getfield(s, key)
end
Base.propertynames(::CellSlice, private::Bool=false) = (fieldnames(CellSlice)..., :type)

@inline function weight(model, op, x)
    op.kind == Padding && return 1.0
    is_endpoint(op) && return model.Ω/2
    i,j = op.sites
    return model.weights[i,j][1+code(x,i,j)]
end
function snapshot(c::Cell, p, before)
    op = c.ops[p]
    after = copy(before)
    i = op.sites[1]
    op.kind == Flip && (after[i] = !after[i])
    return CellSlice(op.kind, op.sites, before, after, weight(c.model, op, before))
end
Base.getindex(c::Cell, p::Int) = snapshot(c, p, state_at(c, p-1))
function snapshots(c::Cell, r::UnitRange{Int})
    isempty(r) && return CellSlice[]
    checkbounds(c.ops, r)
    x = state_at(c, first(r)-1)
    result = CellSlice[]
    sizehint!(result, length(r))
    for p in r
        s = snapshot(c, p, x)
        push!(result, s)
        x = copy(s.out_stat)
    end
    return result
end
Base.getindex(c::Cell, r::UnitRange{Int}) = snapshots(c, r)
function Base.show(io::IO, c::Cell)
    print(io, "Cell(", c.type, ", L=", c.L, ", M=", c.M, ", n=", c.n, ")")
end

"""Check legal events, positive weights, operator counts and imaginary-time closure."""
function check(c::Cell)
    thermal = c.boundary isa Thermal
    length(c.initial) == c.L && c.M > 0 || error("invalid configuration dimensions")
    !thermal && isodd(c.M) && error("odd projector length")
    x = copy(c.initial)
    n = 0
    for (p, op) in enumerate(c.ops)
        i,j = op.sites
        1 <= i <= j <= c.L && (i < j) == (op.kind == Bond) || error("invalid sites at $p")
        !thermal && op.kind == Padding && error("padding in projector at $p")
        w = weight(c.model, op, x)
        isfinite(w) && w > 0 || error("invalid matrix element at $p")
        op.kind == Flip && (x[i] = !x[i])
        n += thermal ? op.kind != Padding : op.kind == Site
    end
    thermal && x != c.initial && error("world lines do not close")
    n == c.n || error("operator count is inconsistent")
    return "all proper"
end
