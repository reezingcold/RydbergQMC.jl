# At most two entries in the per-site event lists for each operator.
# The lists survive across sweeps. Bond occupations are zero-based 00..11.
struct Sampler{B<:Boundary,R<:AbstractRNG}
    cell::Cell{B}
    rng::R
    state::Vector{Bool}
    events::Vector{Vector{Int}}
    bits::Vector{Int}
end

function make_sampler(model, b, M, rng, initial)
    M > 0 || throw(ArgumentError("M must be positive"))
    x = isnothing(initial) ? rand(rng, Bool, model.L) : collect(Bool, initial)
    length(x) == model.L || throw(DimensionMismatch("expected L occupations"))
    thermal = b isa Thermal
    ops = fill(thermal ? PAD : Operator(Site,(1,1)), M)
    c = Cell(model, b, x, ops, thermal ? 0 : M)
    return Sampler(c, rng, similar(x), [Int[] for _ in 1:model.L], zeros(Int,M))
end

"""Build an independent thermal chain. M is the fixed expansion cutoff."""
function thermal_sampler(model::SSEModel, β::Real, M::Integer;
                         rng::AbstractRNG=Random.default_rng(), initial=nothing)
    b = positive_beta(β)
    isfinite(b*model.proposals.total) || throw(ArgumentError("β times proposal mass overflows"))
    return make_sampler(model, Thermal(b), Int(M), rng, initial)
end

"""Build an open-boundary projector. M is the full (even) length."""
function projector_sampler(model::SSEModel, M::Integer;
                           rng::AbstractRNG=Random.default_rng(), initial=nothing)
    model.Ω > 0 || throw(ArgumentError("the projector requires Ω > 0"))
    iseven(M) || throw(ArgumentError("full projector length must be even"))
    return make_sampler(model, Projector(), Int(M), rng, initial)
end

@inline function propose_diagonal(rng, model, state)
    item = draw(rng, model.proposals)
    i,j = item.sites
    i == j && return Operator(Site, item.sites)
    w = model.weights[i,j][1+code(state,i,j)]
    return rand(rng)*item.envelope < w ? Operator(Bond, item.sites) : PAD
end

# Rejection sampling can stall at very small Ω. If 32 attempts fail,
# draw once from exactly the same conditional distribution by a direct scan.
function direct_diagonal(rng, model, x)
    site_mass = model.L*(model.Ω/2)
    total = site_mass
    for j in 2:model.L, i in 1:j-1
        total += model.weights[i,j][1+code(x,i,j)]
    end
    t = min(rand(rng)*total, prevfloat(total))
    if t < site_mass
        i = rand(rng, 1:model.L)
        return Operator(Site, (i,i))
    end
    cumulative = site_mass
    for j in 2:model.L, i in 1:j-1
        cumulative += model.weights[i,j][1+code(x,i,j)]
        t < cumulative && return Operator(Bond, (i,j))
    end
    error("conditional diagonal distribution is inconsistent")
end

@inline function diagonal!(s::Sampler{Projector}, op)
    op.kind == Flip && return op
    c = s.cell
    newop = PAD
    for _ in 1:32
        newop = propose_diagonal(s.rng, c.model, s.state)
        newop.kind != Padding && break
    end
    if newop.kind == Padding
        newop = direct_diagonal(s.rng, c.model, s.state)
    end
    c.n += (newop.kind == Site) - (op.kind == Site)
    return newop
end

@inline function diagonal!(s::Sampler{Thermal}, op)
    op.kind == Flip && return op
    c = s.cell
    mass = c.boundary.β * c.model.proposals.total
    # A per-position hold probability breaks deterministic alternating
    # strings at integer mass. The common factor preserves detailed balance.
    attempt = 7/8
    if op.kind == Padding
        slots = c.M-c.n
        rand(s.rng)*slots < attempt * min(mass, slots) || return op
        newop = propose_diagonal(s.rng, c.model, s.state)
        c.n += newop.kind != Padding
        return newop
    elseif rand(s.rng)*mass < attempt * min(mass, c.M-c.n+1)
        c.n -= 1
        return PAD
    end
    return op
end

function diagonal_sweep!(s::Sampler)
    c = s.cell
    x = copyto!(s.state, c.initial)
    for list in s.events
        empty!(list)
    end
    for p in eachindex(c.ops)
        op = diagonal!(s, c.ops[p])
        c.ops[p] = op
        op.kind == Padding && continue
        i,j = op.sites
        push!(s.events[i], p)
        if op.kind == Bond
            push!(s.events[j], p)
            s.bits[p] = code(x, i, j)
        elseif op.kind == Flip
            x[i] = !x[i]
        end
    end
    return nothing
end

@inline function toggle!(c, p)
    op = c.ops[p]
    if c.boundary isa Projector
        c.n += op.kind == Site ? -1 : 1
    end
    c.ops[p] = Operator(op.kind == Site ? Flip : Site, op.sites)
end

# Positions are indices into a single site's ordered event list. The one
# wrapped interval in thermal time can extend into the next copy of the list.
@inline event_at(list, k) = list[k > length(list) ? k-length(list) : k]
@inline mask(op, site) = op.sites[1] == site ? 2 : 1

function segment_logratio(s, site, lo, hi)
    list = s.events[site]
    lr = 0.0
    for k in lo:hi
        p = event_at(list, k)
        op = s.cell.ops[p]
        i,j = op.sites
        w = s.cell.model.logweights[i,j]
        old = s.bits[p]
        new = xor(old, mask(op, site))
        lr += w[new+1] - w[old+1]
    end
    return lr
end

function flip_segment!(s, site, lo, hi, left, right, touches_initial)
    c = s.cell
    list = s.events[site]
    for k in lo:hi
        p = event_at(list, k)
        s.bits[p] = xor(s.bits[p], mask(c.ops[p], site))
    end
    # Two sides of the very same endpoint toggle twice and cancel.
    if left != right
        left != 0 && toggle!(c, left)
        right != 0 && toggle!(c, right)
    end
    touches_initial && (c.initial[site] = !c.initial[site])
    return nothing
end

@inline function attempt!(s, site, lo, hi, left, right, touches_initial)
    # Symmetric proposal for EACH segment, even when every weight is equal.
    rand(s.rng, Bool) || return
    lr = segment_logratio(s, site, lo, hi)
    if lr >= 0 || rand(s.rng) < exp(lr)
        flip_segment!(s, site, lo, hi, left, right, touches_initial)
    end
    return nothing
end

function line_sweep!(s, site)
    list = s.events[site]
    first = prev = 0
    thermal = s.cell.boundary isa Thermal
    for k in eachindex(list)
        p = list[k]
        is_endpoint(s.cell.ops[p]) || continue
        if prev == 0
            first = k
            thermal || attempt!(s, site, 1, k-1, 0, p, true)
        else
            attempt!(s, site, prev+1, k-1, list[prev], p, false)
        end
        prev = k
    end
    n = length(list)
    if prev == 0
        attempt!(s, site, 1, n, 0, 0, true)
    elseif thermal
        attempt!(s, site, prev+1, n+first-1, list[prev], list[first], true)
    else
        attempt!(s, site, prev+1, n, list[prev], 0, false)
    end
    return nothing
end

"""Perform one diagonal pass and one sweep over all line clusters. Return the live cell."""
function sweep!(s::Sampler)
    diagonal_sweep!(s)
    for i in eachindex(s.events)
        line_sweep!(s, i)
    end
    return s.cell
end
