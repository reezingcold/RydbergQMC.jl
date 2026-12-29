"""Spatially averaged excitation at the thermal boundary or projector midpoint."""
n(c::Cell) = density(c)

@inline _occupation_slice(c::Cell{Thermal}) = 0
@inline _occupation_slice(c::Cell{Projector}) = c.M ÷ 2

"""Return a snapshot of all occupations or the occupation of site i (one-based)."""
n_i(c::Cell) = state_at(c, _occupation_slice(c))
n_i(c::Cell, i::Integer) = n_in_j(c, i, i)  # occupation is idempotent

# A read-only view of the outer product keeps the temporary storage linear in L.
struct OccupationPairs <: AbstractMatrix{Bool}
    occupations::Vector{Bool}
end
Base.size(a::OccupationPairs) = (length(a.occupations), length(a.occupations))
@inline Base.getindex(a::OccupationPairs, i::Int, j::Int) = a.occupations[i] & a.occupations[j]

"""Return the unconnected pair-occupation matrix or one entry at sites i and j."""
n_in_j(c::Cell) = OccupationPairs(n_i(c))
function n_in_j(c::Cell, i::Integer, j::Integer)
    # A single pair needs only two bits, even for long chains.
    xi, xj = c.initial[i], c.initial[j]
    for k in 1:_occupation_slice(c)
        op = c.ops[k]
        op.kind == Flip || continue
        xi = xor(xi, op.sites[1] == i)
        xj = xor(xj, op.sites[1] == j)
    end
    return xi & xj
end

@inline _occupations(x) = (n=count(x)/length(x), n_i=x, n_in_j=OccupationPairs(x))

"""
    occupation_observables(c)

Read the occupations once. Return the spatial density `n`, a Boolean
vector `n_i` and a lazy Boolean matrix `n_in_j` backed by the same vector.
Treat both as read-only. Subtract the outer product of the *mean*
occupations from the mean pair matrix to get connected correlations.
"""
occupation_observables(c::Cell) = _occupations(n_i(c))

# The built-ins have no user-visible side effects. Inside a run the sampler
# consumes the current value before the next call can overwrite the buffer.
function prepare_observer(observe, c)
    if observe isa Tuple || observe isa AbstractVector
        isempty(observe) && throw(ArgumentError("provide at least one observable"))
        row = Vector{Float64}(undef, length(observe))
        return cell -> begin
            for (j, f) in enumerate(observe)
                value = f(cell)
                value isa Real || throw(ArgumentError(
                    "a callback collection requires scalars; use one callback returning a NamedTuple for arrays"))
                row[j] = value
            end
            row
        end
    elseif c.boundary isa Projector && (observe === density || observe === n)
        scratch = similar(c.initial)
        return cell -> count(state_at!(scratch, cell, cell.M ÷ 2)) / cell.L
    elseif observe === occupation_observables || observe === n_i || observe === n_in_j
        buf = similar(c.initial)
        return cell -> begin
            x = state_at!(buf, cell, _occupation_slice(cell))
            observe === n_i ? x : observe === n_in_j ? OccupationPairs(x) : _occupations(x)
        end
    end
    return observe
end

# One fixed-size record per scalar component. Centering at the first
# sample keeps the block sums accurate for traces with a large offset.
struct BlockMoments
    origin::Float64
    mean::Float64
    m2::Float64
    partial::Float64
    blockmean::Float64
    blockm2::Float64
end

@inline function accumulate_block(a::BlockMoments, x, k, b)
    origin = k == 1 ? x : a.origin
    y = x - origin
    delta = y - a.mean
    mu = a.mean + delta / k
    m2 = a.m2 + delta * (y - mu)
    partial = a.partial + y
    bm, bm2 = a.blockmean, a.blockm2
    if k % b == 0
        z = partial / b
        d = z - bm
        bm += d / (k ÷ b)
        bm2 += d * (z - bm)
        partial = 0.0
    end
    return BlockMoments(origin, mu, m2, partial, bm, bm2)
end

# Columns flatten the observable in Julia order. The public sample axis
# stays first. A scalar has shape () and a single column.
struct Measurement{N}
    shape::NTuple{N,Int}
    samples::Union{Nothing,Matrix{Float64}}
    moments::Union{Nothing,Array{BlockMoments,N}}
end

function make_output(value, rows, b)
    if value isa NamedTuple
        isempty(value) && throw(ArgumentError("an observation needs at least one field"))
        return map(x -> make_output(x, rows, b), value)
    end
    value isa Union{Real,AbstractVector,AbstractMatrix} ||
        throw(ArgumentError("expected a scalar, vector, matrix or NamedTuple of observations"))
    shape = size(value)
    samples = rows == 0 ? nothing : Matrix{Float64}(undef, rows, length(value))
    moments = b == 0 ? nothing : fill(BlockMoments(0,0,0,0,0,0), shape)
    return Measurement(shape, samples, moments)
end

@inline function record_component!(out, k, j, x, b, used)
    x isa Real || throw(ArgumentError("observation components must be real"))
    v = Float64(x)
    samples, moments = out.samples, out.moments
    if samples !== nothing
        samples[k, j] = v
    end
    if moments !== nothing
        isfinite(v) || throw(ArgumentError("statistics require finite observations"))
        if k <= used
            moments[j] = accumulate_block(moments[j], v, k, b)
        end
    end
    return nothing
end

function measure!(out::Measurement, k, value, b, used)
    value isa Union{Real,AbstractVector,AbstractMatrix} ||
        throw(ArgumentError("observation type changed during sampling"))
    size(value) == out.shape || throw(DimensionMismatch("observation shape changed during sampling"))
    if value isa Real
        record_component!(out, k, 1, value, b, used)
    else
        for (j, x) in enumerate(value)
            record_component!(out, k, j, x, b, used)
        end
    end
    return nothing
end

function measure!(out::NamedTuple, k, value, b, used)
    value isa NamedTuple && keys(value) == keys(out) ||
        throw(ArgumentError("observation fields or their order changed during sampling"))
    map((o, v) -> measure!(o, k, v, b, used), out, value)
    return nothing
end

function sample_traces(out)
    out isa NamedTuple && return map(sample_traces, out)
    return reshape(out.samples, size(out.samples, 1), out.shape...)
end

function component_stats(a::BlockMoments, used, b)
    rawvar = a.m2 / (used - 1)
    blockvar = a.blockm2 / (used ÷ b - 1)
    avg = a.origin + a.mean
    isfinite(avg) && isfinite(rawvar) && isfinite(blockvar) ||
        throw(ArgumentError("sample moments exceed Float64 range"))
    tau_int, ess = block_diagnostics(rawvar, blockvar, used, b)
    return (mean=avg, std=sqrt(rawvar), stderr=sqrt(blockvar / (used ÷ b)), tau_int=tau_int, ess=ess)
end

function measurement_stats(out, used, b)
    if out isa NamedTuple
        fields = map(x -> measurement_stats(x, used, b), out)
    elseif isempty(out.shape)
        return component_stats(out.moments[], used, b)
    else
        fields = map(x -> component_stats(x, used, b), out.moments)
    end
    return (mean=map(s -> s.mean, fields), std=map(s -> s.std, fields),
            stderr=map(s -> s.stderr, fields), tau_int=map(s -> s.tau_int, fields),
            ess=map(s -> s.ess, fields))
end

function finish_output(out, output, total, used, b)
    output === :samples && return sample_traces(out)
    stats = (; measurement_stats(out, used, b)..., blocksize=b, nblocks=used÷b,
             used, discarded=total-used)
    return output === :stats ? stats : (samples=sample_traces(out), stats=stats)
end
