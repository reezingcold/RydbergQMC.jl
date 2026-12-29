# A static Walker–Vose table. Zero-weight candidates are omitted entirely.
struct Proposal
    sites::NTuple{2,Int}
    envelope::Float64
end

struct AliasTable
    items::Vector{Proposal}
    prob::Vector{Float64}
    alt::Vector{Int}
    total::Float64
end

function AliasTable(items::Vector{Proposal})
    n = length(items)
    n == 0 && return AliasTable(items, Float64[], Int[], 0.0)
    total = sum(x -> x.envelope, items)
    isfinite(total) && total > 0 || throw(ArgumentError("invalid total proposal weight"))
    prob = [x.envelope / total * n for x in items]
    alt = collect(1:n)
    small, large = Int[], Int[]
    for k in eachindex(prob)
        push!(prob[k] < 1 ? small : large, k)
    end
    while !isempty(small) && !isempty(large)
        i, j = pop!(small), pop!(large)
        alt[i] = j
        prob[j] -= 1 - prob[i]
        push!(prob[j] < 1 ? small : large, j)
    end
    for group in (small, large), k in group
        prob[k] = 1.0
    end
    return AliasTable(items, prob, alt, total)
end

@inline function draw(rng, table::AliasTable)
    k = rand(rng, eachindex(table.items))
    @inbounds return table.items[rand(rng) < table.prob[k] ? k : table.alt[k]]
end

const Weights = NTuple{4,Float64}   # 00, 01, 10, 11

function pair_parameters(lat, δ, ϵ)
    lat.L >= 2 || throw(ArgumentError("pair detuning requires L ≥ 2"))
    d, e = Float64(δ) / (lat.L-1), Float64(ϵ)
    isfinite(d) && isfinite(e) && e >= 0 ||
        throw(ArgumentError("expected finite δ and finite ϵ ≥ 0"))
    return d, e
end

@inline function bond_shift(d, e, v)
    low = min(d, 2d - v)
    return max(0.0, -low) + e * abs(low)
end

"""Upper triangular bond shifts Cᵢⱼ of Eqs. (14)–(15), i < j."""
function construct_Cmat(lat::Lattice, δ::Real, ϵ::Real)
    d, e = pair_parameters(lat, δ, ϵ)
    C = zeros(lat.L, lat.L)
    for j in 2:lat.L, i in 1:j-1
        C[i,j] = bond_shift(d, e, lat.M_int[i,j])
    end
    return C
end

"""Four legacy weight matrices in 00, 01, 10, 11 order. Read the upper triangles."""
function construct_Wbond(lat::Lattice, δ::Real, C::AbstractMatrix)
    d, _ = pair_parameters(lat, δ, 0)
    size(C) == (lat.L,lat.L) || throw(DimensionMismatch("C must be L×L"))
    return [Float64.(C), C .+ d, C .+ d, (2d .- lat.M_int) .+ C]
end

"""
    SSEModel(lattice; Ω, δ, ϵ=0.01)

Precompute the proposal table, physical energy shift and bond weights once.
The model owns its coupling matrix. Treat all tables as read-only.
"""
struct SSEModel
    L::Int
    Ω::Float64
    δ::Float64
    ϵ::Float64
    V::Matrix{Float64}
    shift::Float64
    weights::Matrix{Weights}
    logweights::Matrix{Weights}
    proposals::AliasTable
end

function SSEModel(lat::Lattice; Ω::Real, δ::Real, ϵ::Real=0.01)
    check(lat)
    L = lat.L
    d, e = pair_parameters(lat, δ, ϵ)
    omega = Float64(Ω)
    isfinite(omega) && omega >= 0 || throw(ArgumentError("expected finite Ω ≥ 0"))
    omega > 0 && iszero(omega/2) && throw(ArgumentError("Ω/2 underflows Float64"))
    W = fill((0.,0.,0.,0.), L, L)
    logs = fill((-Inf,-Inf,-Inf,-Inf), L, L)
    items = Proposal[]
    shift = L * (omega/2)
    for j in 1:L
        if omega > 0
            push!(items, Proposal((j,j), omega/2))
        end
        # The detuning is shared among ALL pairs, including zero interactions.
        for i in 1:j-1
            v = lat.M_int[i,j]
            # Add the regularizer last so a small positive weight survives
            # cancellation against a large negative bare interaction.
            low = min(d, 2d - v)
            base = max(0.0, -low)
            extra = e * abs(low)
            c = base + extra
            w = (c, (base+d)+extra, (base+d)+extra, (base+(2d-v))+extra)
            all(isfinite, w) && minimum(w) >= 0 ||
                throw(ArgumentError("invalid bond weights at ($i,$j)"))
            W[i,j] = w
            logs[i,j] = map(log, w)
            shift += c
            b = maximum(w)
            b > 0 && push!(items, Proposal((i,j), b))
        end
    end
    isfinite(shift) || throw(ArgumentError("energy shift overflow"))
    return SSEModel(L, omega, Float64(δ), e, copy(lat.M_int), shift, W, logs, AliasTable(items))
end
SSEModel(lat::Lattice, p::NamedTuple) = SSEModel(lat; Ω=p.Ω, δ=p.δ, ϵ=get(p, :ϵ, 0.01))

function positive_beta(β)
    b = Float64(β)
    isfinite(b) && b > 0 || throw(ArgumentError("expected finite β > 0"))
    return b
end

"""Total thermal energy from the mean number of non-padding vertices."""
function finite_energy(model::SSEModel, β::Real, mean_n::Real)
    isfinite(mean_n) && mean_n >= 0 || throw(DomainError(mean_n, "invalid expansion order"))
    return model.shift - mean_n / positive_beta(β)
end

"""Total energy S − Z_K/Z_(K−1) from the mean number of site identities at full length K."""
function projector_energy(model::SSEModel, K::Integer, mean_m::Real)
    K > 0 && model.Ω > 0 || throw(ArgumentError("K and Ω must be positive"))
    0 < mean_m <= K || throw(DomainError(mean_m, "use a positive mean site count ≤ K"))
    return model.shift - (K/mean_m)*(model.L*(model.Ω/2))
end
