"""Free projector endpoints sample the nonnegative wavefunction amplitudes."""
module Endpoint

using ..RydbergQMC: SSEModel, projector_sampler, sweep!, state_at!
using SparseArrays: sparse, nonzeros, rowvals, nzrange, dropzeros!
using LinearAlgebra: mul!
using Random: Xoshiro

# Site 1 occupies the least significant bit.
function packstate(x, n)
    if x isa Integer && !(x isa Bool)
        0 <= x <= typemax(UInt64) && UInt64(x) >> n == 0 ||
            throw(ArgumentError("invalid $n-site endpoint mask"))
        return UInt64(x)
    end
    (x isa AbstractVector || x isa Tuple) && length(x) == n ||
        throw(ArgumentError("expected an integer mask or a length-$n binary endpoint"))
    bits = zero(UInt64)
    for (i,b) in enumerate(x)
        b isa Real && (b == 0 || b == 1) || throw(ArgumentError("nonbinary endpoint site"))
        bits |= UInt64(b) << (i-1)
    end
    return bits
end

const Histogram = Dict{UInt64,Int}

struct EndpointEnsemble
    N::Int
    masks::Vector{UInt64}
    frequencies::Matrix{Float64}
    reflect::Bool
end

# Pool both ends of a string in ONE chain. Translation averaging uses a
# separate random stream so it never changes the projector's trajectory.
shift_rng(periodic, seed, r) = periodic ? Xoshiro(1_000_000_000 + seed + r) : nothing
@inline function record!(h, x::UInt64, n, rng, reflect)
    if rng !== nothing
        j = rand(rng, 0:n-1)
        x = ((x << j) & (typemax(UInt64) >> (64-n))) | (x >> (n-j))
    end
    h[x] = get(h, x, 0) + 1
    if reflect
        y = bitreverse(x) >> (64-n)
        h[y] = get(h, y, 0) + 1
    end
    return nothing
end

function normalize_histograms(hist, n, reflect)
    length(hist) >= 4 || throw(ArgumentError("need at least four independent endpoint chains"))
    rows = Dict{UInt64,Int}()
    for h in hist, x in keys(h)
        get!(rows, x, length(rows)+1)
    end
    masks = zeros(UInt64, length(rows))
    F = zeros(length(rows), length(hist))
    for (r,h) in enumerate(hist)
        count = sum(values(h))
        for (x,c) in h
            i = rows[x]
            masks[i] = x
            F[i,r] = c/count
        end
    end
    return EndpointEnsemble(Int(n), masks, F, reflect)
end

function ensemble(chains, n::Integer; periodic=false, reflect=false, seed=0)
    !(n isa Bool) && 1 <= n <= 64 || throw(ArgumentError("endpoint sampling requires 1 ≤ N ≤ 64"))
    hist = Histogram[]
    for (r,chain) in enumerate(chains)
        !(chain isa Number) && applicable(iterate, chain) ||
            throw(ArgumentError("provide a collection of independent chains, each containing endpoints"))
        rng = shift_rng(periodic, seed, r)
        h = Histogram()
        for x in chain
            record!(h, packstate(x, n), n, rng, reflect)
        end
        isempty(h) && throw(ArgumentError("empty endpoint chain $r"))
        push!(hist, h)
    end
    return normalize_histograms(hist, n, reflect)
end

function ensemble(model::SSEModel, K::Integer; runs, warmup, keep, seed,
                  periodic=false, reflect=false, threaded=true)
    n = model.L
    n <= 64 || throw(ArgumentError("endpoint sampling requires N ≤ 64"))
    runs >= 4 || throw(ArgumentError("need at least four independent endpoint chains"))
    hist = [Histogram() for _ in 1:runs]
    function run!(r)
        mode = mod1(r,4)
        start = mode == 1 ? nothing : mode == 2 ? falses(n) : [mod(i,2)==mode-3 for i in 1:n]
        s = projector_sampler(model, K; rng=Xoshiro(seed+r), initial=start)
        buf = Vector{Bool}(undef,n)
        rng = shift_rng(periodic, seed, r)
        h = hist[r]
        for _ in 1:warmup
            sweep!(s)
        end
        for _ in 1:keep
            c = sweep!(s)
            record!(h, packstate(c.initial, n), n, rng, reflect)
            record!(h, packstate(state_at!(buf, c, K), n), n, rng, reflect)
        end
    end
    if threaded && Threads.nthreads() > 1
        Threads.@threads for r in 1:runs
            run!(r)
        end
    else
        foreach(run!, 1:runs)
    end
    return normalize_histograms(hist, n, reflect)
end

# Relabel the configurations that actually occur. Bit positions need not be consecutive.
function labels(masks, subset)
    rows = Dict{UInt64,Int}()
    ids = Vector{Int}(undef,length(masks))
    for (i,x) in enumerate(masks)
        ids[i] = get!(rows,x & subset,length(rows)+1)
    end
    ids,length(rows)
end

# Compute (Xi Xjᵀ)[a,c] for c ≤ a, tiled in a. The sparse columns of U and V
# store Xiᵀ and Xj respectively. Accumulate into a packed lower triangle.
function addproduct!(dst, U, V, lo, hi, scale)
    us,vs = nonzeros(U),nonzeros(V)
    ub,vc = rowvals(U),rowvals(V)
    offset = 0
    @inbounds for a in lo:hi
        for i in nzrange(U,a)
            b = ub[i]
            w = scale * us[i]
            for j in nzrange(V,b)
                c = vc[j]
                c > a && break
                dst[offset+c] += w * vs[j]
            end
        end
        offset += a
    end
end

# Gram matrix of B_ij=(Xi Xjᵀ+Xj Xiᵀ)/2 for all unordered pairs. Its last
# column represents Xbar Xbarᵀ for the ordinary histogram diagnostic.
function contractions(e, subset, pairs)
    a,na = labels(e.masks,subset)
    b,nb = labels(e.masks,~subset)
    if na>nb
        a,b,na,nb = b,a,nb,na
    end
    F = e.frequencies
    R = size(F,2)
    meanq = vec(sum(F,dims=2)) ./ R
    U = [dropzeros!(sparse(b,a,view(F,:,r),nb,na)) for r in 1:R]
    push!(U,sparse(b,a,meanq,nb,na))
    V = [copy(transpose(x)) for x in U]
    m = length(pairs)+1
    G = zeros(m,m)
    # Limit the dense scratch array to about 32 MiB for the benchmark sizes.
    width = max(1,min(na,(4*1024^2) ÷ (na*m)))
    scratch = zeros(min(na*width, na*(na+1)÷2),m)
    for lo in 1:width:na
        hi = min(lo+width-1,na)
        T = view(scratch,1:((hi-lo+1)*(lo+hi)÷2),:)
        fill!(T,0.0)
        for (k,(i,j)) in enumerate(pairs)
            col = view(T,:,k)
            addproduct!(col,U[i],V[j],lo,hi,0.5)
            addproduct!(col,U[j],V[i],lo,hi,0.5)
        end
        addproduct!(view(T,:,m),U[end],V[end],lo,hi,1.0)
        # 2*TᵀT counts off-diagonal entries twice. Scale each diagonal once.
        pos = 0
        for row in lo:hi
            pos += row
            @views T[pos,:] .*= sqrt(0.5)
        end
        mul!(G,transpose(T),T,2.0,1.0)
    end
    return G, -log(G[m,m] / sum(abs2,meanq)^2)
end

function ratio_stats(num,den,nsmall,plugin)
    # Entry 1 contains all quadruples, entry 1+r excludes chain r.
    R = length(num)-1
    purity = den[1]>0 ? num[1]/den[1] : NaN
    s2 = purity>0 ? -log(purity) : NaN
    se = corrected = NaN
    if R>=5 && all(>(0),den) && all(>(0),num)
        leave = -log.(num[2:end] ./ den[2:end])
        avg = sum(leave)/R
        se = sqrt((R-1)/R * sum(abs2, leave .- avg))
        corrected = R*s2 - (R-1)*avg
    end
    status = !isfinite(s2) ? :no_overlap :
             (s2 < -1e-12 || s2 > nsmall*log(2)+1e-12) ? :outside_physical_range :
             !isfinite(se) ? :no_error_estimate :
             s2 <= 2se ? :weak_signal : :ok
    (; S2=s2, stderr=se, purity, plugin, jackknife_corrected=corrected, status)
end

"""
    renyi2(ensemble, sites)

Estimate -log(tr(ρ_A²)) in nats. sites is an iterable of distinct 1-based
sites. stderr is a delete-one-chain jackknife error (requires ≥5 chains).
The returned S2 is the raw ratio-and-log estimate, without clipping. A noisy
sample can produce purity > 1. NaN flags an insufficient overlap or missing SE.
"""
function renyi2(e::EndpointEnsemble, sites)
    subset = zero(UInt64)
    for i in sites
        i isa Integer && !(i isa Bool) && 1 <= i <= e.N || throw(ArgumentError("invalid site $i"))
        bit = UInt64(1) << (i-1)
        iszero(bit & subset) || throw(ArgumentError("duplicate site $i"))
        subset |= bit
    end
    nsmall = min(count_ones(subset), e.N-count_ones(subset))
    nsmall == 0 && return (S2=0.,stderr=0.,purity=1.,plugin=0.,
                            jackknife_corrected=0.,status=:exact)
    F = e.frequencies
    R = size(F,2)
    pairs = [(i,j) for j in 2:R for i in 1:j-1]
    G,plugin = contractions(e,subset,pairs)
    traces = transpose(F)*F
    num = zeros(R+1)
    den = zeros(R+1)
    # Each set of four distinct chains has three pairings. Their sum
    # averages all 24 permutations, since each B is symmetric.
    for a in eachindex(pairs), b in 1:a-1
        i,j = pairs[a]
        k,l = pairs[b]
        (i==k || i==l || j==k || j==l) && continue
        x,y = G[a,b],traces[i,j]*traces[k,l]
        for r in 0:R
            (r==i || r==j || r==k || r==l) && continue
            num[r+1] += x
            den[r+1] += y
        end
    end
    ratio_stats(num,den,nsmall,plugin)
end

end
