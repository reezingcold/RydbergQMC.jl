"""
Expanded-ensemble sampling of all contiguous prefixes 0:m of a projector
SWAP. No ground-state or pilot data are used.
"""
module DynamicSwap
using Random
using ..RydbergQMC: SSEModel
using ..ReplicaSwap


struct DynamicSampler{S}
    swap::S
    m::Int
    # Each compatible pair of offsets supplies an inclusive interval of cuts.
    choices::Vector{NTuple{4,Int}}
    rotations::Vector{NTuple{4,UInt64}}
    counts::Vector{Int}
end

"""Uniform prior on prefix lengths 0:m. periodic=true requires a uniform ring."""
function DynamicSampler(model::SSEModel,K::Integer,m::Integer;
                        rng=Random.default_rng(),periodic=false,initial=nothing,l=0)
    0 <= l <= m <= model.L || throw(ArgumentError("need 0 ≤ l ≤ m ≤ N"))
    s = SwapSampler(model,K,l;rng,periodic,initial)
    k = periodic && s.n<=64 ? s.n : 1
    DynamicSampler(s,Int(m),Vector{NTuple{4,Int}}(undef,k*k),
                  Vector{NTuple{4,UInt64}}(undef,k),zeros(Int,m+2))
end

@inline function bits(a)
    x = UInt64(0)
    @inbounds for i in eachindex(a)
        x |= UInt64(a[i]) << (i-1)
    end
    x
end
@inline rotate(x,n) = (x>>1) | ((x & 1)<<(n-1))

# Bit i-1 labels site i. z must be the mismatch of both L/R pairs.
# A prefix contains every 1 of z, and none of the remaining disagreements.
@inline function interval(x,y,z1,z2,m)
    z1==z2 || return (1,0)
    lo = 64-leading_zeros(z1)
    hi = min(m,trailing_zeros(x ⊻ y ⊻ z1))
    (lo,hi)
end

# Fallback for an open chain or N>64. The fixed-sector sweep already
# attempts legal translations on a ring. Keep its current offsets here.
function current_interval(s,m)
    lo,hi = 0,m
    u,v,_,_ = s.shifts
    a,b,_,_ = s.arms
    @inbounds for i in 1:m
        a.cell.initial[ReplicaSwap.rot(i,u,s.n)] ==
            b.cell.initial[ReplicaSwap.rot(i,v,s.n)] && continue
        if i<=s.l
            lo=i
        else
            hi=i-1
            break
        end
    end
    (lo,hi)
end

function enumerate!(d::DynamicSampler)
    s,m = d.swap,d.m
    fill!(d.counts,0)
    if !s.periodic || s.n>64
        lo,hi = current_interval(s,m)
        d.choices[1]=(s.shifts[1],s.shifts[2],lo,hi)
        d.counts[lo+1]=1
        d.counts[hi+2]=-1
        return (1,hi-lo+1)
    end
    n = s.n
    a,b,c,e = map(h->bits(h.cell.initial),s.arms)
    nc=total=0
    @inbounds for j in 1:n
        d.rotations[j]=(a,b,a⊻c,b⊻e)
        a,b,c,e = rotate(a,n),rotate(b,n),rotate(c,n),rotate(e,n)
    end
    @inbounds for i in 1:n
        x,_,z1,_ = d.rotations[i]
        for j in 1:n
            _,y,_,z2 = d.rotations[j]
            lo,hi = interval(x,y,z1,z2,m)
            lo>hi && continue
            nc+=1
            d.choices[nc]=(i-1,j-1,lo,hi)
            d.counts[lo+1]+=1
            d.counts[hi+2]-=1
            total+=hi-lo+1
        end
    end
    total>0 || error("no compatible SWAP wiring")
    (nc,total)
end

function redraw!(d::DynamicSampler,nc,total)
    s=d.swap
    j=rand(s.rng,1:total)
    for k in 1:nc
        u,v,lo,hi = d.choices[k]
        j-=hi-lo+1
        if j<=0
            s.shifts=(u,v,u,v)
            s.l=hi+j
            return
        end
    end
    error("inconsistent Gibbs counts")
end

function redraw_cut!(d::DynamicSampler)
    nc, total = enumerate!(d)
    redraw!(d, nc, total)
    return total
end

# Optional further mixing move. Loaded inside DynamicSwap.
# Hold the four operator strings fixed as an unordered collection (arm 1
# stays labeled). Sample all six permutations of arms 2,3,4 along with
# arbitrary offsets for each arm on a uniform ring and all prefix lengths.
# All arms have identical weights. The auxiliary labels have multiplicity
# 6*N^4 on a ring or 6 on an open chain, independently of the chosen cut.


struct OrbitSampler{S}
    swap::S
    m::Int
    counts::Vector{Int}
    rot::Matrix{UInt64}
    periods::Vector{Int}
    heads::Vector{Int}
    links::Vector{NTuple{3,Int}}
    choices::Vector{NTuple{7,Int}}
end
function orbit_from_state(s::DynamicSampler)
    n=s.swap.n
    n<=64 || throw(ArgumentError("independent rotations require N ≤ 64"))
    OrbitSampler(s.swap,s.m,s.counts,zeros(UInt64,4,n),ones(Int,4),
        zeros(Int,nextpow(2,2n^2)),Vector{NTuple{3,Int}}(undef,n*n),NTuple{7,Int}[])
end
OrbitSampler(model,K,m;kwargs...)=orbit_from_state(DynamicSampler(model,K,m;kwargs...))

const ORDERS=((2,3,4),(2,4,3),(3,2,4),(3,4,2),(4,2,3),(4,3,2))
@inline bucket(key,mask) = 1+Int(((key * 0x9e3779b97f4a7c15) >> 32) & UInt64(mask))

function orbit_counts!(d::OrbitSampler)
    s=d.swap
    n=s.n
    # If a bit string repeats under rotations we count its distinct rotations
    # once. Each is repeated n/period times, a factor common to every choice.
    @inbounds for h in 1:4
        x=bits(s.arms[h].cell.initial)
        d.rot[h,1]=x
        j=1
        if s.periodic
            z=rotate(x,n)
            while j<n && z!=x
                j+=1
                d.rot[h,j]=z
                z=rotate(z,n)
            end
        end
        d.periods[h]=j
    end
    fill!(d.heads,0)
    fill!(d.counts,0)
    empty!(d.choices)
    # Parity requires a ⊻ c == b ⊻ e at every site for any arm order.
    # Join the two tables by the full xor mask, checking hash collisions.
    mask=length(d.heads)-1
    pos=total=0
    @inbounds for j in 1:d.periods[2], q in 1:d.periods[4]
        h=bucket(d.rot[2,j] ⊻ d.rot[4,q],mask)
        pos+=1
        d.links[pos]=(j,q,d.heads[h])
        d.heads[h]=pos
    end
    @inbounds for i in 1:d.periods[1], k in 1:d.periods[3]
        x=d.rot[1,i]
        z=x ⊻ d.rot[3,k]
        idx=d.heads[bucket(z,mask)]
        while idx>0
            j,q,idx=d.links[idx]
            y=d.rot[2,j]
            w=d.rot[4,q]
            (y ⊻ w)==z || continue
            diff=(UInt64(0),x⊻y,z,x⊻w)
            for p in 1:6
                _,r,t=ORDERS[p]
                # Outside the prefix arm 1 must match r, inside it must
                # match t. Even parity enforces the other pair as well.
                lo=64-leading_zeros(diff[r])
                hi=min(d.m,trailing_zeros(diff[t]))
                lo>hi && continue
                total+=hi-lo+1
                d.counts[lo+1]+=1
                d.counts[hi+2]-=1
                push!(d.choices,(total,hi,p,i,j,k,q))
            end
        end
    end
    total>0 || error("no compatible permutation")
    total
end

function redraw_orbit!(d,total)
    s=d.swap
    r=rand(s.rng,1:total)
    for (acc,hi,p,i,j,k,q) in d.choices
        if r<=acc
            s.l=hi+r-acc
            order=(1,ORDERS[p]...)
            offs=(i,j,k,q)
            # Restore multiplicities within each class of identical bit strings.
            u=ntuple(4) do h
                b=offs[h]-1
                period=d.periods[h]
                s.periodic && period<s.n ? b+period*rand(s.rng,0:s.n÷period-1) : b
            end
            s.arms=map(h->s.arms[h],order)
            s.shifts=map(h->u[h],order)
            return
        end
    end
    error("inconsistent orbit counts")
end

function redraw_cut!(d::OrbitSampler)
    total = orbit_counts!(d)
    redraw_orbit!(d, total)
    return total
end

# Rao–Blackwellized probabilities. Each compatible interval contributes
# once to each cut it contains, using a cumulative sum of the differences.
function sample!(histogram, d, warmup, keep)
    trips = moves = stage = 0
    for i in 1:(warmup + keep)
        l = d.swap.l
        swap_sweep!(d.swap, false)
        total = redraw_cut!(d)
        i <= warmup && continue
        moves += d.swap.l != l
        if l == 0
            trips += stage == 2
            stage = 1
        elseif l == d.m && stage == 1
            stage = 2
        end
        count = 0
        for k in eachindex(histogram)
            count += d.counts[k]
            histogram[k] += count / total
        end
    end
    check_swap(d.swap)
    return trips, moves
end

function profile(histogram)
    runs = size(histogram, 2)
    totals = vec(sum(histogram; dims=2))
    omitted = totals .- histogram
    minimum(omitted) > 0 || error("unvisited length in SWAP jackknife, increase keep")
    return [(l=k-1, S2=log(totals[1]/totals[k]),
             stderr=ReplicaSwap.jk(log.(omitted[1,:] ./ omitted[k,:])))
             for k in eachindex(totals)]
end
end
