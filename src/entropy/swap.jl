"""Four open projector arms with a replica SWAP at the central seam."""
module ReplicaSwap
using Random
import ..RydbergQMC as Q
using ..RydbergQMC: SSEModel, projector_sampler, Bond, Flip
export SwapSampler, swap_sweep!, check_swap

# All four arms are oriented from the seam towards a free outer boundary.
# Order L1,L2,R1,R2. With periodic symmetry an integer offset relabels an
# entire arm without rewriting its operators. No shift is used by default.
mutable struct SwapSampler{A,R}
    arms::NTuple{4,A}
    rng::R
    n::Int
    l::Int
    periodic::Bool
    shifts::NTuple{4,Int}
end

"""
    SwapSampler(model, K, l; rng, periodic=false, initial=nothing)

Sample the partition function with a SWAP on sites 1:l. K (positive even)
is the power on ONE ket, so each replica contains 2K operators. The initial
pair of occupation vectors is an optional Markov-chain starting point.
Periodic optimizations require exact translation invariance.
"""
function SwapSampler(model::SSEModel,K::Integer,l::Integer;
                     rng=Random.default_rng(),periodic=false,initial=nothing)
    n = model.L
    0 <= l <= n || throw(ArgumentError("invalid prefix"))
    K>0 && iseven(K) || throw(ArgumentError("K must be positive and even"))
    # Translation symmetry is validated once by renyi2_entropy before spawning jobs.
    x,y = initial===nothing ? (rand(rng,Bool,n),rand(rng,Bool,n)) : initial
    length(x)==n==length(y) || throw(DimensionMismatch("invalid seam configurations"))
    z = [i<=l ? y[i] : x[i] for i in 1:n]
    w = [i<=l ? x[i] : y[i] for i in 1:n]
    arms = map(v -> projector_sampler(model,K;rng,initial=copy(v)), (x,y,z,w))
    SwapSampler(arms,rng,n,Int(l),Bool(periodic),(0,0,0,0))
end

@inline rot(i,k,n) = i+k>n ? i+k-n : i+k
@inline function compatible(s,shifts)
    a,b,c,d = s.arms
    n = s.n
    @inbounds for i in 1:n
        x = a.cell.initial[rot(i,shifts[1],n)]
        y = b.cell.initial[rot(i,shifts[2],n)]
        c.cell.initial[rot(i,shifts[3],n)] == (i<=s.l ? y : x) || return false
        d.cell.initial[rot(i,shifts[4],n)] == (i<=s.l ? x : y) || return false
    end
    true
end

# A uniform proposed shift and its inverse have identical probability. Bulk
# weights on a uniform ring do not change. Only the seam needs checking.
function translate!(s)
    n = s.n
    a,b,c,d = s.shifts
    k = rand(s.rng,0:n-1)
    h = rand(s.rng,0:n-1)
    new = (mod(a+k,n),mod(b+h,n),mod(c+k,n),mod(d+h,n))
    compatible(s,new) && (s.shifts=new)
    k = rand(s.rng,0:n-1)
    new = map(j->mod(j+k,n),s.shifts)
    compatible(s,new) && (s.shifts=new)
    nothing
end

# Update intervals after the first Site/Flip with the existing line kernel.
# Leave the seam interval for the paired heat bath. If there is no endpoint
# the whole arm is a single seam interval terminating at a free boundary.
@inline function prepare!(arm,i)
    list = arm.events[i]
    first = prev = 0
    @inbounds for k in eachindex(list)
        p = list[k]
        Q.is_endpoint(arm.cell.ops[p]) || continue
        if prev==0
            first = k
        else
            Q.attempt!(arm,i,prev+1,k-1,list[prev],p,false)
        end
        prev = k
    end
    if prev!=0
        Q.attempt!(arm,i,prev+1,length(list),list[prev],0,false)
    end
    hi = first==0 ? length(list) : first-1
    right = first==0 ? 0 : list[first]
    lr = Q.segment_logratio(arm,i,1,hi)
    x = arm.cell.initial[i]
    # Log weights relative to the current bit. A disallowed flip has lr=-Inf.
    (; i, hi, right, x, v0=x ? lr : 0., v1=x ? 0. : lr)
end

@inline function logadd(a,b)
    m = max(a,b)
    m == -Inf ? -Inf : m+log1p(exp(-abs(a-b)))
end
@inline logpair(x,y) = logadd(x.v0+y.v0,x.v1+y.v1)
@inline function sigmoid(x)
    t = exp(-abs(x))
    x>=0 ? 1/(1+t) : t/(1+t)
end

"Conditional probability of the other wiring with equal topology priors."
@inline function bridge(x,y,z,w,swapped)
    direct = logpair(x,z)+logpair(y,w)
    cross = logpair(x,w)+logpair(y,z)
    sigmoid(swapped ? direct-cross : cross-direct)
end

@inline function heatbath!(rng,a,b,x,y)
    # x.x == y.x by construction. A changed bit toggles first endpoint
    # types, preserving all occupations after the seam intervals.
    lr = x.x ? x.v0+y.v0 : x.v1+y.v1
    if rand(rng)<sigmoid(lr)
        Q.flip_segment!(a,x.i,1,x.hi,0,x.right,true)
        Q.flip_segment!(b,y.i,1,y.hi,0,y.right,true)
    end
    nothing
end

"""
    swap_sweep!(sampler)

One joint sweep at fixed l. The forward bridge targets l+1, the backward
bridge targets l-1. Missing sides at l=0,N are returned as zero.
"""
function swap_sweep!(s::SwapSampler, measure=true)
    s.periodic && translate!(s)
    a,b,c,d = s.arms
    for arm in s.arms
        Q.diagonal_sweep!(arm)
    end
    n,l = s.n,s.l
    u,v,r,t = s.shifts
    f = g = 0.
    nf = ng = 0
    for i in 1:n
        x = prepare!(a,rot(i,u,n))
        y = prepare!(b,rot(i,v,n))
        z = prepare!(c,rot(i,r,n))
        w = prepare!(d,rot(i,t,n))
        # On the ring either edge may be extended or contracted. Empty and
        # full regions allow every site. Each sweep contributes only one mean.
        if measure && (i==l+1 || (s.periodic && i>l && (i==n || l==0)))
            f += bridge(x,y,z,w,false)
            nf += 1
        elseif measure && (i==l || (s.periodic && i<=l && (i==1 || l==n)))
            g += bridge(x,y,z,w,true)
            ng += 1
        end
        if i<=l
            heatbath!(s.rng,a,d,x,w)
            heatbath!(s.rng,b,c,y,z)
        else
            heatbath!(s.rng,a,c,x,z)
            heatbath!(s.rng,b,d,y,w)
        end
    end
    (; forward=f/max(nf,1), backward=g/max(ng,1))
end

"Check the operator counts, matrix elements and cached bond bits on all arms."
function check_arms(arms)
    for a in arms
        Q.check(a.cell)
        x = copy(a.cell.initial)
        for (p,op) in enumerate(a.cell.ops)
            i,j = op.sites
            if op.kind==Bond
                Q.code(x,i,j)==a.bits[p] || error("stale bond bits")
            elseif op.kind==Flip
                x[i] = !x[i]
            end
        end
    end
    true
end

function check_swap(s::SwapSampler)
    compatible(s,s.shifts) || error("inconsistent replica seam")
    return check_arms(s.arms)
end

function sector_means(s, warmup, keep)
    f = g = 0.0
    for i in 1:(warmup + keep)
        z = swap_sweep!(s)
        i <= warmup && continue
        f += z.forward
        g += z.backward
    end
    check_swap(s)
    return (f / keep, g / keep)
end

function jk(x)
    R = length(x)
    R>=2 || return NaN
    m = sum(x)/R
    sqrt((R-1)/R * sum(t->abs2(t-m),x))
end

# Columns of each matrix are independent runs. In sector j, the backward
# and forward observables come from the same chain, so delete that chain
# from both terms together. Different sectors have independent seeds.
function ratio_profile(forward, backward)
    nsectors, runs = size(forward)
    out = [(l=0, S2=0., stderr=0.)]
    entropy = variance = 0.
    previous = zeros(runs)
    for l in 1:nsectors-1
        a, b = view(forward,l,:), view(backward,l+1,:)
        f, g = sum(a), sum(b)
        left, right = f .- a, g .- b
        minimum(left) > 0 && minimum(right) > 0 ||
            error("insufficient SWAP overlap at cut $l, increase keep")
        entropy += log(g) - log(f)
        variance += jk(previous .- log.(left))^2
        previous = log.(right)
        push!(out, (l=l, S2=entropy, stderr=sqrt(variance + jk(previous)^2)))
    end
    return out
end
end
