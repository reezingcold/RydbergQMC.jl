"""Equilibrium Increment for Rényi-2 with independent interior λ windows."""
module EquilibriumIncrement
using ..ReplicaSwap, Random
import ..RydbergQMC as Q
const RS = ReplicaSwap

"""Midpoints and boundaries in arcsin(sqrt(λ)), including exact endpoints."""
function window_grid(l::Integer, M::Integer=ceil(Int,sqrt(l)))
    l>0 && M>0 || throw(ArgumentError("choose a positive cut and window count"))
    grid(t)=sinpi(t/(2M))^2
    [(left=grid(j-1), lambda=grid(j-0.5), right=grid(j)) for j in 1:M]
end

@inline prefix(l)=(UInt64(1)<<l)-UInt64(1)
@inline bit(i)=UInt64(1)<<(i-1)

mutable struct IncrementSampler{S}
    base::S
    l::Int
    lambda::Float64
    mask::UInt64
    rot::Matrix{UInt64}
    prior::Vector{Float64}
    conditional::Matrix{Float64}
    orbit::Vector{NTuple{3,Int}}
    mass::Vector{Float64}
    weights::Vector{Float64}
end

"""
    IncrementSampler(model,K,l,lambda;periodic=false,rng,initial=nothing)

Four length-K projector arms with a fluctuating subset of 1:l. The packed
rotation enumerator supports up to 64 sites. periodic=true requires uniform
couplings on the ring. At an interior λ every subset has positive prior.
"""
function IncrementSampler(model,K,l::Integer,lambda::Real;periodic=false,
                          rng=Random.default_rng(),initial=nothing)
    1<=l<=model.L<=64 || throw(ArgumentError("require 1 ≤ l ≤ N ≤ 64"))
    p=Float64(lambda)
    0<p<1 || throw(ArgumentError("λ must be interior"))
    start = p>=0.5 ? l : 0
    base = SwapSampler(model,K,start;periodic,rng,initial)
    # u and v are the numbers of forced crossed and direct sites of 1:l.
    # All other bits in 1:l are independent Bernoulli(p) conditional on arms.
    weights=zeros((l+1)^2)
    cond=zeros(l+1,length(weights))
    for u in 0:l, v in 0:l-u
        idx = 1+u+(l+1)*v
        weights[idx]=p^u*(1-p)^v
        weights[idx]>0 || throw(ArgumentError("λ too close to an endpoint for Float64"))
        free=l-u-v
        for j in 0:free
            cond[u+j+1,idx]=binomial(free,j)*p^j*(1-p)^(free-j)
        end
    end
    r=periodic ? model.L : 1
    IncrementSampler(base,Int(l),p,prefix(start),zeros(UInt64,4,r),weights,cond,
                     Vector{NTuple{3,Int}}(undef,r*r),zeros(r*r),similar(weights))
end

function check_increment(s::IncrementSampler)
    b=s.base
    iszero(s.mask & ~prefix(s.l)) || error("mask outside region")
    RS.check_arms(b.arms)
    for i in 1:b.n
        x,y,z,w=ntuple(j->b.arms[j].cell.initial[RS.rot(i,b.shifts[j],b.n)],4)
        swap=!iszero(s.mask & bit(i))
        (z,w)==(swap ? (y,x) : (x,y)) || error("inconsistent seam")
    end
    true
end

# Conditionally redraw both seam bits after a change of topology. Their old
# values can differ, so toggle only the intervals that actually change.
@inline function pair!(rng,a,b,x,y)
    value=rand(rng)<RS.sigmoid((x.v1+y.v1)-(x.v0+y.v0))
    x.x==value || Q.flip_segment!(a,x.i,1,x.hi,0,x.right,true)
    y.x==value || Q.flip_segment!(b,y.i,1,y.hi,0,y.right,true)
    nothing
end

function update_arms!(s)
    b=s.base
    for arm in b.arms
        Q.diagonal_sweep!(arm)
    end
    a1,a2,c1,c2=b.arms
    j,k,r,t=b.shifts
    logodds=log(s.lambda)-log1p(-s.lambda)
    s.mask=0
    for i in 1:b.n
        x=RS.prepare!(a1,RS.rot(i,j,b.n))
        y=RS.prepare!(a2,RS.rot(i,k,b.n))
        z=RS.prepare!(c1,RS.rot(i,r,b.n))
        w=RS.prepare!(c2,RS.rot(i,t,b.n))
        if i<=s.l
            direct=RS.logpair(x,z)+RS.logpair(y,w)
            crossed=RS.logpair(x,w)+RS.logpair(y,z)
            if rand(b.rng)<RS.sigmoid(logodds+crossed-direct)
                s.mask |= bit(i)
                pair!(b.rng,a1,c2,x,w)
                pair!(b.rng,a2,c1,y,z)
                continue
            end
        end
        pair!(b.rng,a1,c1,x,z)
        pair!(b.rng,a2,c2,y,w)
    end
    nothing
end

function rotations!(s)
    @inbounds for j in 1:4
        x=s.base.arms[j].cell.initial
        z=UInt64(0)
        for i in eachindex(x)
            x[i] && (z|=bit(i))
        end
        for k in axes(s.rot,2)
            s.rot[j,k]=z
            z=(z>>1) | ((z&UInt64(1))<<(length(x)-1))
        end
    end
    nothing
end

# Conditional heat bath of the two ring offsets and the complete swap mask.
# At fixed offsets, unmatched L/R bits must be crossed and all such changes
# must be inside A. The other unequal L1,L2 pairs must be direct. Equal
# pairs impose no constraint. Summing over the free bits leaves λ^u(1-λ)^v.
function resample_mask!(s)
    rotations!(s)
    rot=s.rot
    region=prefix(s.l)
    tot=0.
    nc=0
    fill!(s.weights,0.)
    @inbounds for j in axes(rot,2), k in axes(rot,2)
        forced=rot[1,j] ⊻ rot[3,j]
        forced==(rot[2,k] ⊻ rot[4,k]) || continue
        diff=(rot[1,j] ⊻ rot[2,k]) & region
        iszero(forced & ~diff) || continue
        u=count_ones(forced)
        v=count_ones(diff)-u
        idx=1+u+(s.l+1)*v
        tot+=s.prior[idx]
        nc+=1
        s.orbit[nc]=(j,k,idx)
        s.mass[nc]=tot
        s.weights[idx]+=s.prior[idx]
    end
    tot>0 || error("missing seam support")
    draw=rand(s.base.rng)*tot
    pos=1
    @inbounds while pos<nc && s.mass[pos]<=draw
        pos+=1
    end
    j,k,_=s.orbit[pos]
    s.base.shifts=(j-1,k-1,j-1,k-1)
    free=~(rot[1,j] ⊻ rot[2,k]) & region
    mask=rot[1,j] ⊻ rot[3,j]
    while !iszero(free)
        x=free & (-free)
        rand(s.base.rng)<s.lambda && (mask|=x)
        free ⊻= x
    end
    s.mask=mask
    tot
end

# Marginalize free Bernoulli bits and all compatible offsets. Average
# per-chain counts first. Only the normalized k histogram is needed later.
function sample!(histogram, s::IncrementSampler, warmup, keep)
    sums = zeros(length(s.prior))
    for step in 1:(warmup + keep)
        update_arms!(s)
        total = resample_mask!(s)
        step <= warmup && continue
        for idx in eachindex(sums)
            sums[idx] += s.weights[idx] / total
        end
    end
    check_increment(s)
    for idx in eachindex(sums), k in eachindex(histogram)
        histogram[k] += sums[idx] * s.conditional[k,idx]
    end
    histogram ./= keep
end

function contribution(hist,g)
    l,R=size(hist,1)-1,size(hist,2)
    all(x->isfinite(x) && x>=0,hist) &&
        all(z->isapprox(z,1.;atol=1e-10),sum(hist;dims=1)) ||
        throw(ArgumentError("need one normalized count histogram per run"))
    weight(b,k)=(b/g.lambda)^k*((1-b)/(1-g.lambda))^(l-k)
    left=[weight(g.left,k) for k in 0:l]
    right=[weight(g.right,k) for k in 0:l]
    a=vec(sum(hist .* left;dims=1))
    b=vec(sum(hist .* right;dims=1))
    f(x,y)=(x>0 && y>0) ? log(x)-log(y) : error("zero histogram overlap")
    S2=f(sum(a),sum(b))
    se=R>=2 ? RS.jk([f(sum(a)-a[r],sum(b)-b[r]) for r in 1:R]) : NaN
    # Kish fraction based on the marginal k probabilities (no time correction).
    ess(w)=sum(hist.*w)^2/(R*sum(hist.*(w.^2)))
    (;S2,se,ess_left=ess(left),ess_right=ess(right))
end

"""
    increment(hist)

Combine independent windows. hist[k+1,r,j] is a normalized k histogram for
run r of window j. Each estimate uses both expectations from the SAME
chains. Delete a whole run for the window's jackknife, then add variances.
No λ=0 or λ=1 trajectory and no quadrature approximation are required.
"""
function increment(hist::AbstractArray{<:Real,3})
    l,R,M=size(hist,1)-1,size(hist,2),size(hist,3)
    l>=1 && R>=2 && M>=1 || throw(ArgumentError("need positive l, ≥2 runs, ≥1 window"))
    grid=window_grid(l,M)
    rows=[contribution(view(hist,:,:,j),grid[j]) for j in 1:M]
    (; S2=sum(x->x.S2,rows),se=sqrt(sum(x->x.se^2,rows)),
       min_ess_fraction=minimum(x->min(x.ess_left,x.ess_right),rows),rows)
end
# Secondary check. H(k,j) is normalized in each window before stacking.
# The same design weights for all windows are retained on each omission.
function weighted_histogram(H;tol=2e-13,maxiter=10000)
    l,M=size(H,1)-1,size(H,2)
    all(x->isfinite(x) && x>=0,H) &&
        all(z->isapprox(z,1.;atol=1e-10),sum(H,dims=1)) ||
        throw(ArgumentError("need normalized histograms"))
    grid=window_grid(l,M)
    W=[g.lambda^k*(1-g.lambda)^(l-k) for k in 0:l,g in grid]
    h=vec(sum(H,dims=2))
    min(h[1],h[end])>0 || error("missing endpoint support")
    g=zeros(l+1)
    z=ones(M)
    znew=similar(z)
    for it in 1:maxiter
        for k in eachindex(g)
            denom=0.
            for j in 1:M
                denom+=W[k,j]/z[j]
            end
            g[k]=h[k]/denom
        end
        g ./= g[1]
        for j in 1:M
            znew[j]=sum(k->W[k,j]*g[k],eachindex(g))
        end
        if maximum(j->abs(log(znew[j]/z[j])),1:M)<tol
            return (;S2=-log(g[end]),it)
        end
        z,znew=znew,z
    end
    error("WHAM did not converge")
end

"""Weighted histogram analysis for multiple equilibrium windows with equal run counts."""
function wham(hist::AbstractArray{<:Real,3})
    l,R,M=size(hist,1)-1,size(hist,2),size(hist,3)
    l>=1 && R>=2 && M>=1 || throw(ArgumentError("need positive l, ≥2 runs, ≥1 window"))
    H=dropdims(sum(hist,dims=2),dims=2)./R
    main=weighted_histogram(H)
    v=0.
    for j in 1:M
        omit=zeros(R)
        for r in 1:R
            Hj=copy(H)
            Hj[:,j].=(R.*H[:,j].-hist[:,r,j])./(R-1)
            omit[r]=weighted_histogram(Hj).S2
        end
        v+=RS.jk(omit)^2
    end
    (;S2=main.S2,se=sqrt(v),iterations=main.it)
end

end
