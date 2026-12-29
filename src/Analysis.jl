# Diagnostics for a scalar time series after warmup and any thinning.
function _checked_statistic(transform, x)
    y = transform(x)
    y isa Real || throw(ArgumentError("transform must return a real scalar"))
    z = Float64(y)
    isfinite(z) || throw(DomainError(x, "transform must be finite at every jackknife mean"))
    return z
end

"""
    block_stats(samples; blocksize=isqrt(length(samples)), transform=identity)

Group a finite scalar trace into consecutive equal blocks. At least two full
blocks are required. The trailing incomplete block is excluded from all
estimates. The result reports `nblocks`, `blocksize`, `used` and `discarded`.

`estimate` is `transform(mean(retained_samples))`. The standard error `stderr`
uses a delete-one-block jackknife, including the transform in every replicate.
For example, use `transform=m -> S - K*a/m` for the projector count estimator.
A nonfinite transform, including division by a zero leave-out mean, is an error.

`std` is the sample standard deviation of the untransformed retained trace,
with denominator `used - 1`. The raw observable's `tau_int` is estimated in saved sample intervals as
`blocksize * var(block_means) / (2 * var(retained_samples))`. Independent
samples have a limiting value of 0.5. The effective sample count `ess` is
`used / (2 * tau_int)` and can exceed `used` for anticorrelated data. Constant
traces have undefined (NaN) diagnostics. If block means are identical but the
trace varies, `tau_int` is zero and `ess` is undefined. Check several block
sizes for stable errors while retaining many blocks.
"""
function block_stats(samples::AbstractVector{<:Real};
                     blocksize::Integer=isqrt(length(samples)), transform=identity)
    !(blocksize isa Bool) && 1 <= blocksize <= length(samples) ÷ 2 ||
        throw(ArgumentError("require a positive blocksize and at least two complete blocks"))
    all(isfinite, samples) || throw(ArgumentError("samples must be finite"))
    b = Int(blocksize)
    nblocks, discarded = divrem(length(samples), b)
    used = b * nblocks
    start = firstindex(samples)
    retained = @view samples[start:start+used-1]

    # Recenter traces with a large DC offset. Keep zero counts exactly zero.
    lo, hi = extrema(retained)
    origin = clamp(0.0, Float64(lo), Float64(hi))
    sums = Vector{Float64}(undef, nblocks)
    for j in eachindex(sums)
        i = start + (j-1)*b
        sums[j] = sum(x -> Float64(x) - origin, @view samples[i:i+b-1])
    end
    total = sum(sums)
    isfinite(total) || throw(ArgumentError("sample sums exceed Float64 range"))
    center = total / used
    estimate = _checked_statistic(transform, origin + center)
    rawvar = sum(x -> abs2((Float64(x) - origin) - center), retained) / (used - 1)
    blockvar = sum(s -> abs2(s/b - center), sums) / (nblocks - 1)
    isfinite(rawvar) && isfinite(blockvar) || throw(ArgumentError("sample variance exceeds Float64 range"))
    tau_int, ess = block_diagnostics(rawvar, blockvar, used, b)

    # Reuse the block sums as storage for the centered jackknife replicates.
    for j in eachindex(sums)
        x = origin + (total - sums[j]) / (used - b)
        sums[j] = _checked_statistic(transform, x) - estimate
    end
    jkmean = sum(sums) / nblocks
    stderr = sqrt((nblocks - 1) / nblocks * sum(y -> abs2(y - jkmean), sums))
    isfinite(stderr) || throw(ArgumentError("jackknife error exceeds Float64 range"))
    return (; estimate, stderr, nblocks, blocksize=b, used, discarded, tau_int, ess, std=sqrt(rawvar))
end

function block_diagnostics(rawvar, blockvar, used, b)
    tau_int = iszero(rawvar) ? NaN : b * blockvar / (2 * rawvar)
    ess = tau_int > 0 ? used / (2 * tau_int) : NaN
    return tau_int, ess
end

"""
    autocorrelation(samples, maxlag)

Return the normalized autocorrelation at lags `0:maxlag` in saved sample
intervals. Each lag sums products of overlapping centered samples and divides
by the full sum of squared deviations. A constant trace yields NaNs. Direct
evaluation costs O(length(samples) * (maxlag + 1)).
"""
function autocorrelation(samples::AbstractVector{<:Real}, maxlag::Integer)
    n = length(samples)
    0 <= maxlag < n || throw(ArgumentError("require 0 ≤ maxlag < length(samples)"))
    d = Float64[x for x in samples]
    all(isfinite, d) || throw(ArgumentError("samples must be finite Float64 values"))
    d .-= first(d)
    d .-= sum(d) / n
    ss = sum(abs2, d)
    isfinite(ss) || throw(ArgumentError("sample variance exceeds Float64 range"))
    k = Int(maxlag)
    iszero(ss) && return fill(NaN, k + 1)
    out = Vector{Float64}(undef, k + 1)
    out[1] = 1.0
    for lag in 1:k
        out[lag+1] = dot(@view(d[1:n-lag]), @view(d[lag+1:n])) / ss
    end
    return out
end
