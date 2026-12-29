function sampling_int(p, key, default, minimum)
    x = get(p, key, default)
    x isa Integer && !(x isa Bool) && x >= minimum ||
        throw(ArgumentError("$key must be an integer ≥ $minimum"))
    return Int(x)
end

function run_chain(s, params, observe::F; copy_cell::Bool=false, check_every::Integer=0,
                   cutoff::Symbol=:warn, return_info::Bool=false,
                   output::Symbol=:samples, blocksize=nothing) where F
    n = sampling_int(params, :Niter, nothing, 1)
    warmup = sampling_int(params, :warmup, 0, 0)
    thin = sampling_int(params, :thin, 1, 1)
    check_every >= 0 || throw(ArgumentError("check_every must be nonnegative"))
    cutoff in (:warn, :error, :ignore) ||
        throw(ArgumentError("cutoff must be :warn, :error or :ignore"))
    total = Base.checked_add(warmup, Base.checked_mul(thin, n))
    output in (:samples, :stats, :both) ||
        throw(ArgumentError("output must be :samples, :stats or :both"))
    b = 0
    if output !== :samples
        b = isnothing(blocksize) ? isqrt(n) : blocksize
        b isa Integer && !(b isa Bool) && 1 <= b <= n ÷ 2 ||
            throw(ArgumentError("statistics require a positive blocksize and at least two complete blocks"))
        b = Int(b)
    end
    observer = prepare_observer(observe, s.cell)
    out, peak = collect_measurements!(s, observer, n, warmup, thin, total, copy_cell,
                                      check_every, output, b)
    near_cutoff = s.cell.boundary isa Thermal && peak >= 0.95 * s.cell.M
    if near_cutoff && cutoff != :ignore
        message = "Expansion order reached $peak of M=$(s.cell.M). Increase M and recheck convergence."
        cutoff == :error && error(message)
        @warn message
    end
    return return_info ? (; data=out, warmup, thin, sweeps=total, peak_count=peak, near_cutoff) : out
end

function collect_measurements!(s, observer::F, n, warmup, thin, total, copy_cell,
                               check_every, output, b) where F
    rows = output === :stats ? 0 : n
    used = iszero(b) ? 0 : n - n % b
    local out
    peak = 0
    for step in 1:total
        c = sweep!(s)
        if check_every > 0 && step % check_every == 0
            check(c)
        end
        step <= warmup && continue
        peak = max(peak, c.n)
        j = step - warmup
        if j % thin == 0
            value = observer(copy_cell ? copy(c) : c)
            # Learn the layout from the first retained observation, never from a probe.
            if j == thin
                out = make_output(value, rows, b)
            end
            measure!(out, j÷thin, value, b, used)
        end
    end
    return finish_output(out, output, n, used, b), peak
end

"""
    finite_temperature_sse(lat, (β=..., Ω=..., δ=..., ϵ=...), (M=..., Niter=...), observe; rng, ...)
    finite_temperature_sse(model, β, params, observe; ...)

Measure after warmup and then every `params.thin` sweeps. Each `observe(c)`
can return a real scalar, vector, matrix or nested NamedTuple with fixed
shapes and keys. A tuple or vector of scalar callbacks gives one column per
callback. The cell is borrowed read-only. Use `copy_cell=true` to isolate it.

- `output=:samples` (default) collects all `params.Niter` rows as Float64
  arrays, sampling axis first, with NamedTuple keys preserved.
- `output=:stats` streams `mean`, `std`, `stderr`, `tau_int` and `ess` in the
  shape of one observation. `std` uses the sample variance and `stderr` is
  the standard error across complete block means. The time unit of `tau_int`
  is one retained row. Constant traces have undefined `tau_int` and `ess`.
- `output=:both` returns `(; samples, stats)` from the same measurements.

For statistics `blocksize` defaults to `isqrt(params.Niter)`. At least two
complete blocks are required. Only statistics omit a trailing partial block.
Inspect `stats.used`, `stats.discarded`, `stats.blocksize` and `stats.nblocks`.
Set `check_every` for validation, `cutoff=:error` for a strict 95% guard and
`return_info=true` to wrap the result in `data` alongside run diagnostics.
"""
function finite_temperature_sse(lat::Lattice, p::NamedTuple, params::NamedTuple,
                                observe::F; kwargs...) where F
    return finite_temperature_sse(SSEModel(lat,p), p.β, params, observe; kwargs...)
end
function finite_temperature_sse(model::SSEModel, β::Real, params::NamedTuple, observe::F;
                                rng::AbstractRNG=Random.default_rng(), initial=nothing,
                                kwargs...) where F
    M = sampling_int(params, :M, nothing, 1)
    s = thermal_sampler(model, β, M; rng, initial)
    return run_chain(s, params, observe; kwargs...)
end

"""
    zero_temperature_sse(lat, (Ω=..., δ=..., ϵ=...), (M=..., Niter=...), observe; rng, ...)
    zero_temperature_sse(model, params, observe; ...)

Sample the full even projector length M with free edges. See
`finite_temperature_sse` for warmup, thinning, `output`,
`blocksize` and callback semantics. `occupation_observables` evaluates
density and both occupation moments at the midpoint. Take the mean of
`site_identity_count` before calling `projector_energy`.
"""
function zero_temperature_sse(lat::Lattice, p::NamedTuple, params::NamedTuple,
                              observe::F; kwargs...) where F
    return zero_temperature_sse(SSEModel(lat,p), params, observe; kwargs...)
end
function zero_temperature_sse(model::SSEModel, params::NamedTuple, observe::F;
                              rng::AbstractRNG=Random.default_rng(), initial=nothing,
                              kwargs...) where F
    M = sampling_int(params, :M, nothing, 1)
    s = projector_sampler(model, M; rng, initial)
    return run_chain(s, params, observe; kwargs...)
end
