function sampling_int(p, key, default, minimum)
    x = get(p, key, default)
    x isa Integer && !(x isa Bool) && x >= minimum ||
        throw(ArgumentError("$key must be an integer ≥ $minimum"))
    return Int(x)
end

function make_output(observe, n)
    if observe isa Tuple || observe isa AbstractVector
        isempty(observe) && throw(ArgumentError("provide at least one observable"))
        return Matrix{Float64}(undef, n, length(observe))
    end
    return Vector{Float64}(undef, n)
end
@inline function measure!(dest::Vector, index, f::F, c) where F
    dest[index] = f(c)
    return nothing
end
@inline function measure!(dest::Matrix, index, fs, c)
    for (j, f) in enumerate(fs)
        dest[index,j] = f(c)
    end
    return nothing
end

function run_chain(s, params, observe::F; copy_cell::Bool=false, check_every::Integer=0,
                   cutoff::Symbol=:warn, return_info::Bool=false) where F
    n = sampling_int(params, :Niter, nothing, 1)
    warmup = sampling_int(params, :warmup, 0, 0)
    thin = sampling_int(params, :thin, 1, 1)
    check_every >= 0 || throw(ArgumentError("check_every must be nonnegative"))
    cutoff in (:warn, :error, :ignore) ||
        throw(ArgumentError("cutoff must be :warn, :error or :ignore"))
    total = Base.checked_add(warmup, Base.checked_mul(thin, n))
    out = make_output(observe, n)
    peak = 0
    thermal = s.cell.boundary isa Thermal
    for step in 1:total
        c = sweep!(s)
        if check_every > 0 && step % check_every == 0
            check(c)
        end
        step <= warmup && continue
        peak = max(peak, c.n)
        j = step - warmup
        if j % thin == 0
            measure!(out, j÷thin, observe, copy_cell ? copy(c) : c)
        end
    end
    near_cutoff = thermal && peak >= 0.95 * s.cell.M
    if near_cutoff && cutoff != :ignore
        message = "Expansion order reached $peak of M=$(s.cell.M). Increase M and recheck convergence."
        cutoff == :error && error(message)
        @warn message
    end
    return return_info ? (; data=out, warmup, thin, sweeps=total, peak_count=peak, near_cutoff) : out
end

"""
    finite_temperature_sse(lat, (β=..., Ω=..., δ=..., ϵ=...), (M=..., Niter=...), observe; rng, ...)
    finite_temperature_sse(model, β, params, observe; ...)

Return Niter retained measurements after optional params.warmup sweeps and
params.thin sweeps per row. A tuple or vector of observables gives a matrix.
Callbacks borrow a read-only cell. Use copy_cell=true to isolate mutable
state. Set check_every for validation, cutoff=:error for a strict 95% guard,
and return_info=true for diagnostics alongside the data.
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
finite_temperature_sse for warmup, thinning and callback semantics.
Use site_identity_count and take the mean before calling projector_energy.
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
