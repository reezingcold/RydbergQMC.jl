# Compare every leaf of an online summary with an independent scalar trace.
function check_observation_stats(x, r, b)
    if x isa NamedTuple
        @test keys(r.mean) == keys(x)
        for key in keys(x)
            sub = (; mean=r.mean[key], std=r.std[key], stderr=r.stderr[key],
                   tau_int=r.tau_int[key], ess=r.ess[key])
            check_observation_stats(x[key], sub, b)
        end
        return
    end
    @test eltype(x) == Float64
    shape = Base.tail(size(x))
    for field in (:mean, :std, :stderr, :tau_int, :ess)
        @test size(r[field]) == shape
    end
    for I in CartesianIndices(shape)
        idx = Tuple(I)
        ref = block_stats(view(x, :, idx...); blocksize=b)
        expected = (; mean=ref.estimate, std=ref.std, stderr=ref.stderr,
                    tau_int=ref.tau_int, ess=ref.ess)
        for (field, value) in pairs(expected)
            @test isapprox(r[field][idx...], value; nans=true, atol=1e-12)
        end
    end
end

@testset "Occupation observables and output modes" begin
    lat = rydberg_chain_obc(3, 2.0)
    p = (Ω=1.4, δ=0.4, ϵ=0.01, β=0.8)
    model = SSEModel(lat, p)
    opts = (M=32, Niter=11, warmup=2, thin=3)

    # Two flips separate the boundary occupation from the midpoint occupation.
    initial = Bool[1, 0, 1]
    thermal = thermal_sampler(model, p.β, 4; initial).cell
    projector = projector_sampler(model, 4; initial).cell
    for (c, x) in ((thermal, [1, 0, 1]), (projector, [0, 0, 1]))
        c.ops[1] = c.ops[4] = Operator(Flip, (1, 1))
        c.n = 2
        @test check(c) == "all proper"
        @test n(c) == density(c) == sum(x) / c.L
        @test n_i(c) == [n_i(c, i) for i in 1:c.L] == x
        pairs = [n_in_j(c, i, j) for i in 1:c.L, j in 1:c.L]
        @test n_in_j(c) == pairs == x * x'
        @test occupation_observables(c) == (n=n(c), n_i=x, n_in_j=pairs)
        @test c.initial == initial
    end

    for (run, args) in ((finite_temperature_sse, (model, p.β, opts)),
                        (zero_temperature_sse, (model, opts)))
        info = run(lat, p, opts, occupation_observables; rng=Xoshiro(2),
                   output=:both, blocksize=4, return_info=true)
        @test (info.warmup, info.thin, info.sweeps) == (2, 3, 35)
        raw = run(args..., occupation_observables; rng=Xoshiro(2))
        @test info.data.samples == raw
        @test run(args..., n; rng=Xoshiro(2)) == raw.n
        @test run(args..., density; rng=Xoshiro(2)) == raw.n
        @test run(args..., n_i; rng=Xoshiro(2)) == raw.n_i
        @test run(args..., n_in_j; rng=Xoshiro(2)) == raw.n_in_j
        @test run(args..., c -> n_in_j(c, 1, 3); rng=Xoshiro(2)) == raw.n_in_j[:, 1, 3]
        @test size(raw.n_i) == (11, 3)
        @test size(raw.n_in_j) == (11, 3, 3)
        stats = run(args..., occupation_observables; rng=Xoshiro(2), output=:stats, blocksize=4)
        @test isequal(stats, info.data.stats)
        check_observation_stats(raw, stats, 4)

        # A single callback can return an array directly. The old collection
        # interface still gives one column per scalar callback.
        @test run(args..., c -> n_i(c)[1:2]; rng=Xoshiro(2)) == raw.n_i[:, 1:2]
        @test run(args..., c -> n_in_j(c)[1:2, :]; rng=Xoshiro(2)) == raw.n_in_j[:, 1:2, :]
        fs = (density, c -> n_i(c, 2))
        old = run(args..., fs; rng=Xoshiro(2), output=:both)
        @test old.samples == hcat(raw.n, raw.n_i[:, 2])
        @test run(args..., Function[fs...]; rng=Xoshiro(2)) == old.samples
        check_observation_stats(old.samples, old.stats, isqrt(opts.Niter))
    end
end

@testset "Reused buffers, scalar statistics and incomplete blocks" begin
    model = SSEModel(rydberg_chain_obc(2, 1.0); Ω=1.0, δ=0.25)
    opts = (M=16, Niter=7, warmup=3, thin=2)
    trace = [1, 1, 3, 3, 5, 5, 99]
    calls = Ref(0)
    v, m = zeros(Int, 2), zeros(Int, 2, 3)
    function buffered(c)
        k = (calls[] += 1)
        v[1], v[2] = isodd(k), 7
        m .= trace[k] .* [1 2 3; 4 5 6]
        return (value=trace[k], nested=(v=v, m=m))
    end
    for output in (:samples, :both, :stats)
        calls[] = 0
        r = zero_temperature_sse(model, opts, buffered; output, rng=Xoshiro(3))
        @test calls[] == opts.Niter
        if output != :stats
            x = output == :samples ? r : r.samples
            @test x.value == trace
            @test x.nested.v == hcat(isodd.(1:7), fill(7, 7))
            @test x.nested.m == reshape(trace, 7, 1, 1) .* reshape([1 2 3; 4 5 6], 1, 2, 3)
        end
        if output != :samples
            s = output == :stats ? r : r.stats
            @test s.mean.value == 3.0
            @test s.std.value ≈ sqrt(16 / 5)
            @test s.stderr.value ≈ sqrt(4 / 3)
            @test s.tau_int.value ≈ 1.25
            @test s.ess.value ≈ 2.4
            @test s.tau_int.nested.v[1] == 0
            @test isnan(s.tau_int.nested.v[2]) && all(isnan, s.ess.nested.v)
            output == :both && check_observation_stats(r.samples, s, 2)
        end
    end
    @test_throws ArgumentError block_stats(trace; blocksize=true)
    @test block_stats(trace; transform=x -> 2x).std ≈ sqrt(16 / 5)
    scalar = zero_temperature_sse(model, opts, c -> c.n; output=:both, blocksize=1, rng=Xoshiro(3))
    @test size(scalar.samples) == (7,)
    check_observation_stats(scalar.samples, scalar.stats, 1)
end

@testset "Observation validation" begin
    model = SSEModel(rydberg_chain_obc(2, 1.0); Ω=1.0, δ=0.25)
    sample(f; kwargs...) = zero_temperature_sse(model, (M=8, Niter=4), f; rng=Xoshiro(3), kwargs...)
    @test length(sample(density; blocksize=5)) == 4
    @test_throws ArgumentError sample(density; output=:unknown)
    @test_throws ArgumentError sample(density; output=:stats, blocksize=0)
    @test_throws ArgumentError sample(density; output=:both, blocksize=3)
    @test_throws ArgumentError sample((density, n_i))
    @test_throws ArgumentError sample(c -> zeros(2, 2, 2))
    @test_throws Union{ArgumentError,DomainError} sample(c -> Inf; output=:stats)
    for output in (:samples, :stats, :both)
        k = Ref(0)
        resize = c -> (data=zeros(2, k[] += 1),)
        @test_throws Union{ArgumentError,DimensionMismatch} sample(resize; output)
        k[] = 0
        rename = c -> (k[] += 1) == 1 ? (a=1,) : (b=1,)
        @test_throws Union{ArgumentError,DimensionMismatch} sample(rename; output)
    end
end

@testset "Online block accounting and storage" begin
    model = SSEModel(rydberg_chain_obc(4, 1.1^6); Ω=1., δ=0.8)
    config = (M=32, Niter=7, thin=2)
    values = 1e12 .+ [1, 1, 3, 3, 5, 5, 99]
    for run in (finite_temperature_sse, zero_temperature_sse)
        args = run === finite_temperature_sse ? (model, 0.5) : (model,)
        k = Ref(0)
        s = run(args..., config, c -> values[k[] += 1]; rng=Xoshiro(4),
                output=:stats, blocksize=2)
        @test (s.nblocks, s.blocksize, s.used, s.discarded) == (3, 2, 6, 1)
        @test s.mean == 1e12 + 3
        @test s.std ≈ sqrt(16/5)
        @test s.stderr ≈ sqrt(4/3)
        @test s.tau_int ≈ 1.25
        @test s.ess ≈ 2.4
        # The result size is independent of the number of blocks and samples.
        sizes = map((8, 128)) do rows
            res = run(args..., (M=32, Niter=rows), occupation_observables;
                      output=:stats, blocksize=4, rng=Xoshiro(7))
            @test res.mean.n_i ≈ diag(res.mean.n_in_j)
            @test res.mean.n ≈ sum(res.mean.n_i) / model.L
            @test res.nblocks == rows ÷ 4
            Base.summarysize(res)
        end
        @test first(sizes) == last(sizes)
        # One retained sample is sufficient when no statistics are requested.
        r = run(args..., (M=32, Niter=1), n_in_j; rng=Xoshiro(7))
        @test size(r) == (1, 4, 4)
        @test_throws ArgumentError run(args..., config, c -> (;))
        @test_throws ArgumentError run(args..., config, c -> (x=[NaN],); output=:stats)
        @test_throws ArgumentError run(args..., config, n; output=:stats, blocksize=true)
    end
end
