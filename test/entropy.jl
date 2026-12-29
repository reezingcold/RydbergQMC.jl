@testset "Rényi-2 from independent endpoint chains" begin
    # Sites 1 and 3 form a Bell pair. Site 2 is in a product state.
    chains = [UInt64[0, 5] for _ in 1:6]
    pair = renyi2_entropy(chains, 3, [1, 3]; profile=true)
    @test pair.method == :endpoint
    @test getproperty.(pair.curve, :l) == [0, 1, 2]
    @test getproperty.(pair.curve, :S2) ≈ [0, log(2), 0] atol=1e-12
    @test pair.purity ≈ 1
    @test pair.stderr < 1e-12
    @test renyi2_entropy(chains, 3, 1).S2 ≈ log(2)
    @test renyi2_entropy(chains, 3, [2]).S2 ≈ 0 atol=1e-12

    # Endpoint frequencies are amplitudes. A 2:1 ratio gives Schmidt
    # probabilities 4/5 and 1/5, and hence purity 17/25.
    bits = [[Bool[0,0], Bool[0,0], Bool[1,1]] for _ in 1:6]
    r = renyi2_entropy(bits, 2, 1)
    @test r.curve === nothing
    @test r.purity ≈ 17/25
    @test r.S2 ≈ -log(17/25)
    four = renyi2_entropy(chains[1:4], 3, 1)
    @test four.S2 ≈ log(2)
    @test isnan(four.stderr)
    disjoint = renyi2_entropy([[x] for x in 0:5], 3, 1)
    @test isnan(disjoint.S2) && disjoint.status == :no_overlap
    @test_throws ArgumentError renyi2_entropy(chains[1:3], 3, 1)
    @test_throws ArgumentError renyi2_entropy(chains, 2, 1)
    @test_throws ArgumentError renyi2_entropy(chains, 3, [1, 1])
    @test_throws ArgumentError renyi2_entropy(chains, 3, 1; method=:swap)
end

@testset "Rényi-2 against the finite-power projector" begin
    lat = Lattice(4)
    for j in 2:4, i in 1:j-1
        add_bond!(lat, i, j, 2.7 / min(j-i, 4-j+i)^6)
    end
    model = SSEModel(lat; Ω=1., δ=1.1)
    K = 12
    # Use the SSE sign convention. K is the power on each arm.
    T = model.shift * I - Hamiltonian(lat, -model.Ω, model.δ)
    ψ = normalize(T^K * ones(16))
    for method in (:dynamic, :swap, :equilibrium, :endpoint)
        opts = (; method, periodic=true, seed=1729, runs=6, warmup=400, keep=4000)
        r = renyi2_entropy(model, K, 2; opts..., profile=true)
        @test r.method == method
        @test getproperty.(r.curve, :l) == [0, 1, 2]
        @test r.curve[1].S2 == r.curve[1].stderr == 0
        @test r.S2 == r.curve[end].S2
        @test r.stderr == r.curve[end].stderr
        for row in r.curve[2:end]
            X = reshape(ψ, :, 1 << row.l)
            exact = -log(sum(abs2, X' * X))
            @test isfinite(row.stderr) && row.stderr >= 0
            @test row.purity ≈ exp(-row.S2)
            @test row.S2 ≈ exact atol=clamp(6row.stderr, 0.04, 0.15)
        end
        # Chain seeds must be independent of thread scheduling.
        short = merge(opts, (keep=400, warmup=40))
        s = renyi2_entropy(model, K; short..., threaded=false)
        t = renyi2_entropy(model, K, 2; short..., threaded=true)
        @test (s.S2, s.stderr) == (t.S2, t.stderr)
    end
    @test renyi2_entropy(model; A=0).S2 == 0
    @test renyi2_entropy(model; A=1:4).purity == 1
    opts = (; K, runs=4, warmup=100, keep=800, seed=112)
    wham = renyi2_entropy(model; opts..., method=:equilibrium, reweight=:wham)
    @test isfinite(wham.S2) && isfinite(wham.stderr)
    # A disconnected cut needs relabeling before a prefix SWAP. Cyclic
    # shifts are invalid on these permuted labels, even on a physical ring.
    d = renyi2_entropy(model; opts..., A=[1, 3], periodic=true, enhanced=false)
    @test d.method == :dynamic && !d.diagnostics.periodic
    @test_throws ArgumentError renyi2_entropy(model, 3, 2)
    @test_throws ArgumentError renyi2_entropy(model, K, 5)
    @test_throws ArgumentError renyi2_entropy(model, K, 2; method=:unknown)
    @test_throws ArgumentError renyi2_entropy(model, K, 2; runs=1)
    @test_throws ArgumentError renyi2_entropy(model, K, 2; keep=0)
    obc = SSEModel(rydberg_chain_obc(4, 2.7); Ω=1., δ=1.1)
    @test_throws ArgumentError renyi2_entropy(obc, K, 2; periodic=true)
end

@testset "Rényi-2 ordered sites, pure-state limits and input checks" begin
    model = SSEModel(rydberg_chain_obc(4, 1.7); Ω=1., δ=0.8, ϵ=0.)
    args = (K=14, seed=95, runs=5, keep=1300, warmup=120, threaded=false)
    # A site permutation must not change the original interaction graph.
    v = copy(model.V)
    sites = [3, 1, 4, 2]
    lat = Lattice(4)
    for j in 2:4, i in 1:j-1
        add_bond!(lat, i, j, v[sites[i],sites[j]])
    end
    other = SSEModel(lat; Ω=1., δ=0.8, ϵ=0.)
    for method in (:dynamic, :swap, :equilibrium)
        x = renyi2_entropy(model, sites; args..., method, profile=true)
        y = renyi2_entropy(other, 1:3; args..., method, profile=true)
        @test x.curve[1:4] == y.curve
        @test x.S2 == x.stderr == 0.
        @test x.status == :exact
    end
    @test v == model.V
    @test renyi2_entropy(model, Int[]; args...).status == :exact
    @test_throws ArgumentError renyi2_entropy(model; A=[2,2])
    @test_throws ArgumentError renyi2_entropy(model; A=Bool[true, false])
    @test_throws ArgumentError renyi2_entropy(model; method=:swap, windows=2)
    @test_throws ArgumentError renyi2_entropy(model; method=:equilibrium, windows=0)
    @test_throws ArgumentError renyi2_entropy(model; method=:endpoint, runs=3)
    @test_throws ArgumentError renyi2_entropy(model; seed=-1)
    large = SSEModel(Lattice(65); Ω=1., δ=0.)
    @test_throws ArgumentError renyi2_entropy(large; method=:endpoint)
    @test_throws ArgumentError renyi2_entropy(large; method=:equilibrium)
    @test_throws ArgumentError renyi2_entropy(large; enhanced=true)
    @test isfinite(renyi2_entropy(large, 2, 1; keep=60, warmup=10, seed=7).S2)
end
