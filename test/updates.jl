const QMC = RydbergQMC

@testset "Proposal table and detuning" begin
    lat = Lattice(4)
    add_bond!(lat,1,3,2.)
    m = SSEModel(lat; Ω=1.5, δ=0.65, ϵ=0.01)
    C = construct_Cmat(lat, m.δ, m.ϵ)
    W = construct_Wbond(lat, m.δ, C)
    @test m.shift ≈ sum(C) + m.L*m.Ω/2
    for j in 2:4, i in 1:j-1, k in 1:4
        @test W[k][i,j] ≈ m.weights[i,j][k]
    end
    # Analytic reconstruction of Walker probabilities, with no Monte Carlo noise.
    t = m.proposals
    mass = zeros(length(t.items))
    for k in eachindex(t.prob)
        mass[k] += t.prob[k]
        mass[t.alt[k]] += 1-t.prob[k]
    end
    @test mass ./ length(t.items) ≈ [item.envelope/t.total for item in t.items]
    @test all(p->0 <= p <= 1, t.prob)
    @test length(t.items) == 10 # all pairs carry detuning even with one physical bond
    @test all(i->t.items[i].envelope > 0, eachindex(t.items))
    for z in 0:15
        state = digits(Bool,z; base=2,pad=4)
        w = sum(m.weights[i,j][1+2*state[i]+state[j]] for j in 2:4 for i in 1:j-1)
        @test w ≈ sum(C)+m.δ*count(state)-2*state[1]*state[3]
    end
    small = SSEModel(rydberg_chain_obc(2,1.); Ω=1., δ=0., ϵ=1e-17)
    @test small.weights[1,2][4] ≈ 1e-17
    @test isfinite(small.logweights[1,2][4])
    big = SSEModel(Lattice(2); Ω=1e307,δ=0.)
    @test projector_energy(big,100,50) ≈ -1e307
end

@testset "Local balance, periodic wrap and numerical range" begin
    model = SSEModel(rydberg_chain_obc(2,2.); Ω=4., δ=0.5, ϵ=0.5)
    ops = [Operator(Site,(1,1)), Operator(Site,(2,2)),
           Operator(Bond,(1,2)), Operator(Site,(1,1))]
    for s in (thermal_sampler(model,1.,4), projector_sampler(model,4))
        c = s.cell
        c.initial .= (true,false)
        c.n = c.type == "finite-T" ? 4 : 3
        c.ops .= ops
        append!(s.events[1],(1,3,4))
        s.bits[3] = 2
        f = QMC.segment_logratio(s,1,2,2)
        @test exp(f) ≈ 0.75
        QMC.flip_segment!(s,1,2,2,1,4,false)
        @test check(c) == "all proper"
        @test c[3].value == 1.5
        r = QMC.segment_logratio(s,1,2,2)
        @test f ≈ -r
        @test min(1,exp(f)) / min(1,exp(r)) ≈ 0.75
        @test c[1].type == "-1,a"
        @test c[3].in_stat == [false,false]
        @test c[4].out_stat == c.initial
        if c.type == "finite-T"
            c.ops .= circshift(c.ops,2)
            s.events[1] .= (1,2,3)
            s.bits[1] = 0
            c.initial .= (false,false)
            @test QMC.segment_logratio(s,1,4,4) ≈ -f
            QMC.flip_segment!(s,1,4,4,3,2,true)
            @test check(c) == "all proper"
            @test c.initial == [true,false]
            @test c[1].value == 2.
        end
    end
    s = thermal_sampler(model,0.5,1200)
    fill!(s.cell.ops, Operator(Bond,(1,2)))
    s.cell.n = 1200
    s.cell.initial .= (true,false)
    append!(s.events[1],1:1200)
    fill!(s.bits,2)
    @test QMC.segment_logratio(s,1,1,1200) ≈ 1200log(0.75)
    @test check(s.cell) == "all proper"
    tiny = SSEModel(rydberg_chain_obc(2,1.); Ω=1e-24,δ=0.,ϵ=0.)
    trial = projector_sampler(tiny,4; rng=Xoshiro(1),initial=trues(2))
    QMC.diagonal_sweep!(trial)
    @test trial.cell.n == 4  # direct conditional fallback can only draw a site
    trial.cell.ops[1] = Operator(Bond,(1,2))
    @test_throws ErrorException check(trial.cell)
end

function consistent(s)
    c = sweep!(s)
    check(c) == "all proper" || return false
    x = copy(c.initial)
    for (p,op) in enumerate(c.ops)
        i,j = op.sites
        if op.kind == Flip
            x[i] = !x[i]
        elseif op.kind == Bond
            s.bits[p] == 2x[i]+x[j] || return false
        end
    end
    return state_at(c,c.M) == x
end

@testset "Propagation and bounds" begin
    lat = rydberg_square_obc(3,2,2.)
    for e in (0.,0.01), d in (-1.,0.,1.)
        model = SSEModel(lat; Ω=1.3,δ=d,ϵ=e)
        for s in (thermal_sampler(model,0.8,64;rng=Xoshiro(77)),
                  projector_sampler(model,64;rng=Xoshiro(84)))
            @test all(_->consistent(s), 1:1000)
            c = s.cell
            slices = c.slices
            @test all(p -> slices[p].out_stat == slices[p+1].in_stat, 1:63)
            @test c[2:4][1].out_stat == state_at(c,2)
            @test_throws BoundsError state_at(c,-1)
            @test_throws BoundsError state_at(c,65)
            @test_throws DimensionMismatch state_at!(falses(5),c,3)
            @test_throws ArgumentError state_at!(c.initial,c,1)
            @test state_at!(falses(6),c,3) == state_at(c,3)
            bad = copy(c)
            bad.n += 1
            @test_throws ErrorException check(bad)
            @test check(c) == "all proper"
        end
    end
    m = SSEModel(lat; Ω=2.,δ=0.)
    broken = thermal_sampler(m,1,2).cell
    broken.ops[1] = Operator(Flip,(1,1))
    broken.n = 1
    @test_throws ErrorException check(broken)
    padded = projector_sampler(m,2).cell
    padded.ops[1] = QMC.PAD
    @test_throws ErrorException check(padded)
end

@testset "Integer diagonal mass and zero drive" begin
    # For L=2,V=1,Ω=δ=ϵ=0, M=3, β=2 the truncated Z is
    # 4 + 3*(2 + 2 + 8/6) = 20. A deterministic scan misses 010 and 101.
    m = SSEModel(rydberg_chain_obc(2,1.); Ω=0.,δ=0.,ϵ=0.)
    alt(c) = c.ops[1].kind == c.ops[3].kind != c.ops[2].kind
    values = finite_temperature_sse(m,2.,(M=3,Niter=30_000,warmup=500),
              (c->iszero(c.n),alt);rng=Xoshiro(2026),cutoff=:ignore)
    @test sum(values[:,1])/size(values,1) ≈ 0.2 atol=0.025
    @test sum(values[:,2]) > 0
    empty_model = SSEModel(Lattice(2); Ω=0., δ=0.)
    @test all(iszero, finite_temperature_sse(empty_model,1.,(M=5,Niter=20),expansion_order))
    m1 = SSEModel(Lattice(2); Ω=2.,δ=0.)
    x = finite_temperature_sse(m1,0.5,(M=1,Niter=500,thin=2),expansion_order;
                               rng=Xoshiro(714),cutoff=:ignore)
    @test 0 < sum(x) < length(x)
end
