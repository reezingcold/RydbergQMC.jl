@testset "Sampling API, snapshots and invalid inputs" begin
    lat = rydberg_chain_obc(3,2.)
    pars = (Ω=1.4,δ=0.4,ϵ=0.01,β=0.8)
    m = SSEModel(lat,pars)
    sample = (M=32,Niter=12,warmup=7,thin=3)
    f(c) = c.n
    for run in (finite_temperature_sse, zero_temperature_sse)
        args = (lat,pars,sample)
        res = run(args...,f; rng=Xoshiro(2),return_info=true,check_every=1)
        @test (res.warmup,res.thin,res.sweeps) == (7,3,43)
        @test length(res.data) == 12
        @test run(args...,[f];rng=Xoshiro(2)) == reshape(res.data,12,1)
        @test run(args...,Function[f,density];rng=Xoshiro(2)) ==
              run(args...,(f,density);rng=Xoshiro(2),copy_cell=true)
        keep = Cell[]
        run(args...,c->(push!(keep,c); c.n);rng=Xoshiro(2),copy_cell=true)
        @test getproperty.(keep,:n) == res.data
        @test keep[1].ops !== keep[2].ops
        @test keep[1].model === keep[2].model
        @test_throws ArgumentError run(args...,())
        @test_throws ArgumentError run(lat,pars,(M=0,Niter=3),f)
        @test_throws ArgumentError run(lat,pars,(M=2,Niter=3,thin=0),f)
        @test_throws ArgumentError run(lat,pars,(M=2,Niter=3,warmup=-1),f)
        @test_throws ArgumentError run(lat,pars,(M=2,Niter=-1),f)
        @test_throws ArgumentError run(args...,f;check_every=-2)
    end
    @test_throws ArgumentError SSEModel(Lattice(1);Ω=1,δ=1)
    @test_throws ArgumentError SSEModel(lat;Ω=-1,δ=1)
    @test_throws ArgumentError SSEModel(lat;Ω=1,δ=Inf)
    @test_throws ArgumentError SSEModel(lat;Ω=1,δ=0,ϵ=-1)
    @test_throws ArgumentError projector_sampler(SSEModel(lat;Ω=0.,δ=0.),2)
    @test_throws ArgumentError projector_sampler(m,3)
    @test_throws ArgumentError thermal_sampler(m,0.,32)
    @test_throws DimensionMismatch thermal_sampler(m,0.2,32;initial=[true])
    @test_throws DomainError projector_energy(m,32,0.)
    @test_throws DomainError finite_energy(m,1.,-1.)
    @test_throws ArgumentError finite_energy(m,0.,1.)
    @test projector_energy(m,32,7.) ≈ m.shift - (32*m.L*m.Ω/2)/7
    @test finite_energy(m,0.5,7.) ≈ m.shift - 14
    r = finite_temperature_sse(m,1e4,(M=1,Niter=50),f; rng=Xoshiro(99),
                               cutoff=:ignore,return_info=true)
    @test r.near_cutoff && r.peak_count == 1
    @test_throws ErrorException finite_temperature_sse(m,1e4,(M=1,Niter=50),f;
                                                       rng=Xoshiro(99),cutoff=:error)
    @test_logs (:warn, r"Expansion order") finite_temperature_sse(m,1e4,(M=1,Niter=50),f;rng=Xoshiro(99))
end
