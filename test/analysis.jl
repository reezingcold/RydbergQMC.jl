@testset "Block statistics" begin
    x = [1, 1, 3, 3, 5, 5, 99]
    r = block_stats(x)
    @test (r.used, r.discarded, r.nblocks, r.blocksize) == (6, 1, 3, 2)
    @test r.estimate == 3.0
    @test r.stderr ≈ sqrt(4 / 3)
    @test r.tau_int ≈ 1.25
    @test r.ess ≈ 2.4
    @test block_stats(@view(x[1:6]); blocksize=2) == merge(r, (discarded=0,))
    @test block_stats(1:10; blocksize=1).tau_int ≈ 0.5
    @test block_stats(1:10; blocksize=1).ess ≈ 10.0
    @test block_stats(1:10; blocksize=1).stderr ≈ sqrt(11 / 12)
    @test block_stats(1e12 .+ x).stderr ≈ r.stderr

    # Leave-one-block count means are 4, 3, 2.
    p = block_stats(x; blocksize=2, transform=m -> 10 - 12 / m)
    @test p.estimate == 6.0
    @test p.stderr ≈ sqrt(28 / 9)
    @test (p.tau_int, p.ess) == (r.tau_int, r.ess)
    @test_throws DomainError block_stats([0, 0, 1, 1]; transform=inv)
    @test_throws DomainError block_stats([0.1, 0.0, 0.0, 0.0]; blocksize=1, transform=inv)
    @test_throws DomainError block_stats(zeros(8); transform=inv)
    @test_throws ArgumentError block_stats(1:5; transform=x -> (x, x))

    c = block_stats(fill(0.1, 25))
    @test c.estimate == 0.1 && iszero(c.stderr)
    @test isnan(c.tau_int) && isnan(c.ess)
    a = block_stats([1, 2, 1, 2])
    @test a.tau_int == 0 && isnan(a.ess)
    @test_throws ArgumentError block_stats(Float64[])
    @test_throws ArgumentError block_stats([1])
    @test_throws ArgumentError block_stats([1, NaN])
    @test_throws ArgumentError block_stats(1:7; blocksize=4)
    @test_throws ArgumentError block_stats(1:7; blocksize=0)
end

@testset "Autocorrelation" begin
    x = [1, -1, 1, -1]
    @test autocorrelation(x, 3) ≈ [1, -0.75, 0.5, -0.25]
    @test autocorrelation(1e12 .+ x, 2) ≈ [1, -0.75, 0.5]
    @test autocorrelation(1:5, 0) == [1.0]
    @test all(isnan, autocorrelation(fill(0.1, 9), 2))
    @test_throws ArgumentError autocorrelation(Float64[], 0)
    @test_throws ArgumentError autocorrelation(x, -1)
    @test_throws ArgumentError autocorrelation(x, 4)
    @test_throws ArgumentError autocorrelation([1, Inf], 1)
end
