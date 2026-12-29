# These files used to redefine the same global types twice.
module LegacyAPI
using Test, Random
include(joinpath(@__DIR__, "..", "src", "FiniteTemperatureSSE.jl"))
include(joinpath(@__DIR__, "..", "src", "ZeroTemperatureSSE.jl"))

@testset "Original public entry points" begin
    lat = rydberg_chain_obc(2, 1.)
    p = (Ω=1.,δ=0.25,ϵ=0.1,β=0.5)
    opts = (M=20,Niter=8)
    f(c::Cell) = c.n
    g(c::Cell) = c[c.M÷2].out_stat[1]
    @test size(finite_temperature_sse(lat,p,opts,f;rng=Xoshiro(1))) == (8,)
    @test size(finite_temperature_sse(lat,p,opts,[f,g];rng=Xoshiro(1))) == (8,2)
    @test size(zero_temperature_sse(lat,p,opts,[f];rng=Xoshiro(1))) == (8,1)
    @test size(zero_temperature_sse(lat,p,opts,f;rng=Xoshiro(1))) == (8,)
end
end
