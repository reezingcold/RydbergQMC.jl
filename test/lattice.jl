using Test, LinearAlgebra, Random, RydbergQMC

@testset "Lattice and ED" begin
    @testset "Geometry and graph invariants" begin
        @test_throws ArgumentError Lattice(0)
        @test_throws ArgumentError rydberg_square_obc(-1, -2, 1)
        @test_throws ArgumentError rydberg_chain_obc(1, NaN)
        lat = Lattice(4)
        @test_throws ArgumentError uniform_sample_bond(lat)
        @test_throws ArgumentError add_bond!(lat, 1, 1, 1)
        @test_throws BoundsError add_bond!(lat, 2, 5, 1)
        @test_throws ArgumentError add_bond!(lat, 1, 2, Inf)
        add_bond!(lat, 3, 1, 3//2)
        @test uniform_sample_bond(Xoshiro(7), lat) == (1, 3)
        @test uniform_sample_bond(lat) == (1, 3)
        @test_throws ArgumentError add_bond!(lat, 1, 3, 4)
        add_bond!(lat, 1, 2, 0)
        @test lat.M_int[3,1] == lat.M_int[1,3] == 1.5
        @test adjacent_sites(lat, 1) == [2,3]
        @test isempty(adjacent_sites(lat, 4))
        @test lat.Nbond == 2
        @test check(lat) == "all proper"
        lat.M_int[3,1] = 2
        @test_throws ArgumentError check(lat)
        chain = rydberg_chain_obc(4, 8)
        @test chain.M_int[1,3] == 8 / 64
        @test chain.M_int[1,4] ≈ 8 / 729
        @test chain.M_int == rydberg_square_obc(1, 4, 8).M_int
        rect = rydberg_square_obc(3, 2, 8.0f0)
        @test check(rect) == "all proper"
        @test rect.Nbond == 15
        @test rect.M_int[1,4] == 8
        @test rect.M_int[1,5] == 1
        @test rect.M_int[3,4] ≈ 8 / 125
    end

    @testset "Independent Kronecker reference" begin
        @test Hamiltonian(rydberg_chain_obc(2, 1), 0, 0)[4,4] == 1
        @test Hamiltonian(Lattice(1), 2, 7) == [0 1; 1 -7]
        @test_throws ArgumentError Hamiltonian(Lattice(13), 1, 0)
        @test_throws ArgumentError Hamiltonian(Lattice(2), Inf, 1)
        @test_throws ArgumentError exact_energy(Lattice(2), 1, 0; β=-1)
        @test_throws ArgumentError exact_energy(Lattice(2), 1, 0; β=NaN)
        lat = Lattice(3)
        add_bond!(lat, 1, 2, 2.0)
        add_bond!(lat, 2, 3, 0.3)
        Ω, δ = 0.7, -0.5
        id = Matrix{Float64}(I, 2, 2)
        n = [0. 0.; 0. 1.]
        h = Ω/2 * [0. 1.; 1. 0.] - δ*n
        ref = kron(h,id,id) + kron(id,h,id) + kron(id,id,h) +
              2.0*kron(n,n,id) + 0.3*kron(id,n,n)
        @test Hamiltonian(lat, Ω, δ) ≈ ref
        ρ = exp(-0.9*ref)
        @test exact_energy(lat, Ω, δ; β=0.9) ≈ tr(ρ*ref) / tr(ρ)
        @test exact_energy(lat, Ω, δ; β=0) ≈ tr(ref)/8
        @test exact_energy(lat, Ω, δ) ≈ eigmin(Symmetric(ref))
        @test exact_energy(lat, Ω, δ; β=1e5) ≈ eigmin(Symmetric(ref))
    end
end
