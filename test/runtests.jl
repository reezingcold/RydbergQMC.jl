using RydbergQMC, LinearAlgebra, Random, Test

@testset "RydbergQMC" begin
    include("lattice.jl")
    include("analysis.jl")
    include("updates.jl")
    include("api.jl")
    include("observations.jl")
    include("legacy.jl")
    include("physics.jl")
    include("entropy.jl")
end
