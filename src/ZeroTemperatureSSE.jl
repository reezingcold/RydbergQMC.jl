# Legacy standalone entry point. New code should use `using RydbergQMC`.
if !isdefined(@__MODULE__, :RydbergQMC)
    include("RydbergQMC.jl")
end
using .RydbergQMC
