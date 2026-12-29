"""
    Lattice(L)

An empty graph on sites `1:L`. Use `add_bond!` to register each unordered pair
once. The adjacency and coupling matrices are symmetric. A missing edge has
zero coupling, while a registered zero-strength edge still counts as a bond.
"""
mutable struct Lattice
    L::Int
    M_ad::Matrix{Int}
    M_int::Matrix{Float64}
    Nbond::Int
    bonds::Vector{NTuple{2,Int}}
end

function Lattice(L::Integer)
    L > 0 || throw(ArgumentError("L must be positive"))
    n = Int(L)
    return Lattice(n, zeros(Int, n, n), zeros(n, n), 0, NTuple{2,Int}[])
end

function _finite_coupling(V::Real)
    v = Float64(V)
    isfinite(v) || throw(ArgumentError("couplings must be finite"))
    return v
end

"""Register an undirected interaction. Self-bonds and duplicates are errors."""
function add_bond!(lat::Lattice, node1::Integer, node2::Integer, V::Real)
    checkbounds(lat.M_ad, node1, node2)
    i, j = minmax(Int(node1), Int(node2))
    i != j || throw(ArgumentError("a bond must connect different sites"))
    iszero(lat.M_ad[i,j]) || throw(ArgumentError("duplicate bond ($i, $j)"))
    v = _finite_coupling(V)
    push!(lat.bonds, (i, j))
    lat.M_ad[i,j] = lat.M_ad[j,i] = 1
    lat.M_int[i,j] = lat.M_int[j,i] = v
    lat.Nbond += 1
    return lat
end

"""Check that the bond list, adjacency and interaction matrices agree."""
function check(lat::Lattice)
    L = lat.L
    L > 0 && size(lat.M_ad) == size(lat.M_int) == (L, L) ||
        throw(ArgumentError("invalid lattice dimensions"))
    lat.Nbond == length(lat.bonds) || throw(ArgumentError("invalid bond count"))
    seen = falses(L, L)
    for (i, j) in lat.bonds
        1 <= i < j <= L && !seen[i,j] || throw(ArgumentError("invalid bond ($i, $j)"))
        seen[i,j] = true
    end
    for j in 1:L, i in 1:j
        lat.M_ad[i,j] == lat.M_ad[j,i] == seen[i,j] ||
            throw(ArgumentError("inconsistent adjacency at ($i, $j)"))
        v = lat.M_int[i,j]
        isfinite(v) && v == lat.M_int[j,i] && (seen[i,j] || iszero(v)) ||
            throw(ArgumentError("invalid coupling at ($i, $j)"))
    end
    return "all proper"
end

adjacent_sites(lat::Lattice, site::Integer) = findall(!iszero, @view lat.M_ad[:,site])

function uniform_sample_bond(rng::AbstractRNG, lat::Lattice)
    isempty(lat.bonds) && throw(ArgumentError("the lattice has no registered bonds"))
    return rand(rng, lat.bonds)
end
uniform_sample_bond(lat::Lattice) = uniform_sample_bond(Random.default_rng(), lat)

"""Open chain, nearest-neighbor interaction V, all pairs coupled by V/r⁶."""
function rydberg_chain_obc(L::Integer, V::Real)
    v = _finite_coupling(V)
    lat = Lattice(L)
    for i in 1:lat.L-1, j in i+1:lat.L
        add_bond!(lat, i, j, v / Float64(j-i)^6)
    end
    return lat
end

"""
    rydberg_square_obc(Lx, Ly, V)

Open rectangular array with interactions V/r⁶. Sites are numbered with x
running fastest, so that `i = x + (y-1)*Lx` for one-based coordinates.
"""
function rydberg_square_obc(Lx::Integer, Ly::Integer, V::Real)
    Lx > 0 && Ly > 0 || throw(ArgumentError("both lattice dimensions must be positive"))
    v = _finite_coupling(V)
    nx = Int(Lx)
    lat = Lattice(Base.checked_mul(nx, Int(Ly)))
    for i in 1:lat.L-1
        yi, xi = divrem(i-1, nx)
        for j in i+1:lat.L
            yj, xj = divrem(j-1, nx)
            r2 = Float64(xj-xi)^2 + Float64(yj-yi)^2
            add_bond!(lat, i, j, v / r2^3)
        end
    end
    return lat
end

"""
    Hamiltonian(lat, Ω, δ)

Dense ED reference for up to 12 sites, with the original positive transverse
field +Ω/2. Site 1 is the most significant bit. Each pair contributes once.
"""
function Hamiltonian(lat::Lattice, Ω::Real, δ::Real)
    L = lat.L
    L <= 12 || throw(ArgumentError("dense exact diagonalization requires L <= 12"))
    check(lat)
    h, d = Float64(Ω)/2, Float64(δ)
    isfinite(h) && isfinite(d) || throw(ArgumentError("Ω and δ must be finite"))
    dim = 1 << L
    H = zeros(dim, dim)
    for x in 0:dim-1
        # A local Pauli X toggles exactly one bit in the basis state.
        for bit in 0:L-1
            H[x+1, xor(x, 1 << bit)+1] = h
        end
        diagonal = -d * count_ones(x)
        for (i, j) in lat.bonds
            if !iszero(x & (1 << (L-i))) && !iszero(x & (1 << (L-j)))
                diagonal += lat.M_int[i,j]
            end
        end
        isfinite(diagonal) || throw(ArgumentError("nonfinite diagonal energy"))
        H[x+1,x+1] = diagonal
    end
    return H
end

"""
    exact_energy(lat, Ω, δ; β=Inf)

Total ground-state energy at β=Inf, or total thermal internal energy at finite
β ≥ 0. Shift the spectrum by its minimum before forming Boltzmann weights.
"""
function exact_energy(lat::Lattice, Ω::Real, δ::Real; β::Real=Inf)
    b = Float64(β)
    b >= 0 || throw(ArgumentError("β must be nonnegative"))
    H = Symmetric(Hamiltonian(lat, Ω, δ))
    isinf(b) && return eigmin(H)
    iszero(b) && return tr(H) / size(H, 1)
    levels = eigvals!(H)
    w = exp.(-b .* (levels .- first(levels)))
    return dot(levels, w) / sum(w)
end
