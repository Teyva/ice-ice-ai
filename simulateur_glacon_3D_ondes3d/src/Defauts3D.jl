# Défauts aléatoires 3D : petites fissures en disque (« penny cracks ») d'orientation
# aléatoire et bulles, placées surtout au cœur (profil :coeur) ou près de la surface (:surface).
module Defauts3D
using Random
export DefautParams3D, generate3d

Base.@kwdef struct DefautParams3D
    profil::Symbol = :coeur
    n_fissures::Int = 30
    rayon::Tuple{Float64,Float64} = (0.5e-3, 2.0e-3)
    lambda::Float64 = 3e-3              # longueur de décroissance du poids
    n_bulles::Int = 4
    r_bulle::Tuple{Float64,Float64} = (0.25e-3, 0.6e-3)
    graine::Int = 1
end

"""`ice` : masque Bool 3D de la boîte de glace ; retourne (masque des défauts, liste des centres)."""
function generate3d(ice::AbstractArray{Bool,3}, dx, dp::DefautParams3D)
    rng = MersenneTwister(dp.graine)
    n1, n2, n3 = size(ice)
    # distance à la surface (transformée de distance par balayages successifs, voisinage 6)
    D = fill(Inf, size(ice))
    for I in CartesianIndices(ice)
        ice[I] || (D[I] = 0.0)
    end
    for _ in 1:2, I in Iterators.flatten((CartesianIndices(ice), reverse(CartesianIndices(ice))))
        ice[I] || continue
        for o in (CartesianIndex(1,0,0), CartesianIndex(-1,0,0), CartesianIndex(0,1,0), CartesianIndex(0,-1,0), CartesianIndex(0,0,1), CartesianIndex(0,0,-1))
            J = I + o
            checkbounds(Bool, D, J) && (D[I] = min(D[I], D[J] + dx))
        end
    end
    cells = findall(ice)
    dmax = maximum(D[cells])
    w = [dp.profil == :coeur ? exp(-(dmax - D[I]) / dp.lambda) : exp(-D[I] / dp.lambda) for I in cells]
    cw = cumsum(w); cw ./= cw[end]
    pick() = cells[searchsortedfirst(cw, rand(rng))]
    mask = falses(size(ice))
    centres = Tuple{Symbol,NTuple{3,Float64},Float64}[]
    for _ in 1:dp.n_fissures
        C = pick()
        r = dp.rayon[1] + rand(rng) * (dp.rayon[2] - dp.rayon[1])
        nv = randn(rng, 3); nv ./= sqrt(sum(abs2, nv))
        push!(centres, (:fissure, (C[1] * dx, C[2] * dx, C[3] * dx), r))
        m = ceil(Int, r / dx) + 1
        for k in -m:m, j in -m:m, i in -m:m
            J = C + CartesianIndex(i, j, k)
            checkbounds(Bool, ice, J) && ice[J] || continue
            x = (i * dx, j * dx, k * dx)
            h = x[1] * nv[1] + x[2] * nv[2] + x[3] * nv[3]
            ρ2 = sum(abs2, x) - h^2
            (abs(h) <= 0.5dx && ρ2 <= r^2) && (mask[J] = true)
        end
    end
    for _ in 1:dp.n_bulles
        C = pick()
        r = dp.r_bulle[1] + rand(rng) * (dp.r_bulle[2] - dp.r_bulle[1])
        push!(centres, (:bulle, (C[1] * dx, C[2] * dx, C[3] * dx), r))
        m = ceil(Int, r / dx) + 1
        for k in -m:m, j in -m:m, i in -m:m
            J = C + CartesianIndex(i, j, k)
            checkbounds(Bool, ice, J) && ice[J] || continue
            (i^2 + j^2 + k^2) * dx^2 <= r^2 && (mask[J] = true)
        end
    end
    return Array{Bool,3}(mask), centres
end
end
