# Défauts aléatoires de la glace : micro-fissures (segments déjà rompus, d = 1) et petites
# bulles, avec une densité qui décroît depuis la surface.
#
# Image physique (glaçon resté longtemps au congélateur) : la surface s'abîme avec le temps
# (sublimation, givre, cycles de dégivrage, chocs) -> micro-fissures surtout près de la surface.
# Option `bulles_coeur` : la congélation lente depuis l'extérieur repousse l'air dissous vers
# le centre -> bulles groupées au cœur (le « cœur opaque » d'un glaçon de congélateur).
#
# Le modèle de rupture est régularisé sur l_pf = 1 mm : un défaut bien plus petit que l_pf
# compte peu. Les longueurs par défaut (0,5 à 2 mm) sont donc de l'ordre de l_pf.
module Defauts

using Random

Base.@kwdef struct DefautParams
    profil::Symbol = :surface           # :surface (densité max en surface) ou :coeur (densité max au centre)
    densite_surface::Float64 = 10.0     # défauts par cm² au niveau de la surface (fixe aussi le nombre en :coeur)
    lambda_coeur::Float64 = 3e-3        # :coeur : décroissance de la densité depuis le point le plus profond [m]
    lambda::Float64 = 2e-3              # longueur de décroissance de la densité depuis la surface [m]
    longueur::Tuple{Float64,Float64} = (0.5e-3, 2e-3)   # longueur des micro-fissures [m]
    bulles_coeur::Int = 0               # nombre de bulles au cœur (0 = aucune)
    r_bulle::Tuple{Float64,Float64} = (0.25e-3, 0.6e-3)
    graine::Int = 1
end

"""Distance de chaque maille de glace à la surface (à l'eau la plus proche) [m]."""
function depth_map(ice::AbstractMatrix{Bool}, dx)
    nx, nz = size(ice)
    surf = [I for I in CartesianIndices(ice) if ice[I] &&
            any(((a, b),) -> !checkbounds(Bool, ice, I[1] + a, I[2] + b) || !ice[I[1]+a, I[2]+b],
                ((1, 0), (-1, 0), (0, 1), (0, -1)))]
    D = fill(Inf, nx, nz)
    for I in CartesianIndices(ice)
        ice[I] || continue
        D[I] = minimum(hypot(I[1] - S[1], I[2] - S[2]) for S in surf) * dx + dx / 2
    end
    return D
end

"""Masque des mailles pré-endommagées (même taille que `ice`)."""
function generate(ice::AbstractMatrix{Bool}, dx, dp::DefautParams=DefautParams())
    rng = MersenneTwister(dp.graine)
    D = depth_map(ice, dx)
    cells = findall(ice)
    w = [exp(-D[I] / dp.lambda) for I in cells]
    nexp = dp.densite_surface * 1e4 * sum(w) * dx^2        # nombre moyen de défauts (même nombre pour les deux profils)
    if dp.profil == :coeur
        dmax = maximum(D[I] for I in cells)
        w = [exp(-(dmax - D[I]) / dp.lambda_coeur) for I in cells]
    end
    n = nexp < 30 ? poisson(rng, nexp) : round(Int, nexp + sqrt(nexp) * randn(rng))
    cw = cumsum(w) ./ sum(w)
    M = falses(size(ice))
    centres = Tuple{Float64,Float64,Float64,Float64}[]
    for _ in 1:n
        I = cells[searchsortedfirst(cw, rand(rng))]
        x = I[1] - 0.5 + rand(rng) - 0.5; z = I[2] - 0.5 + rand(rng) - 0.5   # en mailles
        L = (dp.longueur[1] + rand(rng) * (dp.longueur[2] - dp.longueur[1])) / dx
        θ = π * rand(rng)
        push!(centres, (x * dx, z * dx, L * dx, θ))
        ns = max(2, ceil(Int, 2L))
        for s in 0:ns
            t = s / ns - 0.5
            i = floor(Int, x + t * L * cos(θ)) + 1; j = floor(Int, z + t * L * sin(θ)) + 1
            checkbounds(Bool, ice, i, j) && ice[i, j] && (M[i, j] = true)
        end
    end
    # bulles au cœur : tirées dans le quart le plus profond
    if dp.bulles_coeur > 0
        dmax = maximum(D[I] for I in cells)
        core = [I for I in cells if D[I] > 0.75dmax]
        for _ in 1:dp.bulles_coeur
            C = rand(rng, core); r = (dp.r_bulle[1] + rand(rng) * (dp.r_bulle[2] - dp.r_bulle[1])) / dx
            for I in cells
                hypot(I[1] - C[1], I[2] - C[2]) <= r && (M[I] = true)
            end
        end
    end
    return M, centres
end

function poisson(rng, λ)
    L = exp(-λ); k = 0; p = 1.0
    while true
        p *= rand(rng); p <= L && return k; k += 1
    end
end

end # module
