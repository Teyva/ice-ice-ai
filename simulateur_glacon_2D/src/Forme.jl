# Paramétrisation de la forme du glaçon pour l'optimisation : grille de booléens
# glace/eau, symétrie d'ordre 4, contraintes (volume, connexité) et lissage.
module Forme

using Random

const ZONE = 0.04            # côté de la zone de conception [m]
const NC = 20                # cases par côté (cases de 2 mm)
const CELL = ZONE / NC
const H = NC ÷ 2             # demi-grille (quadrant 10 × 10)
const TARGET = 196           # volume visé en cases (carré de 28 mm = 14 × 14 cases)
const TOL = 2                # tolérance en cases (±8 mm²)
const BLUR = 1.0e-3          # écart-type du lissage [m]

# gènes : cases (i, j) du quadrant avec 1 ≤ i ≤ j ≤ H ; i, j = H est la case du centre
const GIDX = [(i, j) for j in 1:H for i in 1:j]
const NG = length(GIDX)      # 55
const GPOS = Dict(g => k for (k, g) in enumerate(GIDX))
weight(k) = GIDX[k][1] == GIDX[k][2] ? 4 : 8

"""Indice dans le quadrant (1 = bord de la zone, H = centre) d'une case de la grille complète."""
qi(i) = i <= H ? i : NC + 1 - i

gene_of(i, j) = (a = qi(i); b = qi(j); GPOS[(min(a, b), max(a, b))])

function full_grid(g::BitVector)
    F = falses(NC, NC)
    for j in 1:NC, i in 1:NC
        F[i, j] = g[gene_of(i, j)]
    end
    return F
end

"""Gènes à partir d'une grille complète (symétrisée : une case est de la glace si
la majorité de ses images par symétrie le sont)."""
function genes_of(F::AbstractMatrix{Bool})
    s = zeros(Int, NG); n = zeros(Int, NG)
    for j in 1:NC, i in 1:NC
        k = gene_of(i, j)
        s[k] += F[i, j]; n[k] += 1
    end
    return BitVector(2s .>= n)
end

area(g::BitVector) = sum(weight(k) for k in 1:NG if g[k]; init=0)

genes_str(g) = join(Int.(g))

const NB4 = ((1, 0), (-1, 0), (0, 1), (0, -1))

"""Composantes connexes (4-voisinage) des cases à `val` dans F."""
function components(F, val)
    lab = zeros(Int, size(F)); n = 0
    for I in CartesianIndices(F)
        (F[I] == val && lab[I] == 0) || continue
        n += 1; stack = [I]; lab[I] = n
        while !isempty(stack)
            J = pop!(stack)
            for (di, dj) in NB4
                K = CartesianIndex(J[1] + di, J[2] + dj)
                checkbounds(Bool, F, K) || continue
                (F[K] == val && lab[K] == 0) || continue
                lab[K] = n; push!(stack, K)
            end
        end
    end
    return lab, n
end

"""Garde la plus grande composante de glace et bouche les poches d'eau enfermées."""
function clean(F::AbstractMatrix{Bool})
    F = copy(F)
    lab, n = components(F, true)
    if n > 1
        sz = [count(==(c), lab) for c in 1:n]
        keep = argmax(sz)
        F .= lab .== keep
    end
    lab, n = components(F, false)
    for c in 1:n
        cells = findall(==(c), lab)
        touches = any(I -> I[1] in (1, size(F, 1)) || I[2] in (1, size(F, 2)), cells)
        touches || (F[cells] .= true)
    end
    return F
end

boundary_ice(F) = [I for I in CartesianIndices(F) if F[I] &&
                   any(((di, dj),) -> !checkbounds(Bool, F, I[1] + di, I[2] + dj) || !F[I[1]+di, I[2]+dj], NB4)]
boundary_water(F) = [I for I in CartesianIndices(F) if !F[I] &&
                     any(((di, dj),) -> checkbounds(Bool, F, I[1] + di, I[2] + dj) && F[I[1]+di, I[2]+dj], NB4)]

"""Réparation : une seule pièce, pas de poche enfermée, volume = TARGET ± TOL."""
function repair(g::BitVector, rng)
    g = copy(g)
    any(g) || (g[GPOS[(H, H)]] = true)
    for _ in 1:200
        g = genes_of(clean(full_grid(g)))
        any(g) || (g[GPOS[(H, H)]] = true)
        a = area(g)
        abs(a - TARGET) <= TOL && return g
        F = full_grid(g)
        nice(I) = count(((di, dj),) -> checkbounds(Bool, F, I[1] + di, I[2] + dj) && F[I[1]+di, I[2]+dj], NB4)
        # on choisit la case qui lisse le contour : on retire la plus exposée, on ajoute la plus entourée
        if a > TARGET
            cells = boundary_ice(F); sc = [-nice(I) for I in cells]
        else
            cells = boundary_water(F); sc = [nice(I) for I in cells]
        end
        top = cells[sc .>= maximum(sc) - (rand(rng) < 0.5 ? 1 : 0)]
        cand = unique(gene_of(I[1], I[2]) for I in top)
        better = filter(k -> abs(a + (g[k] ? -1 : 1) * weight(k) - TARGET) < abs(a - TARGET), cand)
        isempty(better) || (cand = better)
        k = rand(rng, cand)
        g[k] = !g[k]
    end
    return g
end

# ---- opérateurs génétiques ----------------------------------------------------
crossover(a, b, rng) = BitVector(ifelse.(rand(rng, NG) .< 0.5, a, b))

"""Mutation à volume constant : on déplace n cases de glace du contour vers des cases
d'eau du contour (même poids de symétrie), souvent juste à côté (la forme « coule »),
parfois n'importe où sur le contour."""
function mutate(g::BitVector, rng; rate=1.5)
    g = copy(g)
    nmove = max(1, round(Int, rate * (0.5 + 1.5rand(rng))))
    for _ in 1:nmove
        F = full_grid(g)
        ice = unique(gene_of(I[1], I[2]) for I in boundary_ice(F))
        wat = unique(gene_of(I[1], I[2]) for I in boundary_water(F))
        (isempty(ice) || isempty(wat)) && break
        k = rand(rng, ice)
        same = filter(q -> weight(q) == weight(k), wat)
        isempty(same) && continue
        if rand(rng) < 0.6
            # voisin du gène retiré dans le quadrant
            (i, j) = GIDX[k]
            near = filter(q -> abs(GIDX[q][1] - i) + abs(GIDX[q][2] - j) <= 2, same)
            isempty(near) || (same = near)
        end
        q = rand(rng, same)
        g[k] = false; g[q] = true
    end
    return g
end

"""Forme aléatoire « déchiquetée » : cases tirées au hasard puis réparées."""
random_rough(rng) = BitVector(rand(rng, NG) .< 0.3 + 0.4rand(rng))

# ---- formes de départ ----------------------------------------------------------
const SEEDS = (:carre, :disque, :losange, :croix, :etoile, :anneau_carre_creux, :carre_entailles, :octogone)

function shape_grid(f)
    F = falses(NC, NC)
    for j in 1:NC, i in 1:NC
        x = (i - 0.5) - NC / 2; z = (j - 0.5) - NC / 2      # en cases, centre de la zone en 0
        F[i, j] = f(x, z)
    end
    return F
end

function seed_f(name, x, z, r)
    # r : taille caractéristique (demi-côté ou rayon) en cases
    name == :carre && return max(abs(x), abs(z)) < r
    name == :disque && return hypot(x, z) < r
    name == :losange && return abs(x) + abs(z) < r
    name == :croix && return (abs(x) < r / 2.5 && abs(z) < 10) || (abs(z) < r / 2.5 && abs(x) < 10)
    name == :etoile && return hypot(x, z) < r * (0.7 + 0.3 * cos(4 * atan(z, x)))
    name == :anneau_carre_creux && return max(abs(x), abs(z)) < r && max(abs(x), abs(z)) > r - 3  # trou bouché par clean
    name == :carre_entailles && return max(abs(x), abs(z)) < r && !(min(abs(x), abs(z)) < 1.5 && max(abs(x), abs(z)) > r - 3)
    return max(abs(x), abs(z)) < r && abs(x) + abs(z) < 1.45r                # octogone
end

"""Forme simple mise à l'échelle pour approcher le volume visé."""
function seed_genes(name)
    best = nothing; bd = typemax(Int)
    for r in 2:0.1:10
        g = genes_of(clean(shape_grid((x, z) -> seed_f(name, x, z, r))))
        d = abs(area(g) - TARGET)
        d < bd && (bd = d; best = g)
    end
    return best
end

function random_genes(rng)
    # bruit lissé puis seuillé : formes en « taches » plutôt qu'en damier
    N = randn(rng, NC, NC)
    amp = 1 + 3rand(rng)
    S = similar(N)
    for j in 1:NC, i in 1:NC
        s = 0.0; w = 0.0
        for b in max(1, j - 3):min(NC, j + 3), a in max(1, i - 3):min(NC, i + 3)
            ww = exp(-((a - i)^2 + (b - j)^2) / 4)
            s += ww * N[a, b]; w += ww
        end
        r = hypot(i - 0.5 - NC / 2, j - 0.5 - NC / 2)
        S[i, j] = amp * s / w - 0.05 * (r - 7)
    end
    return genes_of(S .> 0)
end

# ---- masque de simulation (lissé) ----------------------------------------------
"""Masque glace/eau à la résolution dx : grille de cases agrandie, flou gaussien
de BLUR, seuil 0,5, puis une seule pièce sans poche enfermée."""
function sim_mask(F::AbstractMatrix{Bool}, dx)
    k = round(Int, CELL / dx)
    m = NC * k
    A = Float64[F[cld(i, k), cld(j, k)] for i in 1:m, j in 1:m]
    σ = BLUR / dx
    r = ceil(Int, 3σ)
    w = [exp(-t^2 / (2σ^2)) for t in -r:r]; w ./= sum(w)
    B = zeros(m, m); C = zeros(m, m)
    for j in 1:m, i in 1:m, (t, wt) in zip(-r:r, w)
        ii = i + t
        1 <= ii <= m && (B[i, j] += wt * A[ii, j])
    end
    for j in 1:m, i in 1:m, (t, wt) in zip(-r:r, w)
        jj = j + t
        1 <= jj <= m && (C[i, j] += wt * B[i, jj])
    end
    return Matrix{Bool}(clean(C .> 0.5))
end

end # module
