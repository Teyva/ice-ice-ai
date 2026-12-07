# Optimisation de la forme du glaçon pour maximiser le son (scène eau infinie).
#
# Lancer :  julia optim_forme.jl [dossier] [générations] [population] [processus]
#   défauts : resultats/optim_forme, 30 générations, population 32, 4 processus
#
# Réglages (voir README) :
#  - eau infinie à 20 °C, glace à -18 °C, aucun amortissement, aucun défaut (pas de bulle) ;
#  - zone de conception carrée de 40 mm, découpée en 20 × 20 cases de 2 mm : chaque case
#    est de la glace ou de l'eau (booléen) ;
#  - symétrie d'ordre 4 imposée (symétries du carré) : 55 booléens indépendants ;
#  - volume de glace fixé à 784 mm² (celui d'un carré de 28 mm), à ±8 mm² près ;
#  - glace d'un seul tenant, sans poche d'eau enfermée ;
#  - la forme est lissée avant le calcul (flou gaussien de 1 mm puis seuil) : coins
#    arrondis, détails plus petits que ~2 mm supprimés ;
#  - critère : énergie acoustique qui traverse un cercle de micros de rayon 30 mm,
#    flux exact ∮∫ p (v·n) dt dl (CRIT = :flux ; :p2 pour l'approximation p²/(ρc) de la 1re optimisation), intégrée pendant 120 µs après l'amorçage de la première fissure.
#    Une fissure qui arrive plus tard ne compte pas : on récompense des fissures
#    rapprochées dans le temps.
#  - algorithme génétique : élitisme, tournoi, croisement uniforme, mutation à volume
#    constant (cases déplacées sur le contour), réparation (volume, connexité), quelques
#    formes aléatoires injectées à chaque génération ; chaque forme n'est calculée qu'une fois
#    et un enfant déjà vu est muté à nouveau.
#
# Sorties : historique.csv, evaluations.csv, gen_XXX.bin (meilleure forme et sa fissure),
# meilleure_forme.txt, et ce qu'utilise gif_optim.jl.
using Distributed, Printf, Random

outdir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "optim_forme")
NGEN = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 30
NPOP = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 32
NPROC = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 4
mkpath(outdir)
NIMM = max(1, NPOP ÷ 10)      # immigrants aléatoires par génération

nprocs() == 1 && addprocs(NPROC; exeflags=["--threads=1"])

const SRC = joinpath(@__DIR__, "src")
@everywhere include(joinpath($SRC, "Glacon2D.jl"))
@everywhere include(joinpath($SRC, "Forme.jl"))
@everywhere using .Glacon2D, .Forme

# critère : :flux = ∮∫ p (v·n) dt dl (exact, défaut) ; :p2 = ∮∫ p²/(ρc) dt dl (onde plane, 1re optimisation)
@everywhere const CRIT = :flux

@everywhere function evaluate(genes::BitVector; dx=0.5e-3)
    mask = Forme.sim_mask(Forme.full_grid(genes), dx)
    p = Params(; scene=:eau_infinie, dx, sponge=20, damping=false, r_bubble=-1.0,
        ice_mask=mask, design_size=Forme.ZONE, ring_R=0.03, water_margin=0.003,
        t_dyn=120e-6, nsnap=0, t_max=4.0, write_outputs=false)
    t0 = time()
    r = run_simulation(p; verbose=false)
    area = count(mask) * dx^2
    if r === nothing
        return (; E=0.0, t_init=Inf, Efrac=0.0, area, cpu=time() - t0, d=zeros(Float32, size(mask)), mask)
    end
    n = r.g.nx; m = size(mask, 1); o = n ÷ 2 - m ÷ 2
    d = Float32.(r.d[o+1:o+m, o+1:o+m])
    return (; E=(CRIT == :flux ? r.ring_F : r.ring_E), t_init=r.events[1].t, Efrac=r.events[1].Efrac, area, cpu=time() - t0, d, mask)
end

rng = MersenneTwister(2026)
cache = Dict{BitVector,Any}()

function eval_pop!(pop)
    todo = unique(filter(g -> !haskey(cache, g), pop))
    res = pmap(evaluate, todo)
    for (g, r) in zip(todo, res)
        cache[g] = r
    end
    return [cache[g].E for g in pop]
end

# ---- population initiale : formes simples + formes aléatoires --------------
init = BitVector[]
for name in Forme.SEEDS
    push!(init, Forme.repair(Forme.seed_genes(name), rng))
end
while length(init) < NPOP
    g = Forme.repair(length(init) % 2 == 0 ? Forme.random_genes(rng) : Forme.random_rough(rng), rng)
    g in init || push!(init, g)
end
pop = init

hist = open(joinpath(outdir, "historique.csv"), "w")
println(hist, "generation,meilleure_E_J_par_m,moyenne_E,mediane_E,pire_E,t_amorcage_meilleur_s,E_rupture_meilleur,aire_meilleur_mm2,evaluations_cumulees,genes_meilleur")
evlog = open(joinpath(outdir, "evaluations.csv"), "w")
println(evlog, "generation,E_J_par_m,t_amorcage_s,E_rupture_J_par_m,aire_mm2,cpu_s,genes")
seen = Set{BitVector}()
seen_before = Set{BitVector}()

E_square = Ref(0.0)
t_start = time()
for gen in 0:NGEN
    global pop
    fit = eval_pop!(pop)
    gen == 0 && (E_square[] = fit[1])
    for g in unique(pop)
        g in seen && continue
        push!(seen, g)
        r = cache[g]
        @printf(evlog, "%d,%.6g,%.3f,%.6g,%.2f,%.1f,%s\n", gen, r.E, r.t_init, r.Efrac, r.area * 1e6, r.cpu, Forme.genes_str(g))
    end
    flush(evlog)
    ord = sortperm(fit; rev=true)
    best = pop[ord[1]]
    rb = cache[best]
    sf = sort(fit)
    @printf(hist, "%d,%.6g,%.6g,%.6g,%.6g,%.3f,%.6g,%.2f,%d,%s\n", gen, fit[ord[1]], sum(fit) / length(fit),
        sf[cld(length(sf), 2)], sf[1], rb.t_init, rb.Efrac, rb.area * 1e6, length(cache), Forme.genes_str(best))
    flush(hist)
    open(io -> (write(io, Float32.(rb.mask)); write(io, rb.d)), joinpath(outdir, @sprintf("gen_%03d.bin", gen)), "w")
    # meilleure forme nouvelle de la génération (pour voir ce que l'algorithme explore)
    newg = [g for g in unique(pop) if !(g in seen_before)]
    if !isempty(newg)
        rn = cache[newg[argmax([cache[g].E for g in newg])]]
        open(io -> (write(io, Float32.(rn.mask)); write(io, rn.d); write(io, Float32(rn.E))),
            joinpath(outdir, @sprintf("nouv_%03d.bin", gen)), "w")
    end
    union!(seen_before, pop)
    @printf("Génération %2d : meilleure E = %.4g J/m (x%.2f vs carré), moyenne %.4g, amorçage %.1f s, %d formes calculées, %.0f s écoulées\n",
        gen, fit[ord[1]], fit[ord[1]] / E_square[], sum(fit) / length(fit), rb.t_init, length(cache), time() - t_start)
    flush(stdout)
    gen == NGEN && break

    # ---- génération suivante -------------------------------------------------
    nelite = max(2, NPOP ÷ 8)
    newpop = [pop[ord[k]] for k in 1:nelite]
    tourn() = (c = rand(rng, 1:NPOP, 3); pop[c[argmax(fit[c])]])
    while length(newpop) < NPOP
        a, b = tourn(), tourn()
        child = rand(rng) < 0.8 ? Forme.crossover(a, b, rng) : copy(a)
        child = Forme.mutate(child, rng)
        child = Forme.repair(child, rng)
        # on évite les doublons dans la population : nouvelle mutation si besoin
        tries = 0
        while (child in newpop || haskey(cache, child)) && tries < 20
            child = Forme.repair(Forme.mutate(child, rng; rate=2.0 + tries / 4), rng)
            tries += 1
        end
        push!(newpop, child)
    end
    # immigrants : quelques formes aléatoires neuves à chaque génération (diversité)
    for k in 0:NIMM-1
        g = Forme.repair(rand(rng) < 0.5 ? Forme.random_genes(rng) : Forme.random_rough(rng), rng)
        haskey(cache, g) || (newpop[end-k] = g)
    end
    pop = newpop
end
close(hist); close(evlog)

# ---- meilleure forme ---------------------------------------------------------
bestg, bestr = first(sort(collect(cache); by=kv -> -kv[2].E))
open(joinpath(outdir, "meilleure_forme.txt"), "w") do io
    println(io, "# Meilleure forme trouvée (zone 40 mm, cases de 2 mm ; # = glace, . = eau), avant lissage")
    @printf(io, "# E = %.5g J/m  (carré de 28 mm : %.5g J/m, soit x%.2f)\n", bestr.E, E_square[], bestr.E / E_square[])
    @printf(io, "# amorçage à %.1f s, énergie de rupture %.4g J/m, aire après lissage %.0f mm²\n", bestr.t_init, bestr.Efrac, bestr.area * 1e6)
    println(io, "genes=", Forme.genes_str(bestg))
    F = Forme.full_grid(bestg)
    for j in size(F, 2):-1:1
        println(io, join(F[i, j] ? '#' : '.' for i in 1:size(F, 1)))
    end
end
println("Terminé : ", abspath(outdir))
