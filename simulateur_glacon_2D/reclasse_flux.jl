# Reclassement des meilleures formes de l'optimisation avec le flux acoustique exact
# ∮∫ p (v·n) dt dl sur le cercle de micros, au lieu de ∮∫ p²/(ρc) dt dl.
# Lancer :  julia reclasse_flux.jl [dossier] [nombre de formes]   (défauts resultats/optim_forme, 30)
# Écrit reclassement_flux.csv dans le dossier.
using Distributed, Printf
dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "optim_forme")
NTOP = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 30
nprocs() == 1 && addprocs(4; exeflags=["--threads=1"])
const SRC = joinpath(@__DIR__, "src")
@everywhere include(joinpath($SRC, "Glacon2D.jl"))
@everywhere include(joinpath($SRC, "Forme.jl"))
@everywhere using .Glacon2D, .Forme

@everywhere function evalflux(genes::BitVector; dx=0.5e-3)
    mask = Forme.sim_mask(Forme.full_grid(genes), dx)
    p = Params(; scene=:eau_infinie, dx, sponge=20, damping=false, r_bubble=-1.0,
        ice_mask=mask, design_size=Forme.ZONE, ring_R=0.03, water_margin=0.003,
        t_dyn=120e-6, nsnap=0, t_max=4.0, write_outputs=false)
    r = run_simulation(p; verbose=false)
    r === nothing && return (0.0, 0.0, Inf)
    return (r.ring_E, r.ring_F, r.events[1].t)
end

L = [split(l, ",") for l in eachline(joinpath(dir, "evaluations.csv"))][2:end]
sq = L[1]                                            # 1re forme évaluée = carré de 28 mm
top = sort(L[2:end]; by=r -> -parse(Float64, r[2]))
sel = [sq]; seen = Set([sq[7]])
for r in top
    length(sel) > NTOP && break
    r[7] in seen && continue
    push!(sel, r); push!(seen, r[7])
end
res = pmap(r -> evalflux(BitVector(c == '1' for c in r[7])), sel)
Esq, Fsq = res[1][1], res[1][2]
ord = sortperm([x[2] for x in res]; rev=true)
open(joinpath(dir, "reclassement_flux.csv"), "w") do io
    println(io, "rang_flux,rang_p2,flux_J_par_m,gain_flux_vs_carre,p2_rhoc_J_par_m,gain_p2_vs_carre,t_amorcage_s,genes")
    for (rk, k) in enumerate(ord)
        E, F, t = res[k]
        @printf(io, "%d,%d,%.6g,%.3f,%.6g,%.3f,%.2f,%s\n", rk, k - 1, F, F / Fsq, E, E / Esq, t, sel[k][7])
    end
end
@printf("carré : flux %.4g J/m, p²/ρc %.4g J/m (rapport %.2f)\n", Fsq, Esq, Fsq / Esq)
for (rk, k) in enumerate(ord[1:min(10, end)])
    E, F, t = res[k]
    @printf("%2d. flux x%.2f  (p²/ρc x%.2f, ancien rang %d, fissure %.1f s)\n", rk, F / Fsq, E / Esq, k - 1, t)
end
