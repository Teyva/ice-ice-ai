# Glaçon « sphérique » : en 2D, un disque. Comparé au carré de même surface et à l'octogone optimisé.
# Eau infinie à 20 °C, glace à -18 °C, sans défaut ni amortissement, maille 0,25 mm, flux exact.
# Lancer :  julia disque.jl [dossier]   (défaut resultats/disque)
using Distributed, Printf
outdir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "disque")
mkpath(outdir)
nprocs() == 1 && addprocs(4; exeflags=["--threads=1"])
const SRC = joinpath(@__DIR__, "src")
@everywhere include(joinpath($SRC, "Glacon2D.jl"))
@everywhere using .Glacon2D

@everywhere function disque(job)
    (nom, aire, mode, outdir) = job
    dx = 0.25e-3
    r = sqrt(aire / pi); n = 2ceil(Int, r / dx) + 6; c = (n + 1) / 2
    mask = [hypot(i - c, j - c) * dx <= r for i in 1:n, j in 1:n]
    full = mode == :simple && aire > 5e-4               # sorties complètes (GIF) pour le grand disque
    p = Params(; scene=:eau_infinie, dx, sponge=40, damping=false, r_bubble=-1.0, L_ice=2r,
        ice_mask=mask, design_size=n * dx, ring_R=0.035, water_margin=0.003, T_water=20.0, T_ice0=-18.0,
        t_dyn=150e-6, t_max=10.0, t_check=0.02, mode, max_events=40,
        nsnap=full ? 120 : 0, write_outputs=full)
    res = run_simulation(p; outdir=joinpath(outdir, nom), verbose=false)
    return (nom, aire, mode, count(mask) * dx^2, res === nothing ? NamedTuple[] : res.events)
end

jobs = [("disque_400_complet", 4e-4, :complet, outdir), ("disque_781_complet", 7.81e-4, :complet, outdir),
        ("disque_781", 7.81e-4, :simple, outdir), ("disque_400", 4e-4, :simple, outdir)]
res = pmap(disque, jobs)
open(joinpath(outdir, "disque.csv"), "w") do io
    println(io, "cas,aire_mm2,mode,n_evenements,flux_1er_J_par_m,flux_total_J_par_m,t_1er_s,t_dernier_s,evenements(t:flux)")
    for (nom, aire, mode, a, ev) in res
        isempty(ev) && (println(io, nom, ",", a * 1e6, ",", mode, ",0,0,0,Inf,Inf,"); continue)
        @printf(io, "%s,%.0f,%s,%d,%.5g,%.5g,%.2f,%.2f,%s\n", nom, a * 1e6, mode, length(ev), ev[1].flux,
            sum(e.flux for e in ev), ev[1].t, ev[end].t, join([@sprintf("%.2f:%.4g", e.t, e.flux) for e in ev], " "))
    end
end
print(read(joinpath(outdir, "disque.csv"), String))
