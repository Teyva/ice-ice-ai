# Son total en fonction de ΔT en mode complet : tous les événements de fissuration sur 10 s
# (la thermique reprend après chaque salve avec le glaçon fissuré). Carré de 2 cm, eau infinie
# à 20 °C, sans défaut ni amortissement, flux exact sur un cercle de 35 mm, 150 µs par événement.
# Facteur 1 = premier événement du carré de 2 cm à ΔT = 38 K (même référence que etude_parametres.jl).
# Lancer :  julia etude_dT_complet.jl [dossier] [processus]   -> dT_complet.csv, dT_evenements.csv
using Distributed, Printf
outdir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "etude_parametres")
NPROC = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 4
mkpath(outdir)
nprocs() == 1 && addprocs(NPROC; exeflags=["--threads=1"])
const SRC = joinpath(@__DIR__, "src")
@everywhere include(joinpath($SRC, "Glacon2D.jl"))
@everywhere using .Glacon2D

@everywhere function cas(dT; L=0.02, dx=0.25e-3)
    n = round(Int, L / dx); m = n + 4
    mask = zeros(Bool, m, m); mask[3:n+2, 3:n+2] .= true
    p = Params(; scene=:eau_infinie, dx, sponge=40, damping=false, r_bubble=-1.0, L_ice=L,
        ice_mask=mask, design_size=m * dx, ring_R=0.035, water_margin=0.003, T_water=20.0,
        T_ice0=20.0 - dT, t_dyn=150e-6, nsnap=0, t_max=10.0, t_check=0.02,
        mode=:complet, max_events=40, write_outputs=false)
    t0 = time()
    r = run_simulation(p; verbose=false)
    r === nothing && return (dT, NamedTuple[], time() - t0)
    return (dT, r.events, time() - t0)
end

dTs = [30.0, 32.0, 34.0, 38.0, 42.0, 45.0, 50.0, 55.0, 60.0]
res = pmap(cas, sort(dTs; rev=true))           # les plus froids (plus d'événements) d'abord
sort!(res; by=first)
Fref = 0.0115678                                # 1er événement, carré 2 cm, ΔT = 38 K (parametres.csv)
open(joinpath(outdir, "dT_complet.csv"), "w") do io
    println(io, "dT_K,n_evenements,flux_total_J_par_m,facteur_total,flux_1er_J_par_m,facteur_1er,t_1er_s,t_dernier_s,E_rupture_totale_J_par_m,cpu_s")
    for (dT, ev, cpu) in res
        Ft = isempty(ev) ? 0.0 : sum(e.flux for e in ev)
        F1 = isempty(ev) ? 0.0 : ev[1].flux
        @printf(io, "%g,%d,%.6g,%.4f,%.6g,%.4f,%.2f,%.2f,%.6g,%.0f\n", dT, length(ev), Ft, Ft / Fref, F1, F1 / Fref,
            isempty(ev) ? Inf : ev[1].t, isempty(ev) ? Inf : ev[end].t, isempty(ev) ? 0.0 : sum(e.Efrac for e in ev), cpu)
    end
end
open(joinpath(outdir, "dT_evenements.csv"), "w") do io
    println(io, "dT_K,n,t_s,flux_J_par_m,facteur,E_rupture_J_par_m")
    for (dT, ev, _) in res, e in ev
        @printf(io, "%g,%d,%.2f,%.6g,%.4f,%.6g\n", dT, e.n, e.t, e.flux, e.flux / Fref, e.Efrac)
    end
end
print(read(joinpath(outdir, "dT_complet.csv"), String))
