# Influence de quelques paramètres sur la force du son (scène eau infinie, sans défaut,
# sans amortissement, premier événement de fissuration seulement).
# Le son est le flux acoustique exact ∮∫ p (v·n) dt dl à travers un cercle de micros fixe
# (rayon 35 mm, 150 µs après l'amorçage). Comme sa valeur absolue n'a pas de sens en 2D,
# tout est exprimé en facteur du son produit par un carré de 2 cm × 2 cm à ΔT = 38 K
# (glace à -18 °C, eau à 20 °C). Le carré de 1 cm, trop proche de la largeur de fissure
# du modèle (1 mm), variait de ±20 % ; celui de 2 cm varie de ±5 %.
#
# Balayages :
#   dT     : écart de température eau - cœur de la glace (eau à 20 °C, glace de 20 - ΔT °C), carré 2 cm
#   aspect : rapport longueur / hauteur d'un rectangle de surface 4 cm², ΔT = 38 K
#   taille : côté d'un carré, ΔT = 38 K
#
# Amorçage détecté toutes les 0,02 s (t_check) : moins de bruit lié à l'instant de détection.
# Lancer :  julia etude_parametres.jl [dossier] [processus]   (défaut resultats/etude_parametres, 4)
# Écrit parametres.csv ; les cas déjà calculés sont repris tels quels.
using Distributed, Printf
outdir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "etude_parametres")
NPROC = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 4
mkpath(outdir)
nprocs() == 1 && addprocs(NPROC; exeflags=["--threads=1"])
const SRC = joinpath(@__DIR__, "src")
@everywhere include(joinpath($SRC, "Glacon2D.jl"))
@everywhere using .Glacon2D

@everywhere function cas(job)
    (balayage, valeur, Lx, Lz, dT) = job
    dx = 0.25e-3
    nx = round(Int, Lx / dx); nz = round(Int, Lz / dx)
    m = max(nx, nz) + 4
    mask = zeros(Bool, m, m)
    i0 = (m - nx) ÷ 2; j0 = (m - nz) ÷ 2
    mask[i0+1:i0+nx, j0+1:j0+nz] .= true
    p = Params(; scene=:eau_infinie, dx, sponge=40, damping=false, r_bubble=-1.0,
        L_ice=max(Lx, Lz), ice_mask=mask, design_size=m * dx, ring_R=0.035, water_margin=0.003,
        T_water=20.0, T_ice0=20.0 - dT, t_dyn=150e-6, nsnap=0, t_max=12.0, t_check=0.02, write_outputs=false)
    t0 = time()
    r = run_simulation(p; verbose=false)
    r === nothing && return (job, 0.0, 0.0, Inf, 0.0, time() - t0)
    return (job, r.ring_F, r.ring_E, r.events[1].t, r.events[1].Efrac, time() - t0)
end

jobs = Any[]
const LREF = 0.02            # côté du carré de référence [m]
push!(jobs, ("reference", LREF * 100, LREF, LREF, 38.0))
for dT in (20.0, 25.0, 28.0, 30.0, 32.0, 34.0, 38.0, 42.0, 45.0, 50.0, 55.0, 60.0)
    push!(jobs, ("dT", dT, LREF, LREF, dT))
end
for a in (1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0)
    push!(jobs, ("aspect", a, LREF * sqrt(a), LREF / sqrt(a), 38.0))
end
for L in (0.005, 0.0065, 0.008, 0.01, 0.0125, 0.015, 0.0175, 0.02, 0.025, 0.03, 0.035, 0.04)
    push!(jobs, ("taille", L * 100, L, L, 38.0))
end

csv = joinpath(outdir, "parametres.csv")
done = Dict{Tuple{String,Float64},Vector{SubString{String}}}()
if isfile(csv)
    for l in collect(eachline(csv))[2:end]
        f = split(l, ","); done[(String(f[1]), parse(Float64, f[2]))] = f
    end
end
todo = filter(j -> !haskey(done, (j[1], j[2])), jobs)
@printf("%d cas à calculer (%d déjà faits)\n", length(todo), length(jobs) - length(todo))
res = pmap(cas, todo)
rows = Dict(k => v for (k, v) in done)
for (job, F, E, t, Ef, cpu) in res
    rows[(job[1], job[2])] = split(@sprintf("%s,%g,%g,%g,%g,%.6g,%.6g,%.3f,%.6g,%.0f", job[1], job[2], job[3], job[4], job[5], F, E, t, Ef, cpu), ",")
end
Fref = parse(Float64, rows[("reference", LREF * 100)][6])
open(csv, "w") do io
    println(io, "balayage,valeur,Lx_m,Lz_m,dT_K,flux_J_par_m,p2_rhoc_J_par_m,t_amorcage_s,E_rupture_J_par_m,cpu_s,facteur")
    for j in jobs
        f = rows[(j[1], j[2])]
        println(io, join(f[1:10], ","), ",", @sprintf("%.4f", parse(Float64, f[6]) / Fref))
    end
end
for j in jobs
    f = rows[(j[1], j[2])]
    @printf("%-9s %6s : facteur %7.3f   amorçage %s s\n", j[1], f[2], parse(Float64, f[6]) / Fref, f[8])
end
