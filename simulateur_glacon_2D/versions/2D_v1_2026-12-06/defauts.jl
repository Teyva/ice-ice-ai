# Effet de défauts aléatoires (surtout près de la surface) sur le son : carré, octogone, disque.
# Pour chaque forme, plusieurs tirages de défauts (graines 1..N) ; premier événement de
# fissuration, flux exact sur un cercle de 35 mm pendant 150 µs. Eau infinie à 20 °C, glace
# à -18 °C, sans amortissement, maille 0,25 mm. Densité par défaut : voir src/Defauts.jl.
# Lancer :  julia defauts.jl [dossier] [tirages] [surface|coeur]   (défauts resultats/defauts, 6, surface)
using Distributed, Printf
outdir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "defauts")
NSEED = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 6
PROFIL = length(ARGS) >= 3 ? Symbol(ARGS[3]) : :surface     # :surface ou :coeur (micro-fissures + 4 bulles au cœur)
mkpath(outdir)
nprocs() == 1 && addprocs(4; exeflags=["--threads=1"])
const SRC = joinpath(@__DIR__, "src")
@everywhere include(joinpath($SRC, "Glacon2D.jl"))
@everywhere include(joinpath($SRC, "Forme.jl"))
@everywhere include(joinpath($SRC, "Defauts.jl"))
@everywhere using .Glacon2D, .Forme, .Defauts

@everywhere const DX = 0.25e-3
@everywhere function shape_mask(nom)
    if nom == "carre_2cm"
        n = round(Int, 0.02 / DX); m = n + 4; M = zeros(Bool, m, m); M[3:n+2, 3:n+2] .= true; return M
    elseif startswith(nom, "disque")
        aire = nom == "disque_400" ? 4e-4 : 7.81e-4
        r = sqrt(aire / pi); n = 2ceil(Int, r / DX) + 6; c = (n + 1) / 2
        return [hypot(i - c, j - c) * DX <= r for i in 1:n, j in 1:n]
    elseif nom == "octogone"
        g = BitVector(c == '1' for c in "0000000000000000000110001111001111110011111110011111111")
        return Forme.sim_mask(Forme.full_grid(g), DX)
    else   # carre_28 (lissé comme dans l'optimisation)
        return Forme.sim_mask(Forme.full_grid(Forme.seed_genes(:carre)), DX)
    end
end

@everywhere function cas(job)
    (nom, graine, outdir, gif, profil) = job
    mask = shape_mask(nom)
    dm = graine == 0 ? nothing : Matrix{Bool}(Defauts.generate(mask, DX, Defauts.DefautParams(; graine, profil,
        bulles_coeur=(profil == :coeur ? 4 : 0)))[1])
    p = Params(; scene=:eau_infinie, dx=DX, sponge=40, damping=false, r_bubble=-1.0, L_ice=size(mask, 1) * DX,
        ice_mask=mask, defect_mask=dm, design_size=size(mask, 1) * DX, ring_R=0.035, water_margin=0.003,
        T_water=20.0, T_ice0=-18.0, t_dyn=150e-6, t_max=6.0, t_check=0.02,
        nsnap=gif ? 120 : 0, write_outputs=gif)
    r = run_simulation(p; outdir=joinpath(outdir, "$(nom)_graine$(graine)"), verbose=false)
    nd = dm === nothing ? 0 : count(dm)
    r === nothing && return (nom, graine, nd, 0.0, Inf, 0.0)
    return (nom, graine, nd, r.events[1].flux, r.events[1].t, r.events[1].Efrac)
end

formes = ["carre_2cm", "disque_400", "carre_28", "octogone", "disque_781"]
S0 = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 0         # 1 : ne pas refaire les cas sans défaut
jobs = [(f, s, outdir, f == "disque_781" && s == 1, PROFIL) for s in S0:NSEED for f in formes]
res = pmap(cas, jobs)
open(joinpath(outdir, "defauts_$(PROFIL).csv"), "w") do io
    println(io, "forme,graine,mailles_defaut,flux_J_par_m,t_amorcage_s,E_rupture_J_par_m")
    for r in res
        @printf(io, "%s,%d,%d,%.5g,%.2f,%.5g\n", r...)
    end
end
println("forme        sans défaut          avec défauts (moyenne, min-max)")
for f in formes
    r0s = filter(r -> r[1] == f && r[2] == 0, res)
    r0 = isempty(r0s) ? (f, 0, 0, NaN, NaN, NaN) : r0s[1]
    rs = filter(r -> r[1] == f && r[2] > 0, res)
    F = [r[4] for r in rs]; t = [r[5] for r in rs]
    @printf("%-11s %.4g J/m à %.2f s   %.4g J/m (%.4g-%.4g), amorçage %.2f s (%.2f-%.2f)\n", f, r0[4], r0[5],
        sum(F) / length(F), minimum(F), maximum(F), sum(t) / length(t), minimum(t), maximum(t))
end
