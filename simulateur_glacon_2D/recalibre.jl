# Études refaites avec une glace recalibrée : résistance en traction σc ≈ 1,0 MPa (mesures de
# Schulson et Currier 1983 : 0,8 à 1,25 MPa à -10 °C) au lieu de 1,83 MPa.
# En champ de phase AT1, σc = √(3 E Gc / (8 l)) : avec Gc inchangé (KIc = 0,1 MPa√m),
# σc = 1,0 MPa impose l_pf = 3 E Gc / (8 σc²) ≈ 3,35 mm (calibrage « l = longueur matériau »).
# Maille 0,5 mm (l/dx ≈ 7). Défauts : longueurs 1 à 4 mm (un défaut bien plus petit que l
# ne compte pas dans ce modèle). Tout en mode complet sur 10 s, flux exact sur un cercle de 35 mm.
# Lancer :  julia recalibre.jl [dossier]   (défaut resultats/recalibre) -> recalibre.csv
using Distributed, Printf
outdir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "recalibre")
mkpath(outdir)
nprocs() == 1 && addprocs(4; exeflags=["--threads=1"])
const SRC = joinpath(@__DIR__, "src")
@everywhere include(joinpath($SRC, "Glacon2D.jl"))
@everywhere include(joinpath($SRC, "Forme.jl"))
@everywhere include(joinpath($SRC, "Defauts.jl"))
@everywhere using .Glacon2D, .Forme, .Defauts

@everywhere const DX = 0.5e-3
@everywhere const LPF = 3 * 9.3e9 * (0.1e6^2 * (1 - 0.33^2) / 9.3e9) / (8 * 1.0e6^2)
@everywhere function shape_mask(nom)
    if startswith(nom, "carre_") && nom != "carre_28"
        L = parse(Float64, nom[7:end-2]) / 100
        n = round(Int, L / DX); m = n + 4; M = zeros(Bool, m, m); M[3:n+2, 3:n+2] .= true; return M
    elseif startswith(nom, "disque")
        aire = parse(Float64, nom[8:end]) * 1e-6
        r = sqrt(aire / pi); n = 2ceil(Int, r / DX) + 6; c = (n + 1) / 2
        return [hypot(i - c, j - c) * DX <= r for i in 1:n, j in 1:n]
    elseif nom == "octogone"
        g = BitVector(c == '1' for c in "0000000000000000000110001111001111110011111110011111111")
        return Forme.sim_mask(Forme.full_grid(g), DX)
    else
        return Forme.sim_mask(Forme.full_grid(Forme.seed_genes(:carre)), DX)
    end
end

@everywhere function cas(job)
    (etude, nom, dT, profil, graine) = job
    mask = shape_mask(nom)
    dm = profil == :aucun ? nothing : Matrix{Bool}(Defauts.generate(mask, DX,
        Defauts.DefautParams(; graine, profil, longueur=(1e-3, 4e-3), bulles_coeur=(profil == :coeur ? 4 : 0),
            r_bulle=(0.5e-3, 1.0e-3)))[1])
    p = Params(; scene=:eau_infinie, dx=DX, sponge=20, l_pf=LPF, damping=false, r_bubble=-1.0,
        L_ice=size(mask, 1) * DX, ice_mask=mask, defect_mask=dm, design_size=size(mask, 1) * DX,
        ring_R=0.035, water_margin=0.003, T_water=20.0, T_ice0=20.0 - dT, t_dyn=150e-6,
        t_max=10.0, t_check=0.02, mode=:complet, max_events=40, nsnap=0, write_outputs=false)
    t0 = time()
    r = run_simulation(p; verbose=false)
    ev = r === nothing ? NamedTuple[] : r.events
    return (etude, nom, dT, profil, graine, length(ev), isempty(ev) ? 0.0 : ev[1].flux,
        isempty(ev) ? 0.0 : sum(e.flux for e in ev), isempty(ev) ? Inf : ev[1].t, time() - t0)
end

jobs = Any[]
for f in ("carre_2cm", "disque_400", "carre_28", "octogone", "disque_781")
    push!(jobs, ("formes", f, 38.0, :aucun, 0))
end
for dT in (20.0, 24.0, 28.0, 32.0, 45.0, 55.0)
    push!(jobs, ("dT", "carre_2cm", dT, :aucun, 0))
end
for L in ("carre_1cm", "carre_3cm", "carre_4cm")
    push!(jobs, ("taille", L, 38.0, :aucun, 0))
end
for prof in (:surface, :coeur), f in ("carre_28", "octogone", "disque_781"), s in 1:3
    push!(jobs, ("defauts", f, 38.0, prof, s))
end
res = pmap(cas, reverse(jobs))
sort!(res; by=r -> findfirst(j -> j[1:5] == r[1:5], jobs))
open(joinpath(outdir, "recalibre.csv"), "w") do io
    println(io, "etude,forme,dT_K,defauts,graine,n_evenements,flux_1er_J_par_m,flux_total_10s_J_par_m,t_1er_s,cpu_s")
    for r in res
        @printf(io, "%s,%s,%g,%s,%d,%d,%.5g,%.5g,%.2f,%.0f\n", r...)
    end
end
@printf("l_pf = %.2f mm\n", LPF * 1e3)
print(read(joinpath(outdir, "recalibre.csv"), String))
