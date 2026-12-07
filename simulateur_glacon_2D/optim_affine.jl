# Vérification sur maillage fin (dx = 0,25 mm) : carré de 28 mm contre meilleure forme.
# Lancer :  julia -t auto optim_affine.jl [dossier]   (défaut resultats/optim_forme)
# Écrit fin_carre/ et fin_meilleure/ (sorties complètes, utilisables par gif.jl) et affine.txt.
include(joinpath(@__DIR__, "src", "Glacon2D.jl"))
include(joinpath(@__DIR__, "src", "Forme.jl"))
using .Glacon2D, .Forme, Printf

dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "optim_forme")
line = first(filter(l -> startswith(l, "genes="), collect(eachline(joinpath(dir, "meilleure_forme.txt")))))
gbest = BitVector(c == '1' for c in split(line, "=")[2])
gsq = Forme.seed_genes(:carre)

res = Dict{String,Any}()
for (name, g) in (("carre", gsq), ("meilleure", gbest))
    dx = 0.25e-3
    mask = Forme.sim_mask(Forme.full_grid(g), dx)
    p = Params(; scene=:eau_infinie, dx, sponge=40, damping=false, r_bubble=-1.0,
        ice_mask=mask, design_size=Forme.ZONE, ring_R=0.03, water_margin=0.003,
        t_dyn=120e-6, nsnap=120, t_max=4.0)
    t0 = time()
    r = run_simulation(p; outdir=joinpath(dir, "fin_" * name), verbose=true)
    res[name] = r
    @printf("%s : flux = %.4g J/m, p²/ρc = %.4g J/m, amorçage %.2f s, %.0f s de calcul\n", name, r.ring_F, r.ring_E, r.events[1].t, time() - t0)
end
open(joinpath(dir, "affine.txt"), "w") do io
    for n in ("carre", "meilleure")
        r = res[n]
        @printf(io, "%s : flux p.v = %.5g J/m  p2/rhoc = %.5g J/m  amorcage = %.2f s  E_rupture = %.4g J/m\n", n, r.ring_F, r.ring_E, r.events[1].t, r.events[1].Efrac)
    end
    @printf(io, "gain flux (maillage fin) = x%.2f\n", res["meilleure"].ring_F / res["carre"].ring_F)
    @printf(io, "gain p2/rhoc (maillage fin) = x%.2f\n", res["meilleure"].ring_E / res["carre"].ring_E)
end
print(read(joinpath(dir, "affine.txt"), String))
