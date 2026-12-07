# Lancer :  julia -t auto run.jl [dossier_de_sortie]
# puis     :  julia gif.jl [dossier_de_sortie] ; julia figures.jl [dossier_de_sortie]
include(joinpath(@__DIR__, "src", "Glacon2D.jl"))
using .Glacon2D

outdir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "verre")

p = Params(
    mode = :simple,            # :simple (1re salve, ≈ 8 min) ou :complet (enchaînement jusqu'à t_max)
    damping = true,            # false -> aucun amortissement interne (eau, verre, glace, air)
    T_ice0 = -18.0,            # glaçon sortant du congélateur [°C]
    T_water = 20.0,            # eau du verre [°C]
    r_bubble = 0.75e-3,        # défaut déterministe : bulle d'air de 0,75 mm de rayon
    l_pf = 1.0e-3,             # longueur interne -> résistance en traction ≈ 1,8 MPa
    t_dyn = 250e-6,            # durée simulée après chaque amorçage [s]
    nsnap = 150,               # images par événement (GIF)
    t_max = 15.0,              # mode :complet : durée de chauffe simulée [s]
    # dx = 0.5e-3, sponge = 20 # maillage grossier, ≈ 8x plus rapide (conseillé en mode :complet)
)

@time run_simulation(p; outdir)
