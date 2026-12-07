# Lancer :  julia -t auto run.jl [dossier_de_sortie]      (≈ 9 min avec 4 threads)
# puis     :  julia figures.jl [dossier_de_sortie]
include(joinpath(@__DIR__, "src", "Glacon2D.jl"))
using .Glacon2D

outdir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "output")

p = Params(
    T_ice0 = -18.0,            # glaçon sortant du congélateur [°C]
    T_water = 20.0,            # eau du verre [°C]
    r_bubble = 0.75e-3,        # défaut déterministe : bulle d'air de 0,75 mm de rayon
    bubble_pos = (0.0, 0.0),   # position depuis le centre du glaçon [m]
    l_pf = 1.0e-3,             # longueur interne -> résistance en traction ≈ 1,8 MPa
    t_dyn = 300e-6,            # durée simulée après l'amorçage [s]
    # dx = 0.5e-3, sponge = 20 # essai rapide (≈ 30 s), moins précis
)

@time run_simulation(p; outdir)
