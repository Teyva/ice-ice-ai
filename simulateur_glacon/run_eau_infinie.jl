# Cas symétrique : glaçon plongé d'un coup dans une eau infinie à 20 °C.
# Lancer :  julia -t auto run_eau_infinie.jl   (≈ 7 min avec 4 threads)
# puis     :  julia gif.jl output_eau_infinie ; julia figures.jl output_eau_infinie
include(joinpath(@__DIR__, "src", "Glacon2D.jl"))
using .Glacon2D

outdir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "output_eau_infinie")

p = Params(
    scene = :eau_infinie,      # glaçon entièrement immergé, bords absorbants (pas de verre ni d'air)
    water_margin = 0.02,       # eau simulée autour du glaçon avant la couche absorbante [m]
    T_ice0 = -18.0,
    T_water = 20.0,
    r_bubble = 0.75e-3,
    t_dyn = 60e-6,             # les ondes quittent le domaine en ~30 µs
    nsnap = 150,               # images du GIF
)

@time run_simulation(p; outdir)
