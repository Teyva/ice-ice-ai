# Carré de glace de 2 cm à -18 °C plongé dans l'eau à 20 °C : AT2 (Prakash) puis
# dynamique (Borden) + eau acoustique ; son rayonné = énergie sortie par le bord.
#   julia --project=. calcul_carre.jl [h_mm]
include(joinpath(@__DIR__, "src", "GlaconAT2.jl"))
using .GlaconAT2
h = isempty(ARGS) ? 0.25e-3 : parse(Float64, ARGS[1]) * 1e-3
p = ParamsAT2(; h=h, demi=0.025)
@time r = run_at2(p; sortie=joinpath(@__DIR__, "resultats", "carre_2cm_h$(round(Int, h * 1e6))um"))
