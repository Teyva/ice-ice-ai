# Figures en Julia pur (sans paquet) à partir des sorties de run.jl.
# Lancer :  julia figures.jl [dossier_de_sortie]
# Les échelles des couleurs sont écrites dans legendes.txt (les PNG n'ont pas de texte).
include(joinpath(@__DIR__, "src", "ImagePNG.jl"))
using .ImagePNG
using Printf

out = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "verre")
meta = Dict(split(l, "=", limit=2) for l in eachline(joinpath(out, "meta.txt")) if occursin("=", l))
nx = parse(Int, meta["nx"]); nz = parse(Int, meta["nz"])
load(name, dims=(nx, nz)) = reshape(reinterpret(Float32, read(joinpath(out, name))), dims) .|> Float64

mat = round.(Int, load("materiaux.bin"))
edges = falses(nx, nz)
for j in 2:nz-1, i in 2:nx-1
    edges[i, j] = mat[i, j] != mat[i+1, j] || mat[i, j] != mat[i, j+1]
end
crack(d) = (mat .== 3) .& (d .> 0.5)
MAG = (0xff, 0x00, 0xff)
leg = IOBuffer()

# ---- carte du pic de pression (log, Pa) -------------------------------------
peak = load("pic_pression.bin")
fluid = (mat .== 1) .| (mat .== 2)
pmax = 3 * maximum(peak[fluid])
dfin = load("endommagement_final.bin")
img = colorize(max.(peak, 1.0); name=:magma, vmin=1.0, vmax=pmax, scale=:log)
overlay!(img, edges); overlay!(img, crack(dfin), MAG)
write_png(joinpath(out, "carte_pic.png"), tile([upscale(img, 2), colorbar(:magma; h=2nz)]; ncol=2))
@printf(leg, "carte_pic.png : pic |p| en échelle log de 1 Pa (noir) à %.3g Pa (jaune pâle). Max eau %.3g Pa, max air %.3g Pa.\n",
    pmax, maximum(peak[mat.==2]), any(mat .== 1) ? maximum(peak[mat.==1]) : 0.0)

# ---- carte de dose ∫p²dt ------------------------------------------------------
en = load("energie_pression.bin")
emax = maximum(en[fluid]) * 3
img = colorize(max.(en, emax * 1e-8); name=:viridis, vmin=emax * 1e-8, vmax=emax, scale=:log)
overlay!(img, edges); overlay!(img, crack(dfin), MAG)
write_png(joinpath(out, "carte_dose.png"), tile([upscale(img, 2), colorbar(:viridis; h=2nz)]; ncol=2))
@printf(leg, "carte_dose.png : ∫p² dt en échelle log de %.3g à %.3g Pa² s.\n", emax * 1e-8, emax)

# ---- instantanés (symlog) ----------------------------------------------------
tsn = parse.(Float64, split(meta["snap_times"], ";"))
ns = length(tsn)
pick = unique(round.(Int, exp.(range(0, log(ns), length=6))))
snaps = [load(@sprintf("snap_%03d.bin", k)) for k in pick]
vmax = maximum(maximum(abs, s[fluid]) for s in snaps)
panels = map(zip(pick, snaps)) do (k, s)
    im = colorize(s; name=:rdbu, vmin=-vmax, vmax=vmax, scale=:symlog, lin=10.0)
    overlay!(im, edges)
    overlay!(im, crack(load(@sprintf("dmg_%03d.bin", k))), MAG)
    im
end
write_png(joinpath(out, "instantanes.png"), tile(vcat(panels, [colorbar(:rdbu; h=nz)]); ncol=7))
@printf(leg, "instantanes.png : p' en symlog (seuil 10 Pa), bleu -%.3g Pa, rouge +%.3g Pa, instants %s µs.\n",
    vmax, vmax, join((@sprintf("%.0f", tsn[k] * 1e6) for k in pick), ", "))

# ---- endommagement dans le glaçon (zoom) ------------------------------------
i0 = parse(Int, meta["box_i0"]); j0 = parse(Int, meta["box_j0"]); bn = parse(Int, meta["box_nx"])
zoom(A) = A[i0+1:i0+bn, j0+1:j0+bn]
dini = load("endommagement_initial.bin")
ims = [upscale(colorize(zoom(d); name=:viridis, vmin=0, vmax=1), 3) for d in (dini, dfin)]
write_png(joinpath(out, "endommagement.png"), tile(vcat(ims, [colorbar(:viridis; h=3bn)]); ncol=3))
println(leg, "endommagement.png : champ d (0 violet = intact, 1 jaune = rompu), à gauche au démarrage de la dynamique, à droite à la fin.")

legtxt = String(take!(leg))
write(joinpath(out, "legendes.txt"), legtxt)
print(legtxt)
