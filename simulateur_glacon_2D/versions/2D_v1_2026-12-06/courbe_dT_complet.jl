# Courbe du son en fonction de ΔT : premier événement seul et son total sur 10 s (mode complet).
# Lancer :  julia courbe_dT_complet.jl [dossier]   -> dT_complet.png
include(joinpath(@__DIR__, "src", "ImagePNG.jl"))
include(joinpath(@__DIR__, "src", "Police.jl"))
using .ImagePNG: write_png
using .Police, Printf
dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "etude_parametres")
rows = [split(l, ",") for l in collect(eachline(joinpath(dir, "dT_complet.csv")))[2:end]]
dT = [parse(Float64, r[1]) for r in rows]; nev = [parse(Int, r[2]) for r in rows]
ftot = [parse(Float64, r[4]) for r in rows]; f1 = [parse(Float64, r[6]) for r in rows]
WHITE, BLACK, BLUE, GREY, LGREY, RED, ORANGE = 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06
pal = [(0xff, 0xff, 0xff), (0x00, 0x00, 0x00), (0x1f, 0x5f, 0xc8), (0x8c, 0x8c, 0x8c), (0xe6, 0xe6, 0xe6),
       (0xd0, 0x30, 0x30), (0xee, 0x8a, 0x1e)]
W, H = 760, 500
F = fill(WHITE, W, H)
x0, y0, x1, y1 = 80, 70, 720, 400
xr = (28, 62); yr = (0, 7)
X(x) = round(Int, x0 + (x1 - x0) * (x - xr[1]) / (xr[2] - xr[1]))
Y(y) = round(Int, y1 - (y1 - y0) * (y - yr[1]) / (yr[2] - yr[1]))
for y in 0:1:7
    line!(F, x0, Y(y), x1, Y(y), LGREY); lab = @sprintf("%d", y)
    draw_text!(F, lab, x0 - 10 - text_width(lab), Y(y) - 7)
end
for x in 30:5:60
    line!(F, X(x), y1, X(x), y1 + 5, BLACK); lab = @sprintf("%d", x)
    draw_text!(F, lab, X(x) - text_width(lab) ÷ 2, y1 + 10)
end
line!(F, x0, y0, x0, y1, BLACK); line!(F, x0, y1, x1, y1, BLACK)
line!(F, x0, Y(1), x1, Y(1), GREY)
draw_text!(F, "son en fonction de ΔT, carré 2 cm", 20, 20; k=2)
draw_text!(F, "ΔT eau - glace (K)", (x0 + x1) ÷ 2 - text_width("ΔT eau - glace (K)") ÷ 2, y1 + 32)
for (v, c, w) in ((f1, ORANGE, 2), (ftot, BLUE, 3))
    for k in 2:length(dT)
        line!(F, X(dT[k-1]), Y(v[k-1]), X(dT[k]), Y(v[k]), c; w)
    end
    for k in eachindex(dT)
        fillrect!(F, X(dT[k]) - 4, Y(v[k]) - 4, X(dT[k]) + 4, Y(v[k]) + 4, c)
    end
end
for k in eachindex(dT)                         # nombre d'événements au-dessus du total
    lab = @sprintf("%d", nev[k]); draw_text!(F, lab, X(dT[k]) - text_width(lab; k=1) ÷ 2, Y(ftot[k]) - 18; k=1, ink=BLUE)
end
ly = Y(2.9)
fillrect!(F, x0 + 330, ly + 10, x0 + 350, ly + 13, BLUE); draw_text!(F, "son total sur 10 s", x0 + 358, ly + 5)
fillrect!(F, x0 + 330, ly + 30, x0 + 350, ly + 32, ORANGE); draw_text!(F, "premier événement seul", x0 + 358, ly + 25)
draw_text!(F, "chiffre bleu : nombre d'événements de fissuration en 10 s", x0 + 330, ly + 46; k=1, ink=BLUE)
draw_text!(F, "facteur = flux sur un cercle de 35 mm / 1er événement du carré de 2 cm à ΔT = 38 K", 20, H - 36; k=1, ink=GREY)
draw_text!(F, "mode complet (tous les événements sur 10 s), sans défaut ni amortissement", 20, H - 22; k=1, ink=GREY)
img = Array{UInt8}(undef, 3, W, H)
for y in 1:H, x in 1:W
    c = pal[F[x, y]+1]; img[1, x, y], img[2, x, y], img[3, x, y] = c
end
write_png(joinpath(dir, "dT_complet.png"), img)
println("dT_complet.png écrit")
