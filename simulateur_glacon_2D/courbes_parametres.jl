# Courbes de l'étude de paramètres : facteur de son (flux sur le cercle de micros,
# relatif au carré de 1 cm à ΔT = 38 K) en fonction de ΔT, de L/H et de la taille.
# Lancer :  julia courbes_parametres.jl [dossier]   -> parametres.png
include(joinpath(@__DIR__, "src", "ImagePNG.jl"))
include(joinpath(@__DIR__, "src", "Police.jl"))
using .ImagePNG: write_png
using .Police, Printf

dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "etude_parametres")
L = [split(l, ",") for l in eachline(joinpath(dir, "parametres.csv"))]
hdr = L[1]; rows = L[2:end]
col(n) = findfirst(==(n), hdr)
data(b) = sort([(parse(Float64, r[col("valeur")]), parse(Float64, r[col("facteur")]), parse(Float64, r[col("t_amorcage_s")]))
                for r in rows if r[1] == b])

WHITE, BLACK, BLUE, GREY, LGREY, RED, BAND, ORANGE = 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07
pal = [(0xff, 0xff, 0xff), (0x00, 0x00, 0x00), (0x1f, 0x5f, 0xc8), (0x8c, 0x8c, 0x8c), (0xe6, 0xe6, 0xe6),
       (0xd0, 0x30, 0x30), (0xee, 0xf2, 0xfa), (0xee, 0x8a, 0x1e)]

W, H = 1380, 470
F = fill(WHITE, W, H)

function panel!(F, ox, title, xlab, pts, xr, yr, xt, yt; extra=nothing)
    x0, y0, x1, y1 = ox + 60, 70, ox + 420, 380
    X(x) = round(Int, x0 + (x1 - x0) * (x - xr[1]) / (xr[2] - xr[1]))
    Y(y) = round(Int, y1 - (y1 - y0) * (y - yr[1]) / (yr[2] - yr[1]))
    fillrect!(F, x0, Y(1.2), x1, Y(0.8), BAND)                  # incertitude ~±20 % de la référence
    for y in yt
        line!(F, x0, Y(y), x1, Y(y), LGREY)
        lab = y == round(y) ? @sprintf("%d", y) : rstrip(@sprintf("%.2f", y), '0')
        draw_text!(F, lab, x0 - 8 - text_width(lab), Y(y) - 7)
    end
    line!(F, x0, Y(1), x1, Y(1), GREY)
    for x in xt
        line!(F, X(x), y1, X(x), y1 + 5, BLACK)
        lab = x == round(x) ? @sprintf("%d", x) : @sprintf("%.1f", x)
        draw_text!(F, lab, X(x) - text_width(lab) ÷ 2, y1 + 10)
    end
    line!(F, x0, y0, x0, y1, BLACK); line!(F, x0, y1, x1, y1, BLACK)
    draw_text!(F, title, ox + 20, 20; k=2)
    draw_text!(F, xlab, (x0 + x1) ÷ 2 - text_width(xlab) ÷ 2, y1 + 32)
    extra === nothing || extra(X, Y)
    ok = [(x, f) for (x, f, t) in pts if isfinite(t)]
    for k in 2:length(ok)
        line!(F, X(ok[k-1][1]), Y(ok[k-1][2]), X(ok[k][1]), Y(ok[k][2]), BLUE; w=3)
    end
    for (x, f, t) in pts
        if isfinite(t)
            fillrect!(F, X(x) - 4, Y(f) - 4, X(x) + 4, Y(f) + 4, BLUE)
        else
            rect!(F, X(x) - 6, Y(0) - 6, X(x) + 6, Y(0) + 6, RED); rect!(F, X(x) - 5, Y(0) - 5, X(x) + 5, Y(0) + 5, RED)
        end
    end
    return F
end

dT = data("dT"); asp = data("aspect"); tai = data("taille")
nice(v) = v <= 1.5 ? (1.5, 0.25) : v <= 2.5 ? (2.5, 0.5) : (ceil(v), 1.0)
YT, YTS = nice(1.1 * maximum(x[2] for x in dT)); YA, YAS = nice(1.1 * maximum(x[2] for x in asp))
panel!(F, 0, "écart de température eau - glace", "ΔT (K), carré 2 cm", dT, (18, 62), (0, YT), 20:10:60, 0:YTS:YT;
    extra=(X, Y) -> draw_text!(F, "rouge : pas de fissure en 12 s", X(19), Y(2.4); k=1, ink=RED))
panel!(F, 460, "rapport longueur / hauteur", "L / H, surface 4 cm², ΔT = 38 K", asp, (0.8, 4.2), (0, YA), 1:1:4, 0:YAS:YA)
panel!(F, 920, "taille (carré)", "côté (cm), ΔT = 38 K", tai, (0.3, 4.2), (0, 1.5), 1:1:4, 0:0.25:1.5;
    extra=(X, Y) -> begin
        line!(F, X(0.3), Y(0.15), X(4.2), Y(2.1), ORANGE; w=1)                    # ∝ L (1 en 2 cm)
        for k in 1:60                                                             # ∝ L² (1 en 2 cm)
            a = 0.3 + (sqrt(6) - 0.3) * (k - 1) / 60; b = 0.3 + (sqrt(6) - 0.3) * k / 60
            k % 2 == 1 && line!(F, X(a), Y(a^2 / 4), X(b), Y(b^2 / 4), GREY; w=1)
        end
        draw_text!(F, "orange : proportionnel au côté", X(2.3), Y(0.45); k=1, ink=ORANGE)
        draw_text!(F, "gris : proportionnel au côté²", X(2.3), Y(0.3); k=1, ink=GREY)
    end)
draw_text!(F, "facteur = son (flux sur un cercle de 35 mm) / son du carré de 2 cm à ΔT = 38 K ; bande bleutée : ±20 % autour de la référence (sa propre incertitude est ~±5 %)",
    20, H - 30; k=1, ink=GREY)

img = Array{UInt8}(undef, 3, W, H)
for y in 1:H, x in 1:W
    c = pal[F[x, y]+1]
    img[1, x, y], img[2, x, y], img[3, x, y] = c
end
write_png(joinpath(dir, "parametres.png"), img)
println("parametres.png écrit")
