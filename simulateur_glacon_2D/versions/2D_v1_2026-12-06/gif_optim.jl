# GIF de l'optimisation de forme : à gauche la meilleure forme de chaque génération
# (glace en bleu, fissures en magenta), à droite les courbes de performance.
# Lancer :  julia gif_optim.jl [dossier]   (défaut resultats/optim_forme)
#   -> optim.gif et forme_optimale.png dans le dossier
include(joinpath(@__DIR__, "src", "ImagePNG.jl"))
include(joinpath(@__DIR__, "src", "ImageGIF.jl"))
include(joinpath(@__DIR__, "src", "Police.jl"))
using .ImagePNG: write_png
using .ImageGIF, .Police
using Printf

dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "optim_forme")

function readcsv(path)
    L = collect(eachline(path))
    hdr = split(L[1], ",")
    rows = [split(l, ",") for l in L[2:end] if !isempty(l)]
    return Dict(h => [r[k] for r in rows] for (k, h) in enumerate(hdr))
end
H = readcsv(joinpath(dir, "historique.csv"))
EV = readcsv(joinpath(dir, "evaluations.csv"))
gens = parse.(Int, H["generation"])
best = parse.(Float64, H["meilleure_E_J_par_m"])
mean = parse.(Float64, H["moyenne_E"])
tinit = parse.(Float64, H["t_amorcage_meilleur_s"])
Esq = parse(Float64, EV["E_J_par_m"][1])          # 1re forme évaluée = carré de 28 mm
tsq = parse(Float64, EV["t_amorcage_s"][1])
NG = maximum(gens)

function loadbin(name)
    path = joinpath(dir, name)
    isfile(path) || return nothing
    v = reinterpret(Float32, read(path))
    n = length(v) ÷ 2; m = isqrt(n)
    return reshape(v[1:n], m, m) .> 0.5, reshape(v[n+1:2n], m, m)
end
loadgen(g) = loadbin(@sprintf("gen_%03d.bin", g))
loadnew(g) = loadbin(@sprintf("nouv_%03d.bin", g))
evgen = parse.(Int, EV["generation"]); evE = parse.(Float64, EV["E_J_par_m"])

# palette (indice = valeur du pixel)
WHITE, BLACK, ICE, MAG, LGREY, BLUE, ORANGE, GREY, WATER, DBLUE = 0x00, 0x01, 0x02, 0x03, 0x04, 0x05, 0x06, 0x07, 0x08, 0x09
pal = [(0xff, 0xff, 0xff), (0x00, 0x00, 0x00), (0x9c, 0xc8, 0xec), (0xff, 0x00, 0xff), (0xe4, 0xe4, 0xe4),
       (0x1f, 0x5f, 0xc8), (0xee, 0x8a, 0x1e), (0x8c, 0x8c, 0x8c), (0xf3, 0xf8, 0xfd), (0x2a, 0x55, 0x80)]
append!(pal, fill((0xff, 0xff, 0xff), 256 - length(pal)))

W, Hh = 1000, 420
S = 3                                  # agrandissement de la forme (maille 0,5 mm -> 3 px)
px0, py0, px1, py1 = 650, 80, 975, 330 # cadre du graphe
ymax = 1.1 * max(maximum(best), maximum(evE)) / Esq
ystep = ymax > 20 ? 5 : ymax > 8 ? 2 : 1

gx(g) = round(Int, px0 + (px1 - px0) * g / max(NG, 1))
gy(r) = round(Int, py1 - (py1 - py0) * r / ymax)

"""Dessine une forme (glace bleue, fissures magenta) avec son coin haut-gauche en (x0s, y0s)."""
function draw_shape!(F, mask, d, x0s, y0s)
    m = size(mask, 1)
    for j in 1:m, i in 1:m
        c = mask[i, j] ? (d[i, j] > 0.5 ? MAG : ICE) : WATER
        x = x0s + (i - 1) * S; y = y0s + (m - j) * S
        F[x:x+S-1, y:y+S-1] .= c
    end
    for j in 1:m, i in 1:m
        mask[i, j] || continue
        for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
            ii, jj = i + di, j + dj
            (1 <= ii <= m && 1 <= jj <= m && mask[ii, jj]) && continue
            x = x0s + (i - 1) * S; y = y0s + (m - j) * S
            di == 1 && (F[x+S-1, y:y+S-1] .= DBLUE)
            di == -1 && (F[x, y:y+S-1] .= DBLUE)
            dj == 1 && (F[x:x+S-1, y] .= DBLUE)
            dj == -1 && (F[x:x+S-1, y+S-1] .= DBLUE)
        end
    end
    rect!(F, x0s - 1, y0s - 1, x0s + m * S, y0s + m * S, GREY)
    return m * S
end

function frame(gidx)
    F = fill(WHITE, W, Hh)
    draw_text!(F, @sprintf("génération %d / %d", gidx, NG), 30, 14; k=3)
    mask, d = loadgen(gidx)
    w = draw_shape!(F, mask, d, 30, 80)
    draw_text!(F, "meilleure à ce jour", 30, 62)
    draw_text!(F, @sprintf("x%.1f, fissure %.1f s", best[gidx+1] / Esq, tinit[gidx+1]), 30, 80 + w + 10; ink=BLUE)
    nv = loadnew(gidx)
    if nv !== nothing
        x2 = 30 + w + 40
        draw_shape!(F, nv[1], nv[2], x2, 80)
        draw_text!(F, "meilleure nouvelle", x2, 62)
        En = maximum(evE[evgen.==gidx])
        draw_text!(F, @sprintf("x%.1f", En / Esq), x2, 80 + w + 10; ink=GREY)
    end
    draw_text!(F, "zone de conception 40 mm ; glace en bleu, fissures en magenta", 30, 80 + w + 34; k=1, ink=GREY)

    # ---- graphe ----
    draw_text!(F, "son émis / son du carré 28 mm", px0 - 40, 40; k=2)
    for r in 0:ystep:ymax
        y = gy(r)
        line!(F, px0, y, px1, y, LGREY)
        lab = @sprintf("%d", r)
        draw_text!(F, lab, px0 - 10 - text_width(lab), y - 7)
    end
    gstep = NG > 20 ? 10 : 5
    for g in 0:gstep:NG
        x = gx(g)
        line!(F, x, py1, x, py1 + 5, BLACK)
        lab = @sprintf("%d", g)
        draw_text!(F, lab, x - text_width(lab) ÷ 2, py1 + 10)
    end
    draw_text!(F, "génération", (px0 + px1) ÷ 2 - text_width("génération") ÷ 2, py1 + 30)
    # toutes les formes testées jusqu'ici (points gris)
    for k in eachindex(evgen)
        evgen[k] <= gidx || continue
        x = gx(evgen[k]) + (k * 7919) % 5 - 2; y = gy(evE[k] / Esq)
        fillrect!(F, x - 1, y - 1, x, y, GREY)
    end
    line!(F, px0, py0, px0, py1, BLACK); line!(F, px0, py1, px1, py1, BLACK)
    line!(F, px0, gy(1), px1, gy(1), BLACK)                      # référence : carré
    draw_text!(F, "carré", px1 - text_width("carré"; k=1), gy(1) - 10; k=1)
    for k in 1:gidx
        line!(F, gx(k - 1), gy(mean[k] / Esq), gx(k), gy(mean[k+1] / Esq), ORANGE; w=2)
        line!(F, gx(k - 1), gy(best[k] / Esq), gx(k), gy(best[k+1] / Esq), BLUE; w=3)
    end
    fillrect!(F, gx(gidx) - 3, gy(best[gidx+1] / Esq) - 3, gx(gidx) + 3, gy(best[gidx+1] / Esq) + 3, BLUE)
    ly = py1 + 52; lx = px0 - 40
    fillrect!(F, lx, ly + 2, lx + 16, ly + 4, BLUE);  draw_text!(F, "meilleure", lx + 22, ly; k=1)
    fillrect!(F, lx + 90, ly + 2, lx + 106, ly + 3, ORANGE); draw_text!(F, "moyenne", lx + 112, ly; k=1)
    fillrect!(F, lx + 170, ly + 2, lx + 171, ly + 3, GREY); draw_text!(F, "chaque forme testée", lx + 178, ly; k=1)
    draw_text!(F, @sprintf("meilleure : E = %.3g J/m sur le cercle de micros (30 mm)", best[gidx+1]), lx, ly + 18; k=1, ink=BLUE)
    return F
end

frames = [frame(g) for g in gens]
append!(frames, fill(frames[end], 15))     # pause sur la forme finale
write_gif(joinpath(dir, "optim.gif"), frames, pal; delay_cs=25)

F = frames[end]
img = Array{UInt8}(undef, 3, W, Hh)
for y in 1:Hh, x in 1:W
    c = pal[F[x, y]+1]
    img[1, x, y], img[2, x, y], img[3, x, y] = c
end
write_png(joinpath(dir, "forme_optimale.png"), img)
@printf("optim.gif (%d images) et forme_optimale.png écrits ; gain final x%.2f par rapport au carré\n", length(frames), best[end] / Esq)
