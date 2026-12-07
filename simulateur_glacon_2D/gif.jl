# GIF animé de l'onde qui se propage, en Julia pur, à partir des sorties de run.jl.
# Lancer :  julia gif.jl [dossier_de_sortie] [seuil_symlog_Pa] [--echelle]   -> ondes.gif
# --air-commun : même échelle de couleur pour l'air et l'eau (par défaut l'air a sa propre
#   échelle, amplifiée d'un facteur affiché « air : xN » en bas à gauche).
# --echelle : ajoute à droite la barre de couleur graduée en pression (absente par défaut).
# Couleurs : p' en échelle symlog (seuil 1000 Pa par défaut : fronts d'onde lisibles dans l'eau), bleu = dépression, rouge = surpression ;
# noir = contours des matériaux ; magenta = fissure (d > 0,5) ; barre noire en bas et horodatage en haut à gauche = temps
# écoulé depuis l'amorçage de la fissure.
include(joinpath(@__DIR__, "src", "ImagePNG.jl"))
include(joinpath(@__DIR__, "src", "ImageGIF.jl"))
using .ImagePNG: cmap
using .ImageGIF
using Printf

with_scale = "--echelle" in ARGS
pos = filter(a -> !startswith(a, "--"), ARGS)
out = length(pos) >= 1 ? pos[1] : joinpath(@__DIR__, "resultats", "verre")
meta = Dict(split(l, "=", limit=2) for l in eachline(joinpath(out, "meta.txt")) if occursin("=", l))
nx = parse(Int, meta["nx"]); nz = parse(Int, meta["nz"])
load(name) = Float64.(reshape(reinterpret(Float32, read(joinpath(out, name))), nx, nz))
tsn = parse.(Float64, split(meta["snap_times"], ";"))
tev = haskey(meta, "snap_event_t") ? parse.(Float64, split(meta["snap_event_t"], ";")) : nothing

mat = round.(Int, load("materiaux.bin"))
edges = falses(nx, nz)
for j in 2:nz-1, i in 2:nx-1
    edges[i, j] = mat[i, j] != mat[i+1, j] || mat[i, j] != mat[i, j+1]
end
fluid = (mat .== 1) .| (mat .== 2)

palette = [cmap(:rdbu, (k - 1) / 253) for k in 1:254]
push!(palette, (0x00, 0x00, 0x00), (0xff, 0x00, 0xff))      # 255 : noir, 256 : magenta
GREY = UInt8(127)                                              # gris clair de la palette


# ---- police bitmap 5×7 pour l'horodatage ------------------------------------
const GLYPHS = Dict(
    '0' => ["01110", "10001", "10011", "10101", "11001", "10001", "01110"],
    '1' => ["00100", "01100", "00100", "00100", "00100", "00100", "01110"],
    '2' => ["01110", "10001", "00001", "00010", "00100", "01000", "11111"],
    '3' => ["11110", "00001", "00001", "01110", "00001", "00001", "11110"],
    '4' => ["00010", "00110", "01010", "10010", "11111", "00010", "00010"],
    '5' => ["11111", "10000", "11110", "00001", "00001", "10001", "01110"],
    '6' => ["00110", "01000", "10000", "11110", "10001", "10001", "01110"],
    '7' => ["11111", "00001", "00010", "00100", "01000", "01000", "01000"],
    '8' => ["01110", "10001", "10001", "01110", "10001", "10001", "01110"],
    '9' => ["01110", "10001", "10001", "01111", "00001", "00010", "01100"],
    '.' => ["00000", "00000", "00000", "00000", "00000", "01100", "01100"],
    '=' => ["00000", "00000", "11111", "00000", "11111", "00000", "00000"],
    't' => ["01000", "01000", "11100", "01000", "01000", "01001", "00110"],
    's' => ["00000", "00000", "01111", "10000", "01110", "00001", "11110"],
    'µ' => ["00000", "10001", "10001", "10001", "10011", "11101", "10000"],
    ' ' => ["00000", "00000", "00000", "00000", "00000", "00000", "00000"],
    '-' => ["00000", "00000", "00000", "11111", "00000", "00000", "00000"],
    '+' => ["00000", "00100", "00100", "11111", "00100", "00100", "00000"],
    'k' => ["10000", "10000", "10010", "10100", "11000", "10100", "10010"],
    'P' => ["11110", "10001", "10001", "11110", "10000", "10000", "10000"],
    'a' => ["00000", "00000", "01110", "00001", "01111", "10001", "01111"],
    'M' => ["10001", "11011", "10101", "10101", "10001", "10001", "10001"],
    'p' => ["00000", "00000", "11110", "10001", "11110", "10000", "10000"],
    '\'' => ["00100", "00100", "01000", "00000", "00000", "00000", "00000"],
    'i' => ["00100", "00000", "01100", "00100", "00100", "00100", "01110"],
    'r' => ["00000", "00000", "10110", "11001", "10000", "10000", "10000"],
    'x' => ["00000", "00000", "10001", "01010", "00100", "01010", "10001"],
    ':' => ["00000", "01100", "01100", "00000", "01100", "01100", "00000"],
)

"""Écrit `txt` dans l'image d'indices F (coin haut-gauche x0, y0), échelle k,
sur un cartouche blanc, avec l'indice de couleur `ink`."""
function draw_text!(F, txt, x0, y0; k=3, ink=0xfe, bg=0x7e, pad=4)
    w = length(txt) * 6k - k
    F[x0-pad:x0+w+pad-1, y0-pad:y0+7k+pad-1] .= bg
    for (n, ch) in enumerate(txt)
        g = GLYPHS[ch]
        for r in 1:7, c in 1:5
            g[r][c] == '1' || continue
            xs = x0 + (n - 1) * 6k + (c - 1) * k
            ys = y0 + (r - 1) * k
            F[xs:xs+k-1, ys:ys+k-1] .= ink
        end
    end
    return F
end

snaps = [load(@sprintf("snap_%03d.bin", k)) for k in eachindex(tsn)]
vmax = maximum(maximum(abs, s[fluid]) for s in snaps)
lin = length(pos) >= 2 ? parse(Float64, pos[2]) : 1000.0
s(x) = sign(x) * log10(1 + abs(x) / lin)
smax = s(vmax)
bar = 6
# l'air est ~1000x moins intense que l'eau : par défaut on lui donne sa propre échelle
air = mat .== 1
air_sep = any(air) && !("--air-commun" in ARGS)
if air_sep
    va = sort(reduce(vcat, [abs.(sn[air]) for sn in snaps]))
    vmax_a = max(va[clamp(round(Int, 0.9995 * length(va)), 1, length(va))], 1e-6)   # robuste aux pics isolés
    lin_a = vmax_a / 3
    sa(x) = sign(x) * log10(1 + abs(x) / lin_a)
    samax = sa(vmax_a)
    gain = vmax / vmax_a
end

# ---- barre de couleur graduée (échelle de pression) --------------------------
cbw = with_scale ? 150 : 0                  # largeur du panneau ajouté à droite
function pressure_label(v)
    v == 0 && return "0"
    a = abs(v)
    txt = a >= 1e6 ? @sprintf("%g MPa", a / 1e6) : a >= 1e3 ? @sprintf("%g kPa", a / 1e3) : @sprintf("%g Pa", a)
    return (v > 0 ? "+" : "-") * txt
end
function colorbar_panel!(F, x0)
    top = 60
    H = nz - 120
    for y in 0:H-1, x in x0+8:x0+28
        F[x, top+y] = UInt8(round(Int, (1 - y / (H - 1)) * 253))
    end
    F[x0+8:x0+28, top-1] .= 0xfe; F[x0+8:x0+28, top+H] .= 0xfe
    F[x0+7, top:top+H-1] .= 0xfe; F[x0+29, top:top+H-1] .= 0xfe
    ticks = [0.0]
    for e in 0:7, sg in (-1, 1)
        v = sg * 10.0^e
        abs(v) >= lin && abs(v) <= vmax && push!(ticks, v)
    end
    for v in ticks
        t = (s(v) / smax + 1) / 2
        y = top + round(Int, (1 - t) * (H - 1))
        F[x0+29:x0+35, y] .= 0xfe
        draw_text!(F, pressure_label(v), x0 + 42, y - 7; k=2, pad=1)
    end
    draw_text!(F, "p'", x0 + 10, top - 40; k=3, pad=1)
end

kup = max(1, cld(360, nx))
frames = Matrix{UInt8}[]
for (k, P) in enumerate(snaps)
    d = load(@sprintf("dmg_%03d.bin", k))
    F = fill(UInt8(126), nx + cbw, nz + bar)
    for j in 1:nz, i in 1:nx
        y = nz - j + 1
        F[i, y] = if mat[i, j] == 3 && d[i, j] > 0.5
            0xff
        elseif edges[i, j]
            0xfe
        elseif air_sep && air[i, j]
            UInt8(round(Int, clamp((sa(P[i, j]) / samax + 1) / 2, 0, 1) * 253))
        else
            UInt8(round(Int, clamp((s(P[i, j]) / smax + 1) / 2, 0, 1) * 253))
        end
    end
    nb = round(Int, nx * k / length(snaps))
    F[1:nb, nz+2:nz+bar] .= 0xfe
    lab = tev === nothing ? @sprintf("t = %.1f µs", tsn[k] * 1e6) : @sprintf("t = %.2f s + %.1f µs", tev[k], tsn[k] * 1e6)
    kt = clamp((nx - 24) ÷ (6 * length(lab)), 1, 3)     # taille du texte adaptée à la largeur
    draw_text!(F, lab, 10, 10; k=kt)
    if air_sep
        la = @sprintf("air : x%d", round(Int, gain))
        draw_text!(F, la, 10, nz - 7 * kt - 14; k=kt)
    end
    with_scale && colorbar_panel!(F, nx)
    kup > 1 && (F = repeat(F, inner=(kup, kup)))       # agrandissement des maillages grossiers
    push!(frames, F)
end
path = write_gif(joinpath(out, "ondes.gif"), frames, palette; delay_cs=6)
@printf("%s : %d images, de %.1f à %.0f µs après l'amorçage, couleurs ±%.3g Pa (symlog, seuil %g Pa)\n",
    path, length(frames), tsn[1] * 1e6, tsn[end] * 1e6, vmax, lin)
