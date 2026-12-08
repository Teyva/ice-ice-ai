# GIF 3D des ondes : rendu volumique (émission-absorption) du champ de pression 3D
# écrit par cube3d.jl --ondes3d=dossier (ondes_XXX.vti, fissures_XXX.vti, glace.vti, instants.csv).
#   julia -t auto outils/ondes3d_gif.jl <dossier_ondes3d> [sortie.gif] [--taille=420] [--seuil=1000] [--rotation=60] [--coupe]
# Rouge = surpression, bleu = dépression (échelle symlog, seuil en Pa, défaut max_eau/20 ; échelles séparées eau/glace) ; glace en gris translucide ;
# fissures (d > 0,5) en magenta opaque. La caméra tourne lentement autour du glaçon (--rotation degrés au total).
# --coupe : n'affiche que la moitié avant du volume d'eau (on voit l'intérieur et le glaçon).
using Printf, Base.Threads
include(joinpath(@__DIR__, "..", "src", "ImageGIF.jl"))
include(joinpath(@__DIR__, "..", "src", "Police.jl"))
using .ImageGIF, .Police

pos = filter(a -> !startswith(a, "--"), ARGS)
dir = pos[1]
out = length(pos) >= 2 ? pos[2] : joinpath(dir, "ondes_3d.gif")
opt(n, d) = (a = findfirst(s -> startswith(s, "--$n="), ARGS); a === nothing ? d : parse(Float64, split(ARGS[a], "=")[2]))
W = round(Int, opt("taille", 480))
rot_tot = opt("rotation", 60.0)
coupe = "--coupe" in ARGS

"""Lit un .vti écrit par Glacon3D (binaire « appended » brut). Retourne (Dict nom => tableau 3D, origine, pas)."""
function read_vti(path)
    raw = read(path)
    i = findfirst(b"<AppendedData", raw)[end]
    us = findnext(==(UInt8('_')), raw, i) + 1
    head = String(raw[1:us-1])
    ext = parse.(Int, split(match(r"WholeExtent=\"([^\"]+)\"", head)[1]))
    sz = (ext[2] + 1, ext[4] + 1, ext[6] + 1)
    org = parse.(Float64, split(match(r"Origin=\"([^\"]+)\"", head)[1]))
    sp = parse(Float64, split(match(r"Spacing=\"([^\"]+)\"", head)[1])[1])
    F = Dict{String,Array{Float32,3}}()
    for m in eachmatch(r"Name=\"([^\"]+)\" format=\"appended\" offset=\"(\d+)\"", head)
        o = us + parse(Int, m[2])
        nb = reinterpret(UInt64, raw[o:o+7])[1]
        F[m[1]] = reshape(copy(reinterpret(Float32, raw[o+8:o+7+Int(nb)])), sz)
    end
    return F, org, sp
end

files = sort(filter(f -> occursin(r"^ondes_\d+\.vti$", f), readdir(dir)))
isempty(files) && error("aucun ondes_XXX.vti dans $dir")
inst = Dict{Int,Float64}()
if isfile(joinpath(dir, "instants.csv"))
    for l in eachline(joinpath(dir, "instants.csv"))
        c = split(l, ",")
        length(c) >= 4 && tryparse(Int, c[1]) !== nothing && (inst[parse(Int, c[1])] = parse(Float64, c[4]))
    end
end
G, gorg, gsp = read_vti(joinpath(dir, "glace.vti"))
ice = G["glace"] .> 0.5f0
n = size(ice, 1)

# échelle de couleur : symlog, deux échelles séparées (99,9e centile de |p| sur un échantillon des images) :
#  - eau : les ondes y valent quelques kPa à quelques dizaines de kPa ;
#  - glace : le champ y contient les contraintes résiduelles (MPa), qui écraseraient l'échelle de l'eau.
# Seuil symlog (Pa) par défaut = max_eau / 20 (--seuil pour l'imposer).
println("Lecture des $(length(files)) images…")
smp_e = Float32[]; smp_g = Float32[]
for f in files[1:max(1, length(files) ÷ 8):end]
    P = read_vti(joinpath(dir, f))[1]["pression_Pa"]
    append!(smp_e, abs.(P[.!ice][1:7:end])); append!(smp_g, abs.(P[ice][1:7:end]))
end
pct(v, f) = Float64(sort(v)[clamp(round(Int, f * length(v)), 1, length(v))])
vmax = pct(smp_e, 0.999)
lin = opt("seuil", vmax / 20)
vmax = max(vmax, 10lin)
smax = log10(1 + vmax / lin)
vmax_g = max(pct(smp_g, 0.995), 10lin)
smax_g = log10(1 + vmax_g / lin)
@printf("Échelle eau ±%.3g Pa, glace ±%.3g Pa (symlog, seuil %.0f Pa)\n", vmax, vmax_g, lin)

# couleur d'une pression : bleu (-) / blanc / rouge (+)
@inline function pcol(t)            # t dans [-1, 1]
    a = min(1.0, 1.8abs(t))
    t >= 0 ? (1.0, 1 - 0.85a, 1 - 0.9a) : (1 - 0.9a, 1 - 0.75a, 1.0)
end

function render(P, D, dorg, θ, φ, ice, gorg, gsp, smax, smax_g, lin, coupe, W, n)
    slog(x) = sign(x) * log10(1 + abs(x) / lin)
    img = Array{NTuple{3,Float64}}(undef, W, W)
    c = (n + 1) / 2
    # caméra orthographique : direction de visée e3, axes écran e1 (droite), e2 (haut)
    e3 = (cos(φ) * cos(θ), cos(φ) * sin(θ), sin(φ))
    e1 = (-sin(θ), cos(θ), 0.0)
    e2 = (e3[2] * e1[3] - e3[3] * e1[2], e3[3] * e1[1] - e3[1] * e1[3], e3[1] * e1[2] - e3[2] * e1[1])
    half = 0.5 * n * sqrt(3) * 0.62          # champ de vue (en mailles)
    nd = round(Int, n * 1.8)
    ds = 2half / (nd - 1) * 1.6
    dofs = round.(Int, (dorg .- gorg) ./ gsp)        # décalage de la boîte des fissures dans la grille
    @threads for py in 1:W
        for px in 1:W
            u = (px - (W + 1) / 2) / (W / 2) * half
            v = ((W + 1) / 2 - py) / (W / 2) * half
            R = 0.0; Gc = 0.0; B = 0.0; T = 1.0
            for s in 1:nd                                 # de l'avant (côté caméra) vers l'arrière
                w = (nd / 2 - s) * ds
                x = c + u * e1[1] + v * e2[1] + w * e3[1]
                y = c + u * e1[2] + v * e2[2] + w * e3[2]
                z = c + u * e1[3] + v * e2[3] + w * e3[3]
                (1 <= x <= n && 1 <= y <= n && 1 <= z <= n) || continue
                i = round(Int, x); j = round(Int, y); k = round(Int, z)
                # fissure
                di, dj, dk = i - dofs[1], j - dofs[2], k - dofs[3]
                if 1 <= di <= size(D, 1) && 1 <= dj <= size(D, 2) && 1 <= dk <= size(D, 3) && @inbounds(D[di, dj, dk]) > 0.5f0
                    α = 0.9
                    R += T * α * 1.0; Gc += T * α * 0.0; B += T * α * 1.0; T *= 1 - α
                elseif @inbounds ice[i, j, k]
                    α = 0.06
                    R += T * α * 0.85; Gc += T * α * 0.9; B += T * α * 0.95; T *= 1 - α
                    p = @inbounds P[i, j, k]
                    t = clamp(slog(p) / smax_g, -1.0, 1.0)
                    a = 0.05 * abs(t)^1.5
                    col = pcol(t)
                    R += T * a * col[1]; Gc += T * a * col[2]; B += T * a * col[3]; T *= 1 - a
                else
                    (coupe && w > 0 && y > c) && continue      # moitié avant de l'eau retirée
                    p = @inbounds P[i, j, k]
                    t = clamp(slog(p) / smax, -1.0, 1.0)
                    a = 0.3 * clamp((abs(t) - 0.5) / 0.5, 0.0, 1.0)^2   # zone morte : le champ diffus (quelques kPa) reste transparent
                    col = pcol(t)
                    R += 3T * a * col[1]; Gc += 3T * a * col[2]; B += 3T * a * col[3]; T *= 1 - a
                end
                T < 0.02 && break
            end
            bg = 0.22                                     # fond gris foncé
            img[px, py] = (R + T * bg, Gc + T * bg, B + T * bg)
        end
    end
    return img
end

imgs = Matrix{NTuple{3,Float64}}[]
labels = String[]
nf = length(files)
for (q, f) in enumerate(files)
    k = parse(Int, match(r"(\d+)", f)[1])
    P = read_vti(joinpath(dir, f))[1]["pression_Pa"]
    fd = joinpath(dir, @sprintf("fissures_%03d.vti", k))
    D, dorg = isfile(fd) ? begin
        X, o, _ = read_vti(fd); (X["d"], o)
    end : (zeros(Float32, 1, 1, 1), gorg)
    θ = deg2rad(35 + rot_tot * (q - 1) / max(1, nf - 1)); φ = deg2rad(25)
    push!(imgs, render(P, D, dorg, θ, φ, ice, gorg, gsp, smax, smax_g, lin, coupe, W, n))
    tt = get(inst, k, NaN)
    push!(labels, isnan(tt) ? @sprintf("image %d", k) : @sprintf("t = %.1f us apres l'amorcage", tt * 1e6))
    @printf("  image %d/%d\n", q, nf); flush(stdout)
end

# ---- palette adaptée (coupe médiane sur tous les pixels), 252 couleurs + noir, blanc ----
q8(x) = clamp(round(Int, x * 255), 0, 255)
pix = NTuple{3,Int}[]
for im in imgs, y in 1:3:W, x in 1:3:W
    r, g, b = im[x, y]; push!(pix, (q8(r), q8(g), q8(b)))
end
boxes = [pix]
while length(boxes) < 252
    kk = argmax([length(b) <= 1 ? -1 : maximum(maximum(p[c] for p in b) - minimum(p[c] for p in b) for c in 1:3) for b in boxes])
    b = boxes[kk]; length(b) <= 1 && break
    c = argmax([maximum(p[c] for p in b) - minimum(p[c] for p in b) for c in 1:3])
    sort!(b; by=p -> p[c]); h = length(b) ÷ 2
    boxes[kk] = b[1:h]; push!(boxes, b[h+1:end])
end
palette = [(UInt8(round(Int, sum(p[1] for p in b) / length(b))), UInt8(round(Int, sum(p[2] for p in b) / length(b))), UInt8(round(Int, sum(p[3] for p in b) / length(b)))) for b in boxes if !isempty(b)]
push!(palette, (0x00, 0x00, 0x00), (0xff, 0xff, 0xff))
while length(palette) < 256; push!(palette, (0x00, 0x00, 0x00)); end
INK = UInt8(length(boxes)); BGW = UInt8(length(boxes) + 1)
lut = Dict{NTuple{3,Int},UInt8}()
function nearest(r, g, b)
    key = (r >> 2, g >> 2, b >> 2)
    get!(lut, key) do
        best = 0; bd = typemax(Int)
        for (m, (pr, pg, pb)) in enumerate(palette[1:length(boxes)])
            d = (Int(pr) - r)^2 + (Int(pg) - g)^2 + (Int(pb) - b)^2
            d < bd && (bd = d; best = m - 1)
        end
        UInt8(best)
    end
end
kt = W >= 400 ? 2 : 1
frames = Matrix{UInt8}[]
for (im, lab) in zip(imgs, labels)
    Fr = fill(BGW, W, W + 30 * kt + 10)
    for y in 1:W, x in 1:W
        r, g, b = im[x, y]; Fr[x, y] = nearest(q8(r), q8(g), q8(b))
    end
    draw_text!(Fr, lab, 8, W + 4; k=kt, ink=INK)
    draw_text!(Fr, "rouge = surpression, bleu = depression", 8, W + 6 + 10kt; k=kt, ink=INK)
    draw_text!(Fr, @sprintf("max : eau %.0f kPa, glace %.1f MPa", vmax / 1e3, vmax_g / 1e6), 8, W + 8 + 20kt; k=kt, ink=INK)
    push!(frames, Fr)
end
write_gif(out, frames, palette; delay_cs=10)
println("GIF écrit : ", abspath(out))
