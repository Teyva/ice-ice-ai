# Écriture PNG minimale (bibliothèque standard + Zlib_jll livré avec Julia),
# cartes de couleurs et composition de panneaux. Aucun paquet externe.
module ImagePNG

using Zlib_jll

export write_png, colorize, overlay!, tile, colorbar, upscale

function zcompress(data::Vector{UInt8})
    bound = Ref{Culong}(ccall((:compressBound, libz), Culong, (Culong,), length(data)))
    out = Vector{UInt8}(undef, bound[])
    r = ccall((:compress2, libz), Cint, (Ptr{UInt8}, Ref{Culong}, Ptr{UInt8}, Culong, Cint),
        out, bound, data, length(data), 6)
    r == 0 || error("zlib compress2 : code $r")
    resize!(out, bound[])
end

crc(bytes) = UInt32(ccall((:crc32, libz), Culong, (Culong, Ptr{UInt8}, Cuint), 0, bytes, length(bytes)))

function chunk(io, typ::String, data::Vector{UInt8})
    write(io, hton(UInt32(length(data))))
    td = vcat(Vector{UInt8}(typ), data)
    write(io, td)
    write(io, hton(crc(td)))
end

"""img : tableau (3, largeur, hauteur) d'UInt8, ligne 1 = haut de l'image."""
function write_png(path, img::Array{UInt8,3})
    _, w, h = size(img)
    raw = UInt8[]
    sizehint!(raw, h * (3w + 1))
    for y in 1:h
        push!(raw, 0x00)
        for x in 1:w
            push!(raw, img[1, x, y], img[2, x, y], img[3, x, y])
        end
    end
    open(path, "w") do io
        write(io, UInt8[0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a])
        ihdr = vcat(reinterpret(UInt8, [hton(UInt32(w))]), reinterpret(UInt8, [hton(UInt32(h))]),
            UInt8[8, 2, 0, 0, 0])
        chunk(io, "IHDR", ihdr)
        chunk(io, "IDAT", zcompress(raw))
        chunk(io, "IEND", UInt8[])
    end
    return path
end

const CMAPS = Dict(
    :rdbu => [(0.02, 0.19, 0.38), (0.26, 0.58, 0.76), (0.97, 0.97, 0.97), (0.84, 0.38, 0.30), (0.40, 0.0, 0.12)],
    :magma => [(0.0, 0.0, 0.02), (0.32, 0.07, 0.49), (0.71, 0.21, 0.48), (0.98, 0.53, 0.38), (0.99, 0.99, 0.75)],
    :viridis => [(0.27, 0.0, 0.33), (0.23, 0.32, 0.55), (0.13, 0.57, 0.55), (0.37, 0.79, 0.38), (0.99, 0.91, 0.14)],
    :coolwarm => [(0.23, 0.30, 0.75), (0.55, 0.69, 1.0), (0.87, 0.87, 0.87), (0.96, 0.60, 0.48), (0.71, 0.02, 0.15)],
)

function cmap(name, t)
    c = CMAPS[name]
    t = clamp(t, 0.0, 1.0) * (length(c) - 1)
    k = min(floor(Int, t), length(c) - 2)
    f = t - k
    a, b = c[k+1], c[k+2]
    return ntuple(i -> round(UInt8, 255 * ((1 - f) * a[i] + f * b[i])), 3)
end

"""Champ A[i, j] (i = x, j = z vers le haut) -> image RGB.
scale = :lin, :log (valeurs > 0) ou :symlog (seuil linéaire `lin`)."""
function colorize(A; name=:viridis, vmin=minimum(A), vmax=maximum(A), scale=:lin, lin=1.0, mask=nothing)
    nx, nz = size(A)
    img = fill(0xff, 3, nx, nz)
    tf(v) = scale == :log ? (log10(max(v, vmin)) - log10(vmin)) / (log10(vmax) - log10(vmin)) :
            scale == :symlog ? begin
        s(x) = sign(x) * log10(1 + abs(x) / lin)
        (s(v) - s(vmin)) / (s(vmax) - s(vmin))
    end : (v - vmin) / (vmax - vmin)
    for j in 1:nz, i in 1:nx
        (mask === nothing || mask[i, j]) || continue
        col = cmap(name, tf(A[i, j]))
        y = nz - j + 1
        img[1, i, y], img[2, i, y], img[3, i, y] = col
    end
    return img
end

"""Trace en `color` les pixels où `edge[i, j]` est vrai (mêmes axes que colorize)."""
function overlay!(img, edge::AbstractMatrix{Bool}, color=(0x00, 0x00, 0x00))
    nx, nz = size(edge)
    for j in 1:nz, i in 1:nx
        edge[i, j] || continue
        y = nz - j + 1
        img[1, i, y], img[2, i, y], img[3, i, y] = color
    end
    return img
end

function upscale(img, k::Int)
    c, w, h = size(img)
    out = similar(img, c, k * w, k * h)
    for y in 1:k*h, x in 1:k*w
        out[:, x, y] = img[:, (x - 1) ÷ k + 1, (y - 1) ÷ k + 1]
    end
    return out
end

"""Juxtapose des images (même hauteur conseillée) sur `ncol` colonnes."""
function tile(imgs; ncol=length(imgs), gap=8)
    w = maximum(size(i, 2) for i in imgs)
    h = maximum(size(i, 3) for i in imgs)
    nrow = cld(length(imgs), ncol)
    out = fill(0xff, 3, ncol * w + (ncol + 1) * gap, nrow * h + (nrow + 1) * gap)
    for (k, im) in enumerate(imgs)
        r, c = divrem(k - 1, ncol)
        x0 = gap + c * (w + gap)
        y0 = gap + r * (h + gap)
        out[:, x0+1:x0+size(im, 2), y0+1:y0+size(im, 3)] = im
    end
    return out
end

"""Barre de couleur verticale (bas = vmin, haut = vmax)."""
function colorbar(name; h=300, w=24)
    img = fill(0xff, 3, w, h)
    for y in 1:h, x in 3:w-2
        img[:, x, y] .= cmap(name, (h - y) / (h - 1))
    end
    return img
end

end # module
