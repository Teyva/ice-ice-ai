# Écriture de GIF animés en Julia pur (encodeur LZW maison, aucune dépendance).
module ImageGIF

export write_gif

mutable struct BitWriter
    buf::Vector{UInt8}
    acc::UInt32
    nbits::Int
end
BitWriter() = BitWriter(UInt8[], 0, 0)

function putcode!(w::BitWriter, code::Int, size::Int)
    w.acc |= UInt32(code) << w.nbits
    w.nbits += size
    while w.nbits >= 8
        push!(w.buf, UInt8(w.acc & 0xff))
        w.acc >>= 8
        w.nbits -= 8
    end
end

function flush!(w::BitWriter)
    w.nbits > 0 && push!(w.buf, UInt8(w.acc & 0xff))
    w.acc = 0
    w.nbits = 0
end

"""Compression LZW au format GIF (taille de code minimale 8)."""
function lzw(pixels::AbstractVector{UInt8})
    clear, eoi = 256, 257
    w = BitWriter()
    dict = Dict{Tuple{Int,UInt8},Int}()
    size = 9
    nxt = 258
    putcode!(w, clear, size)
    prefix = Int(pixels[1])
    @inbounds for k in 2:length(pixels)
        c = pixels[k]
        code = get(dict, (prefix, c), -1)
        if code >= 0
            prefix = code
        else
            putcode!(w, prefix, size)
            if nxt < 4096
                dict[(prefix, c)] = nxt
                nxt == (1 << size) && (size += 1)
                nxt += 1
            else
                putcode!(w, clear, size)
                empty!(dict)
                size = 9
                nxt = 258
            end
            prefix = Int(c)
        end
    end
    putcode!(w, prefix, size)
    putcode!(w, eoi, size)
    flush!(w)
    return w.buf
end

le16(x) = UInt8[x & 0xff, (x >> 8) & 0xff]

"""
    write_gif(path, frames, palette; delay_cs=6)

frames : vecteur de matrices d'indices UInt8 (largeur × hauteur, ligne 1 = haut) ;
palette : vecteur de 256 triplets (r, g, b) UInt8 ; delay_cs : délai entre images
en centièmes de seconde. L'animation boucle indéfiniment.
"""
function write_gif(path, frames::Vector{<:AbstractMatrix{UInt8}}, palette; delay_cs=6)
    w, h = size(frames[1])
    length(palette) == 256 || error("la palette doit avoir 256 couleurs")
    open(path, "w") do io
        write(io, b"GIF89a", le16(w), le16(h), UInt8[0xf7, 0x00, 0x00])   # palette globale 256
        for (r, g, b) in palette
            write(io, UInt8[r, g, b])
        end
        # boucle infinie (extension NETSCAPE2.0)
        write(io, UInt8[0x21, 0xff, 0x0b], b"NETSCAPE2.0", UInt8[0x03, 0x01, 0x00, 0x00, 0x00])
        for F in frames
            write(io, UInt8[0x21, 0xf9, 0x04, 0x04], le16(delay_cs), UInt8[0x00, 0x00])
            write(io, UInt8[0x2c], le16(0), le16(0), le16(w), le16(h), UInt8[0x00])
            write(io, UInt8(8))
            data = lzw(vec(F))                   # x le plus rapide : ligne par ligne
            for k in 1:255:length(data)
                blk = data[k:min(k + 254, end)]
                write(io, UInt8(length(blk)), blk)
            end
            write(io, UInt8(0x00))
        end
        write(io, UInt8(0x3b))
    end
    return path
end

end # module
