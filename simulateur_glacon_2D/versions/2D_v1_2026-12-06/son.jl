# Transforme le signal d'un micro (hydrophone) simulé en fichiers audio WAV.
# Lancer :  julia son.jl [dossier_resultats] [nom_du_micro]
#   ex.   :  julia son.jl resultats/eau_complet eau_face_1cm
# Produit :
#   son_temps_reel_<micro>.wav : vitesse réelle, chaque événement placé à son instant
#                                (t = 1,0 s, 3,4 s, ...). Un événement dure ~60 µs simulées,
#                                on entend donc un « tic » bref.
#   son_ralenti_x<N>_<micro>.wav : chaque événement ralenti N fois (fréquences divisées
#                                par N : 50 kHz -> 50 Hz pour N = 1000), séparés par 0,5 s.
# Les amplitudes relatives entre événements sont conservées (normalisation commune).
using Printf

dir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "eau_complet")
mic = length(ARGS) >= 2 ? ARGS[2] : "eau_face_1cm"
const FS = 48_000
const SLOW = 1000

lines = readlines(joinpath(dir, "traces.csv"))
hdr = split(lines[1], ",")
col = findfirst(==(mic), hdr)
col === nothing && error("micro inconnu ; disponibles : " * join(hdr[4:end], ", "))
ev = Int[]; tev = Float64[]; tdyn = Float64[]; p = Float64[]
for l in lines[2:end]
    f = split(l, ",")
    push!(ev, parse(Int, f[1])); push!(tev, parse(Float64, f[2]))
    push!(tdyn, parse(Float64, f[3])); push!(p, parse(Float64, f[col]))
end
events = unique(ev)

"""Fenêtre de fin : la simulation s'arrête net après t_dyn, on évite un clic artificiel."""
function taper(x)
    n = length(x)
    m = max(1, n ÷ 5)
    y = copy(x)
    for k in 1:m
        y[n-m+k] *= 0.5 * (1 + cos(π * k / m))
    end
    return y
end

function write_wav(path, x::Vector{Float64}, fs)
    pk = maximum(abs, x)
    s = pk > 0 ? round.(Int16, clamp.(0.9 .* x ./ pk, -1, 1) .* 32767) : zeros(Int16, length(x))
    open(path, "w") do io
        n = length(s)
        write(io, b"RIFF", UInt32(36 + 2n), b"WAVE", b"fmt ", UInt32(16), UInt16(1), UInt16(1),
            UInt32(fs), UInt32(2fs), UInt16(2), UInt16(16), b"data", UInt32(2n))
        write(io, s)
    end
    return path
end

segs = Dict(e => (tev[findfirst(==(e), ev)], tdyn[ev.==e], taper(p[ev.==e] .- p[ev.==e][1])) for e in events)
peakPa = Dict(e => maximum(abs, segs[e][3]) for e in events)

# ---- vitesse réelle -----------------------------------------------------------
Tend = maximum(segs[e][1] for e in events) + 0.6
real = zeros(round(Int, Tend * FS))
cnt = zeros(length(real))
for e in events
    t0, td, x = segs[e]
    for k in eachindex(td)                      # moyenne par échantillon (anti-repliement simple)
        i = floor(Int, (t0 + td[k]) * FS) + 1
        real[i] += x[k]; cnt[i] += 1
    end
end
real ./= max.(cnt, 1)
p1 = write_wav(joinpath(dir, "son_temps_reel_$(mic).wav"), real, FS)

# ---- ralenti ---------------------------------------------------------------------
gap = zeros(FS ÷ 2)
slow = copy(gap)
for e in events
    _, td, x = segs[e]
    n = round(Int, td[end] * SLOW * FS)
    y = zeros(n)
    for i in 1:n                                 # interpolation linéaire
        t = (i - 1) / (FS * SLOW)
        k = searchsortedlast(td, t)
        y[i] = k < 1 ? 0.0 : k >= length(td) ? x[end] : x[k] + (x[k+1] - x[k]) * (t - td[k]) / (td[k+1] - td[k])
    end
    append!(slow, y, gap)
end
p2 = write_wav(joinpath(dir, "son_ralenti_x$(SLOW)_$(mic).wav"), slow, FS)

println(p1, " : ", @sprintf("%.2f s", length(real) / FS))
println(p2, " : ", @sprintf("%.2f s", length(slow) / FS))
for e in events
    @printf("événement %d à t = %.2f s : pic %.3g Pa au micro %s\n", e, segs[e][1], peakPa[e], mic)
end
