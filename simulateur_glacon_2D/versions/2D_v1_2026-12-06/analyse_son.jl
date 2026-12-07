# Analyse des enregistrements de l'expérience (voir le protocole) : détection des craquements
# et énergies comparables au simulateur. Julia pur, aucune dépendance.
#
# Lancer :  julia analyse_son.jl liste.csv [dossier_sortie] [cas_reference]
#   liste.csv : une ligne par essai, colonnes  fichier,cas,t_immersion_s
#     fichier        chemin du WAV (relatif au dossier de liste.csv)
#     cas            nom du cas, par ex. cube2_m18 ou sphere_m25
#     t_immersion_s  instant d'immersion dans le fichier [s]
#   cas_reference : cas qui vaut 1 (défaut : cube2_m18)
# Sorties : essais.csv (une ligne par essai), craquements.csv (une ligne par craquement),
#           resume.csv (une ligne par cas : médianes et quartiles sur les répétitions).
using Printf, Statistics

# ---- lecture WAV (PCM 16/24/32 bits entiers, ou flottants 32 bits) -------------
function read_wav(path)
    io = open(path, "r")
    String(read(io, 4)) == "RIFF" || error("$path : pas un fichier WAV")
    read(io, UInt32); String(read(io, 4)) == "WAVE" || error("$path : pas un fichier WAVE")
    fmt = 1; nch = 1; fs = 48000; bits = 16; data = UInt8[]
    while !eof(io)
        id = String(read(io, 4)); sz = read(io, UInt32)
        if id == "fmt "
            b = read(io, sz)
            fmt = Int(reinterpret(UInt16, b[1:2])[1]); nch = Int(reinterpret(UInt16, b[3:4])[1])
            fs = Int(reinterpret(UInt32, b[5:8])[1]); bits = Int(reinterpret(UInt16, b[15:16])[1])
            fmt == 0xFFFE && (fmt = Int(reinterpret(UInt16, b[25:26])[1]))   # WAVE_FORMAT_EXTENSIBLE
        elseif id == "data"
            data = read(io, sz)
        else
            skip(io, sz + (sz % 2))
        end
    end
    close(io)
    nb = bits ÷ 8; n = length(data) ÷ (nb * nch)
    x = zeros(n)
    for k in 1:n, c in 1:nch
        o = ((k - 1) * nch + (c - 1)) * nb
        v = if fmt == 3 && bits == 32
            Float64(reinterpret(Float32, data[o+1:o+4])[1])
        elseif bits == 16
            reinterpret(Int16, data[o+1:o+2])[1] / 32768
        elseif bits == 24
            u = Int32(data[o+1]) | (Int32(data[o+2]) << 8) | (Int32(data[o+3]) << 16)
            (u >= 2^23 ? u - 2^24 : u) / 2^23
        elseif bits == 32
            reinterpret(Int32, data[o+1:o+4])[1] / 2^31
        else
            error("format non géré : $bits bits")
        end
        x[k] += v / nch
    end
    return x, fs
end

"""Passe-haut de Butterworth d'ordre 2 (filtre biquad)."""
function highpass(x, fs, fc)
    w = 2π * fc / fs; α = sin(w) / sqrt(2); c = cos(w)
    b0 = (1 + c) / 2; b1 = -(1 + c); b2 = b0; a0 = 1 + α; a1 = -2c; a2 = 1 - α
    y = similar(x); x1 = x2 = y1 = y2 = 0.0
    for n in eachindex(x)
        y[n] = (b0 * x[n] + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2) / a0
        x2, x1, y2, y1 = x1, x[n], y1, y[n]
    end
    return y
end

"""Craquements : enveloppe RMS (fenêtres de 0,5 ms) au-dessus de `k` fois le bruit de fond."""
function detect(y, fs, t0; k=6.0, gap=5e-3, avant=1.0)
    win = max(1, round(Int, 0.5e-3 * fs))
    nw = length(y) ÷ win
    env = [sqrt(mean(abs2, @view y[(i-1)*win+1:i*win])) for i in 1:nw]
    # bruit de fond : médiane de l'enveloppe sur la seconde qui précède l'immersion (ou tout le fichier)
    i0 = max(1, floor(Int, (t0 - avant) * fs / win)); i1 = max(i0 + 10, floor(Int, (t0 - 0.05) * fs / win))
    noise = i1 <= nw ? median(env[i0:min(i1, nw)]) : median(env)
    thr = k * noise
    ev = NamedTuple[]
    i = max(1, floor(Int, t0 * fs / win))
    ngap = round(Int, gap * fs / win)
    while i <= nw
        if env[i] > thr
            j = i; last = i
            while j <= nw && j - last <= ngap
                env[j] > thr && (last = j); j += 1
            end
            a = (i - 1) * win + 1; b = min(length(y), last * win)
            seg = @view y[a:b]
            push!(ev, (; t=(a - 1) / fs - t0, duree=(b - a + 1) / fs, pic=maximum(abs, seg),
                energie=sum(abs2, seg) / fs - noise^2 * (b - a + 1) / fs))
            i = last + 1
        else
            i += 1
        end
    end
    return ev, noise
end

# ---- programme principal ---------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    liste = ARGS[1]
    out = length(ARGS) >= 2 ? ARGS[2] : dirname(abspath(liste))
    ref = length(ARGS) >= 3 ? ARGS[3] : "cube2_m18"
    mkpath(out)
    lignes = [split(l, ",") for l in collect(eachline(liste))[2:end] if !isempty(strip(l))]
    essais = []
    open(joinpath(out, "craquements.csv"), "w") do io
        println(io, "fichier,cas,n,t_s,duree_ms,pic_dB,energie")
        for l in lignes
            f = joinpath(dirname(abspath(liste)), strip(l[1])); cas = strip(l[2]); t0 = parse(Float64, l[3])
            x, fs = read_wav(f)
            y = highpass(x, fs, 200.0)
            ev, noise = detect(y, fs, t0)
            for (n, e) in enumerate(ev)
                @printf(io, "%s,%s,%d,%.4f,%.2f,%.1f,%.4g\n", l[1], cas, n, e.t, 1e3e.duree, 20log10(e.pic / noise), e.energie)
            end
            E1 = isempty(ev) ? 0.0 : ev[1].energie
            E1s = isempty(ev) ? 0.0 : sum(e.energie for e in ev if e.t <= ev[1].t + 1.0)
            E10 = sum((e.energie for e in ev if e.t <= 10.0); init=0.0)
            push!(essais, (; fichier=l[1], cas, n=length(ev), t1=isempty(ev) ? Inf : ev[1].t, E1, E1s, E10))
        end
    end
    Eref = [e.E1s for e in essais if e.cas == ref]
    norm = isempty(Eref) ? 1.0 : median(Eref)
    isempty(Eref) && println("Attention : aucun essai du cas de référence « $ref » ; énergies non normalisées.")
    open(joinpath(out, "essais.csv"), "w") do io
        println(io, "fichier,cas,n_craquements,t_1er_s,E_1er,E_1s_apres_1er,E_10s,facteur_1s")
        for e in essais
            @printf(io, "%s,%s,%d,%.3f,%.4g,%.4g,%.4g,%.3f\n", e.fichier, e.cas, e.n, e.t1, e.E1, e.E1s, e.E10, e.E1s / norm)
        end
    end
    q(v, p) = isempty(v) ? NaN : quantile(v, p)
    open(joinpath(out, "resume.csv"), "w") do io
        println(io, "cas,essais,sans_craquement,t_1er_mediane_s,facteur_1s_mediane,facteur_1s_q25,facteur_1s_q75,facteur_10s_mediane")
        for cas in unique(e.cas for e in essais)
            es = [e for e in essais if e.cas == cas]
            ok = [e for e in es if e.n > 0]
            f1 = [e.E1s / norm for e in es]; f10 = [e.E10 / norm for e in es]
            @printf(io, "%s,%d,%d,%.2f,%.3f,%.3f,%.3f,%.3f\n", cas, length(es), length(es) - length(ok),
                q([e.t1 for e in ok], 0.5), q(f1, 0.5), q(f1, 0.25), q(f1, 0.75), q(f10, 0.5))
        end
    end
    print(read(joinpath(out, "resume.csv"), String))
end
