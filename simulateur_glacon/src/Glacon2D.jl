# =============================================================================
#  Glacon2D : simulateur 2D (déformation plane) du son émis par la fissuration
#  thermique d'un glaçon carré plongé dans un verre d'eau.
#  Version « fissure libre » : la trajectoire n'est pas imposée, elle émerge
#  d'un modèle d'endommagement par champ de phase.
#
#  Chaîne de calcul
#   1. Thermique : diffusion dans la glace, échange convectif (Robin) avec
#      l'eau et l'air, surface plafonnée à 0 °C (fusion).
#   2. Quasi-statique : élasticité avec déformation propre α ΔT et
#      endommagement par champ de phase AT1 (seuil élastique). Contrainte :
#      séparation volumique/déviatorique (Amor). Force motrice : énergie de
#      traction, seulement en dilatation -> pas de rupture en compression. Minimisation alternée : équilibre élastique (relaxation
#      dynamique amortie) <-> champ d (Gauss-Seidel projeté, irréversible).
#   3. Défaut déterministe : une bulle d'air circulaire (d = 1), donc sans
#      orientation privilégiée. On détecte l'amorçage quand la zone fissurée
#      grandit de façon instable.
#   4. Dynamique : élastodynamique en vitesse-déformation sur grille décalée
#      (Virieux) sur tout le domaine (glace, eau, verre, air). Le champ de
#      phase évolue à chaque pas : la fissure choisit seule sa direction, sa
#      vitesse, ses éventuelles bifurcations, et l'énergie élastique libérée
#      part en ondes.
#
#  Dépendances : bibliothèque standard Julia uniquement.
# =============================================================================
module Glacon2D

using Printf
using Base.Threads

export Params, run_simulation

const AIR = 1
const WATER = 2
const ICE = 3
const GLASS = 4

Base.@kwdef struct Params
    dx::Float64 = 0.25e-3          # pas d'espace [m]
    # --- géométrie -----------------------------------------------------------
    L_ice::Float64 = 0.03          # côté du glaçon [m]
    W_glass::Float64 = 0.06        # largeur intérieure du verre [m]
    H_glass::Float64 = 0.09        # hauteur intérieure du verre [m]
    e_glass::Float64 = 2.5e-3      # épaisseur de paroi [m]
    h_water::Float64 = 0.07        # hauteur d'eau [m]
    air_margin::Float64 = 0.012    # air autour du verre [m]
    scene::Symbol = :verre         # :verre (verre d'eau) ou :eau_infinie (glaçon immergé, bords absorbants)
    water_margin::Float64 = 0.02   # scène :eau_infinie : eau entre le glaçon et la couche absorbante [m]
    sponge::Int = 40               # couche absorbante [mailles]
    # --- glace ---------------------------------------------------------------
    rho_i::Float64 = 917.0
    E_i::Float64 = 9.3e9
    nu_i::Float64 = 0.33
    alpha_i::Float64 = 5.1e-5      # dilatation linéique [1/K]
    k_i::Float64 = 2.2             # conductivité [W/m/K]
    c_i::Float64 = 2050.0          # capacité thermique [J/kg/K]
    KIc::Float64 = 0.1e6           # ténacité [Pa √m] -> Gc = KIc²(1-ν²)/E
    l_pf::Float64 = 1.0e-3         # longueur interne du champ de phase [m]
    #   fixe la résistance en traction : σc = √(3 E Gc / (8 l)) ≈ 1,8 MPa ici
    k_res::Float64 = 1e-6          # rigidité résiduelle de la glace rompue
    # --- eau, verre, air -----------------------------------------------------
    rho_w::Float64 = 1000.0
    c_w::Float64 = 1480.0
    rho_g::Float64 = 2500.0
    E_g::Float64 = 70e9
    nu_g::Float64 = 0.22
    rho_a::Float64 = 1.2
    c_a::Float64 = 343.0
    # --- thermique -----------------------------------------------------------
    T_ice0::Float64 = -18.0        # [°C]
    T_water::Float64 = 20.0
    T_air::Float64 = 20.0
    h_w::Float64 = 800.0           # échange glace-eau [W/m²/K]
    h_a::Float64 = 10.0            # échange glace-air
    t_check::Float64 = 0.1         # intervalle des calculs quasi-statiques [s]
    t_max::Float64 = 60.0          # durée thermique maximale [s]
    # --- défaut déterministe : bulle d'air ----------------------------------
    r_bubble::Float64 = 0.75e-3    # rayon [m] ; 0 = pas de bulle
    bubble_pos::Tuple{Float64,Float64} = (0.0, 0.0)   # (x, z) depuis le centre du glaçon [m]
    growth_trigger::Float64 = 0.25 # croissance relative de la zone rompue qui signe l'amorçage
    # --- dynamique -----------------------------------------------------------
    t_dyn::Float64 = 300e-6        # durée simulée après l'amorçage [s]
    n_pf_sweeps::Int = 2           # balayages du champ de phase par pas de temps
    cfl::Float64 = 0.6
    nsnap::Int = 40                # instantanés sauvegardés
    trace_every::Int = 2
end

lame(E, ν) = (E * ν / ((1 + ν) * (1 - 2ν)), E / (2 * (1 + ν)))
bulk(E, ν) = E / (3 * (1 - 2ν))
Gc(p::Params) = p.KIc^2 * (1 - p.nu_i^2) / p.E_i
sigma_c(p::Params) = sqrt(3 * p.E_i * Gc(p) / (8 * p.l_pf))

# -----------------------------------------------------------------------------
#  Géométrie
# -----------------------------------------------------------------------------
struct Geometry
    nx::Int
    nz::Int
    mat::Matrix{Int}
    xc::Float64
    zc::Float64
    zw::Float64
    xg0::Float64
    xg1::Float64
    zg0::Float64
    zg1::Float64
end

function build_geometry(p::Params)
    p.scene == :eau_infinie && return build_geometry_infinite(p)
    dx = p.dx
    Wtot = p.W_glass + 2p.e_glass + 2p.air_margin
    zw_rel = p.e_glass + p.h_water
    ztop_ice_rel = zw_rel + (1 - p.rho_i / p.rho_w) * p.L_ice      # flottaison
    Htot = max(p.e_glass + p.H_glass, ztop_ice_rel) + 2p.air_margin
    nx = round(Int, Wtot / dx) + 2p.sponge
    nz = round(Int, Htot / dx) + 2p.sponge
    xg0 = p.sponge * dx + p.air_margin
    zg0 = p.sponge * dx + p.air_margin
    xg1 = xg0 + p.W_glass + 2p.e_glass
    zg1 = zg0 + p.e_glass + p.H_glass
    xin0 = xg0 + p.e_glass
    xin1 = xin0 + p.W_glass
    zin0 = zg0 + p.e_glass
    zw = zg0 + zw_rel
    xc = 0.5 * (xin0 + xin1)
    zc = zg0 + ztop_ice_rel - p.L_ice / 2
    mat = fill(AIR, nx, nz)
    for j in 1:nz, i in 1:nx
        x = (i - 0.5) * dx
        z = (j - 0.5) * dx
        if xg0 <= x <= xg1 && zg0 <= z <= zg1
            mat[i, j] = (xin0 <= x <= xin1 && z >= zin0) ? (z <= zw ? WATER : AIR) : GLASS
        end
        if abs(x - xc) <= p.L_ice / 2 && abs(z - zc) <= p.L_ice / 2
            mat[i, j] = ICE
        end
    end
    return Geometry(nx, nz, mat, xc, zc, zw, xg0, xg1, zg0, zg1)
end

"""Glaçon entièrement immergé au centre d'un domaine d'eau entouré d'une couche
absorbante : équivalent numérique d'un espace d'eau infini."""
function build_geometry_infinite(p::Params)
    dx = p.dx
    n = round(Int, (p.L_ice + 2p.water_margin) / dx) + 2p.sponge
    xc = zc = n * dx / 2
    mat = fill(WATER, n, n)
    for j in 1:n, i in 1:n
        x = (i - 0.5) * dx
        z = (j - 0.5) * dx
        if abs(x - xc) <= p.L_ice / 2 && abs(z - zc) <= p.L_ice / 2
            mat[i, j] = ICE
        end
    end
    # pas de verre ni de surface libre : champs fictifs aux bords du domaine
    return Geometry(n, n, mat, xc, zc, n * dx, 0.0, n * dx, 0.0, n * dx)
end

# -----------------------------------------------------------------------------
#  État sur une grille décalée
#   vx[i,j] en (i+½, j) ; vz[i,j] en (i, j+½) ;
#   exx, ezz, sxx, szz, d, H, eth en (i, j) ; exz, sxz en (i+½, j+½)
# -----------------------------------------------------------------------------
struct State
    nx::Int
    nz::Int
    bx::Matrix{Float64}
    bz::Matrix{Float64}
    K::Matrix{Float64}          # module de compressibilité 3D
    mu::Matrix{Float64}
    muxz::Matrix{Float64}
    ice::BitMatrix
    eth::Matrix{Float64}        # déformation thermique α ΔT (glace)
    d::Matrix{Float64}          # endommagement (glace)
    H::Matrix{Float64}          # histoire de ψ+ (irréversibilité)
    geff::Matrix{Float64}       # dégradation effective (1 en compression)
    vx::Matrix{Float64}
    vz::Matrix{Float64}
    exx::Matrix{Float64}
    ezz::Matrix{Float64}
    exz::Matrix{Float64}
    sxx::Matrix{Float64}
    szz::Matrix{Float64}
    sxz::Matrix{Float64}
    irng::UnitRange{Int}        # boîte englobant la glace
    jrng::UnitRange{Int}
end

harm4(a, b, c, d) = (a > 0 && b > 0 && c > 0 && d > 0) ? 4 / (1 / a + 1 / b + 1 / c + 1 / d) : 0.0

function State(ρ, K, μ, ice)
    nx, nz = size(ρ)
    bx = zeros(nx, nz)
    bz = zeros(nx, nz)
    muxz = zeros(nx, nz)
    for j in 1:nz, i in 1:nx-1
        bx[i, j] = 2 / (ρ[i, j] + ρ[i+1, j])
    end
    for j in 1:nz-1, i in 1:nx
        bz[i, j] = 2 / (ρ[i, j] + ρ[i, j+1])
    end
    for j in 1:nz-1, i in 1:nx-1
        muxz[i, j] = harm4(μ[i, j], μ[i+1, j], μ[i, j+1], μ[i+1, j+1])
    end
    idx = findall(ice)
    irng = max(2, minimum(I[1] for I in idx) - 1):min(nx - 1, maximum(I[1] for I in idx) + 1)
    jrng = max(2, minimum(I[2] for I in idx) - 1):min(nz - 1, maximum(I[2] for I in idx) + 1)
    z() = zeros(nx, nz)
    return State(nx, nz, bx, bz, copy(K), copy(μ), muxz, BitMatrix(ice), z(), z(), z(), ones(nx, nz),
        z(), z(), z(), z(), z(), z(), z(), z(), irng, jrng)
end

@inline gdeg(S::State, i, j, kres) = S.ice[i, j] ? (1 - S.d[i, j])^2 + kres : 1.0

function update_v!(S::State, c)
    vx, vz, sxx, szz, sxz = S.vx, S.vz, S.sxx, S.szz, S.sxz
    @threads for j in 2:S.nz-1
        @inbounds for i in 1:S.nx-1
            vx[i, j] += c * S.bx[i, j] * ((sxx[i+1, j] - sxx[i, j]) + (sxz[i, j] - sxz[i, j-1]))
        end
    end
    @threads for j in 1:S.nz-1
        @inbounds for i in 2:S.nx-1
            vz[i, j] += c * S.bz[i, j] * ((sxz[i, j] - sxz[i-1, j]) + (szz[i, j+1] - szz[i, j]))
        end
    end
end

function update_strain!(S::State, c)
    vx, vz = S.vx, S.vz
    @threads for j in 2:S.nz-1
        @inbounds for i in 2:S.nx-1
            S.exx[i, j] += c * (vx[i, j] - vx[i-1, j])
            S.ezz[i, j] += c * (vz[i, j] - vz[i, j-1])
        end
    end
    @threads for j in 1:S.nz-1
        @inbounds for i in 1:S.nx-1
            S.exz[i, j] += 0.5c * ((vx[i, j+1] - vx[i, j]) + (vz[i+1, j] - vz[i, j]))
        end
    end
end

function compute_stress!(S::State, kres)
    @threads for j in 2:S.nz-1
        @inbounds for i in 2:S.nx-1
            e = S.eth[i, j]
            tr3 = S.exx[i, j] + S.ezz[i, j] - 3e
            g = gdeg(S, i, j, kres)
            S.geff[i, j] = g
            # séparation volumique/déviatorique (Amor) : compression volumique intacte
            vol = tr3 >= 0 ? g * S.K[i, j] * tr3 : S.K[i, j] * tr3
            m2 = 2g * S.mu[i, j]
            S.sxx[i, j] = vol + m2 * (S.exx[i, j] - e - tr3 / 3)
            S.szz[i, j] = vol + m2 * (S.ezz[i, j] - e - tr3 / 3)
        end
    end
    @threads for j in 1:S.nz-1
        @inbounds for i in 1:S.nx-1
            m = S.muxz[i, j]
            if m > 0
                g = 0.25 * (S.geff[i, j] + S.geff[i+1, j] + S.geff[i, j+1] + S.geff[i+1, j+1])
                S.sxz[i, j] = 2m * g * S.exz[i, j]
            else
                S.sxz[i, j] = 0.0
            end
        end
    end
end

"""Force motrice de la rupture : énergie de traction de la séparation
volumique/déviatorique, comptée seulement en dilatation (trace de la
déformation élastique 3D > 0). La peau chaude, comprimée dans les trois
directions, ne s'endommage donc pas ; la contrainte (compute_stress!) reste
dérivée d'une énergie, ce qui garde le schéma stable."""
@inline function psi_plus(S::State, i, j)
    e = S.eth[i, j]
    tr3 = S.exx[i, j] + S.ezz[i, j] - 3e
    tr3 > 0 || return 0.0
    # cisaillement : seuls les coins intérieurs au solide portent une contrainte
    exzc = 0.0
    for (I, J) in ((i - 1, j - 1), (i, j - 1), (i - 1, j), (i, j))
        S.muxz[I, J] > 0 && (exzc += 0.25 * S.exz[I, J])
    end
    dxx = S.exx[i, j] - e - tr3 / 3
    dzz = S.ezz[i, j] - e - tr3 / 3
    dyy = -e - tr3 / 3
    return 0.5 * S.K[i, j] * tr3^2 + S.mu[i, j] * (dxx^2 + dzz^2 + dyy^2 + 2exzc^2)
end

function update_H!(S::State)
    @threads for j in S.jrng
        @inbounds for i in S.irng
            S.ice[i, j] || continue
            ψ = psi_plus(S, i, j)
            ψ > S.H[i, j] && (S.H[i, j] = ψ)
        end
    end
end

"""Balayages de Gauss-Seidel projetés (damier rouge/noir) pour le champ de
phase AT1. Retourne la variation maximale de d."""
function pf_sweeps!(S::State, p::Params, n)
    G = Gc(p)
    l = p.l_pf
    a = 3G / (8l)
    c = 3G * l / (4 * p.dx^2)
    d = S.d
    dmaxs = zeros(nthreads() * 8)
    for _ in 1:n
        for parity in 0:1
            @threads for j in S.jrng
                tid = threadid()
                @inbounds for i in S.irng
                    ((i + j) & 1 == parity && S.ice[i, j]) || continue
                    Σ = 0.0
                    nn = 0
                    for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                        if S.ice[i+di, j+dj]
                            Σ += d[i+di, j+dj]
                            nn += 1
                        end
                    end
                    h2 = 2S.H[i, j]
                    dn = (h2 - a + c * Σ) / (h2 + nn * c)
                    dn = clamp(dn, d[i, j], 1.0)       # irréversibilité
                    δ = dn - d[i, j]
                    if tid <= length(dmaxs) && δ > dmaxs[tid]
                        dmaxs[tid] = δ
                    end
                    d[i, j] = dn
                end
            end
        end
    end
    return maximum(dmaxs)
end

"""Relaxation dynamique amortie vers l'équilibre élastique (d figé)."""
function relax!(S::State, p::Params; tol=1e-7, maxit=40000)
    K = bulk(p.E_i, p.nu_i)
    _, μi = lame(p.E_i, p.nu_i)
    cp = sqrt((K + 4μi / 3) / p.rho_i)
    cs = sqrt(μi / p.rho_i)
    dt = 0.6 * p.dx / (cp * sqrt(2))
    c = dt / p.dx
    damp = 1 - 2π * cs / p.L_ice * dt
    ref = maximum(abs, S.eth) + 1e-12
    prev = copy(S.exx)
    it = 0
    compute_stress!(S, p.k_res)
    while it < maxit
        for _ in 1:200
            update_v!(S, c)
            S.vx .*= damp
            S.vz .*= damp
            update_strain!(S, c)
            compute_stress!(S, p.k_res)
        end
        it += 200
        ch = maximum(abs(S.exx[k] - prev[k]) for k in eachindex(prev))
        prev .= S.exx
        ch < tol * ref && break
    end
    return it
end

crack_area(S::State, p) = count(k -> S.ice[k] && S.d[k] > 0.5, eachindex(S.d)) * p.dx^2

"""Énergie de fissuration (fonctionnelle AT1) par unité d'épaisseur [J/m]."""
function fracture_energy(S::State, p::Params)
    G = Gc(p)
    l = p.l_pf
    dx = p.dx
    E = 0.0
    for j in S.jrng, i in S.irng
        S.ice[i, j] || continue
        gx = S.ice[i+1, j] ? (S.d[i+1, j] - S.d[i, j]) / dx : 0.0
        gz = S.ice[i, j+1] ? (S.d[i, j+1] - S.d[i, j]) / dx : 0.0
        E += 3G / (8l) * (S.d[i, j] + l^2 * (gx^2 + gz^2)) * dx^2
    end
    return E
end

# -----------------------------------------------------------------------------
#  Thermique (sur la boîte de la glace)
# -----------------------------------------------------------------------------
function thermal_step!(T, mat, p::Params, dt)
    Tn = copy(T)
    nx, nz = size(T)
    ρc = p.rho_i * p.c_i
    dx = p.dx
    @inbounds for j in 2:nz-1, i in 2:nx-1
        mat[i, j] == ICE || continue
        q = 0.0
        for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
            m = mat[i+di, j+dj]
            if m == ICE
                q += p.k_i * (T[i+di, j+dj] - T[i, j]) / dx^2
            elseif m == WATER
                q += p.h_w * (p.T_water - T[i, j]) / dx
            else
                q += p.h_a * (p.T_air - T[i, j]) / dx
            end
        end
        Tn[i, j] = min(T[i, j] + dt * q / ρc, 0.0)
    end
    T .= Tn
end

# -----------------------------------------------------------------------------
#  Simulation complète
# -----------------------------------------------------------------------------
function cerjan(nx, nz, nsp)
    w = ones(nx, nz)
    a = 0.015 * 40 / nsp
    for j in 1:nz, i in 1:nx
        dd = min(i - 1, nx - i, j - 1, nz - j)
        dd < nsp && (w[i, j] = exp(-(a * (nsp - dd))^2))
    end
    return w
end

writebin(path, A) = open(io -> write(io, Float32.(A)), path, "w")

function run_simulation(p::Params=Params(); outdir="output", verbose=true)
    mkpath(outdir)
    say(args...) = verbose && (println(args...); flush(stdout))
    g = build_geometry(p)
    say(@sprintf("Grille %d × %d (dx = %.2f mm), %d threads ; Gc = %.2f J/m², σc = %.2f MPa, l = %.2f mm",
        g.nx, g.nz, p.dx * 1e3, nthreads(), Gc(p), sigma_c(p) / 1e6, p.l_pf * 1e3))

    # ---------------- boîte de la glace : état quasi-statique ---------------
    idx = findall(==(ICE), g.mat)
    i0 = minimum(I[1] for I in idx) - 4
    i1 = maximum(I[1] for I in idx) + 4
    j0 = minimum(I[2] for I in idx) - 4
    j1 = maximum(I[2] for I in idx) + 4
    sub = g.mat[i0:i1, j0:j1]
    iceb = sub .== ICE
    Ki = bulk(p.E_i, p.nu_i)
    _, μi = lame(p.E_i, p.nu_i)
    B = State(fill(p.rho_i, size(sub)), ifelse.(iceb, Ki, 0.0), ifelse.(iceb, μi, 0.0), iceb)
    # bulle d'air : d = 1
    xb = g.xc + p.bubble_pos[1]
    zb = g.zc + p.bubble_pos[2]
    for j in axes(sub, 2), i in axes(sub, 1)
        iceb[i, j] || continue
        x = (i0 - 1 + i - 0.5) * p.dx
        z = (j0 - 1 + j - 0.5) * p.dx
        hypot(x - xb, z - zb) <= p.r_bubble && (B.d[i, j] = 1.0)
    end
    pf_sweeps!(B, p, 400)                      # profil régularisé de la bulle
    A_ref = max(crack_area(B, p), 4p.dx^2)
    T = fill(p.T_ice0, size(sub))

    dt_th = 0.2 * p.dx^2 * p.rho_i * p.c_i / p.k_i
    nsub = max(1, ceil(Int, p.t_check / dt_th))
    dt_th = p.t_check / nsub
    t_th = 0.0
    ψthr = 3Gc(p) / (16p.l_pf)                 # seuil AT1 sur ψ+
    initiated = false
    saved = nothing
    while t_th < p.t_max
        for _ in 1:nsub
            thermal_step!(T, sub, p, dt_th)
        end
        t_th += p.t_check
        @. B.eth = ifelse(iceb, p.alpha_i * (T - p.T_ice0), 0.0)
        relax!(B, p)
        # état d'équilibre avant toute évolution de d (point de départ dynamique)
        saved = (copy(B.exx), copy(B.ezz), copy(B.exz), copy(B.sxx), copy(B.szz), copy(B.sxz), copy(B.d), copy(B.H))
        # minimisation alternée tant que d évolue
        for k in 1:8
            update_H!(B)
            maximum(B.H) < ψthr && break
            δ = pf_sweeps!(B, p, 300)
            δ < 1e-4 && break
            relax!(B, p)
        end
        A = crack_area(B, p)
        verbose && @printf("  t = %5.2f s  Tmin = %6.2f °C  ψ+max/seuil = %5.2f  zone rompue = %.2f mm²\n",
            t_th, minimum(T[iceb]), maximum(B.H) / ψthr, A * 1e6)
        if A > (1 + p.growth_trigger) * A_ref
            initiated = true
            break
        end
        A_ref = max(A_ref, A)                  # croissance stable acceptée
    end
    if !initiated
        say(@sprintf("Pas d'amorçage instable après %.1f s", t_th))
        return nothing
    end
    say(@sprintf("Amorçage instable détecté à t = %.1f s : démarrage de la dynamique depuis l'équilibre de ce pas", t_th))
    B.exx .= saved[1]; B.ezz .= saved[2]; B.exz .= saved[3]
    B.sxx .= saved[4]; B.szz .= saved[5]; B.sxz .= saved[6]
    B.d .= saved[7]; B.H .= saved[8]

    # ---------------- domaine complet ---------------------------------------
    ρ = similar(g.mat, Float64); Kf = similar(ρ); μf = similar(ρ)
    Kg = bulk(p.E_g, p.nu_g); _, μg = lame(p.E_g, p.nu_g)
    for k in eachindex(g.mat)
        m = g.mat[k]
        ρ[k], Kf[k], μf[k] = m == AIR ? (p.rho_a, p.rho_a * p.c_a^2, 0.0) :
                             m == WATER ? (p.rho_w, p.rho_w * p.c_w^2, 0.0) :
                             m == ICE ? (p.rho_i, Ki, μi) : (p.rho_g, Kg, μg)
    end
    S = State(ρ, Kf, μf, g.mat .== ICE)
    # on ne transfère que l'état de la glace : dans la boîte quasi-statique, les
    # mailles hors glace sont du vide dont les déformations n'ont pas de sens
    for j in axes(sub, 2), i in axes(sub, 1)
        I, J = i0 - 1 + i, j0 - 1 + j
        if iceb[i, j]
            for (dst, src) in ((S.exx, B.exx), (S.ezz, B.ezz), (S.eth, B.eth), (S.d, B.d), (S.H, B.H))
                dst[I, J] = src[i, j]
            end
        end
        B.muxz[i, j] > 0 && (S.exz[I, J] = B.exz[i, j])
    end
    compute_stress!(S, p.k_res)
    sxx0 = copy(S.sxx); szz0 = copy(S.szz)
    d_init = copy(S.d)
    Efrac0 = fracture_energy(S, p)

    cmax = maximum(sqrt((Kf[k] + 4μf[k] / 3) / ρ[k]) for k in eachindex(ρ))
    dt = p.cfl * p.dx / (cmax * sqrt(2))
    nt = ceil(Int, p.t_dyn / dt)
    c = dt / p.dx
    say(@sprintf("Dynamique : dt = %.1f ns, %d pas (%.0f µs)", dt * 1e9, nt, p.t_dyn * 1e6))
    W = cerjan(g.nx, g.nz, p.sponge)
    pert(i, j) = -0.5 * ((S.sxx[i, j] - sxx0[i, j]) + (S.szz[i, j] - szz0[i, j]))
    peak = zeros(Float32, g.nx, g.nz)
    energy = zeros(Float32, g.nx, g.nz)
    snap_steps = Set(round.(Int, range(nt / p.nsnap, nt, length=p.nsnap)))
    snap_t = Float64[]
    nsn = 0
    mics = p.scene == :eau_infinie ?
           [("eau_face_1cm", g.xc + p.L_ice / 2 + 0.01, g.zc),
        ("eau_diagonale_1cm", g.xc + p.L_ice / 2 + 0.007, g.zc + p.L_ice / 2 + 0.007),
        ("eau_face_2cm", g.xc, g.zc - p.L_ice / 2 - 0.0195)] :
           [("eau_paroi", g.xg0 + p.e_glass + 3e-3, g.zg0 + p.e_glass + 0.02),
        ("eau_sous_glacon", g.xc, g.zc - p.L_ice / 2 - 0.01),
        ("air_cote_verre", g.xg0 - 6e-3, g.zg0 + 0.04),
        ("air_au_dessus", g.xc, g.zw + 0.01)]
    micI = [(floor(Int, x / p.dx) + 1, floor(Int, z / p.dx) + 1) for (_, x, z) in mics]
    traces = [Float64[] for _ in mics]
    ttr = Float64[]
    hist_t = Float64[]; hist_A = Float64[]
    nprog = max(1, nt ÷ 10)
    t0 = time()
    for it in 1:nt
        update_v!(S, c)
        update_strain!(S, c)
        compute_stress!(S, p.k_res)
        update_H!(S)
        pf_sweeps!(S, p, p.n_pf_sweeps)
        @threads for j in 1:g.nz
            @inbounds for i in 1:g.nx
                w = W[i, j]
                if w < 1
                    S.vx[i, j] *= w; S.vz[i, j] *= w
                    S.exx[i, j] *= w; S.ezz[i, j] *= w; S.exz[i, j] *= w
                end
                pp = pert(i, j)
                a = abs(pp)
                a > peak[i, j] && (peak[i, j] = a)
                energy[i, j] += pp^2 * dt
            end
        end
        tt = it * dt
        if it % p.trace_every == 0
            push!(ttr, tt)
            for (m, (i, j)) in enumerate(micI)
                push!(traces[m], pert(i, j))
            end
        end
        if it % 20 == 0
            push!(hist_t, tt); push!(hist_A, crack_area(S, p))
        end
        if it in snap_steps
            nsn += 1
            writebin(joinpath(outdir, @sprintf("snap_%02d.bin", nsn)), [pert(i, j) for i in 1:g.nx, j in 1:g.nz])
            writebin(joinpath(outdir, @sprintf("dmg_%02d.bin", nsn)), S.d)
            push!(snap_t, tt)
        end
        if verbose && it % nprog == 0
            @printf("  %3d %%  zone rompue %.1f mm²  (%.0f s)\n", round(Int, 100it / nt), crack_area(S, p) * 1e6, time() - t0)
            flush(stdout)
        end
    end
    Efrac = fracture_energy(S, p) - Efrac0
    Lcrack = Efrac / Gc(p)
    Aend = hist_A[end]
    k_stop = findfirst(>=(0.99 * Aend), hist_A)
    t_stop = hist_t[k_stop]
    say(@sprintf("Fissure : énergie de rupture %.3g J/m, longueur équivalente %.1f mm, arrêt vers %.0f µs",
        Efrac, Lcrack * 1e3, t_stop * 1e6))

    # ---------------- sorties -----------------------------------------------
    writebin(joinpath(outdir, "materiaux.bin"), g.mat)
    writebin(joinpath(outdir, "pic_pression.bin"), peak)
    writebin(joinpath(outdir, "energie_pression.bin"), energy)
    writebin(joinpath(outdir, "endommagement_final.bin"), S.d)
    writebin(joinpath(outdir, "endommagement_initial.bin"), d_init)
    writebin(joinpath(outdir, "temperature_glace.bin"), T)
    open(joinpath(outdir, "traces.csv"), "w") do io
        println(io, "t_s,", join(first.(mics), ","))
        for k in eachindex(ttr)
            println(io, ttr[k], ",", join((traces[m][k] for m in eachindex(mics)), ","))
        end
    end
    open(joinpath(outdir, "fissure.csv"), "w") do io
        println(io, "t_s,zone_rompue_m2")
        for k in eachindex(hist_t)
            println(io, hist_t[k], ",", hist_A[k])
        end
    end
    open(joinpath(outdir, "meta.txt"), "w") do io
        kv(k, v) = println(io, k, "=", v)
        kv("nx", g.nx); kv("nz", g.nz); kv("dx", p.dx)
        kv("box_i0", i0 - 1); kv("box_j0", j0 - 1); kv("box_nx", size(sub, 1)); kv("box_nz", size(sub, 2))
        kv("xc", g.xc); kv("zc", g.zc); kv("zw", g.zw); kv("L_ice", p.L_ice)
        kv("t_init_s", t_th); kv("Gc", Gc(p)); kv("sigma_c_MPa", sigma_c(p) / 1e6); kv("l_pf", p.l_pf)
        kv("r_bubble", p.r_bubble)
        kv("E_fracture_J_per_m", Efrac); kv("crack_length_equiv_m", Lcrack); kv("t_stop_s", t_stop)
        kv("peak_water_Pa", maximum(peak[g.mat.==WATER])); kv("peak_air_Pa", any(g.mat .== AIR) ? maximum(peak[g.mat.==AIR]) : 0.0)
        kv("dt", dt); kv("nt", nt); kv("t_end", nt * dt)
        kv("snap_times", join(snap_t, ";"))
        for (nm, x, z) in mics
            kv("mic_$(nm)", "$(x);$(z)")
        end
        kv("T_water", p.T_water); kv("T_ice0", p.T_ice0); kv("scene", p.scene)
    end
    say("Sorties écrites dans ", abspath(outdir))
    return (; g, Efrac, Lcrack, t_init=t_th, peak)
end

end # module
