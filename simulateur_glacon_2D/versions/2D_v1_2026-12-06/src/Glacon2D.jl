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
    driving::Symbol = :hybride     # force motrice : :hybride (défaut), :energie ou :rankine
    gate_frac::Float64 = 0.5       # :hybride : traction principale minimale, en fraction de σc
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
    t_max::Float64 = 30.0          # durée thermique maximale [s]
    # --- défaut déterministe : bulle d'air ----------------------------------
    r_bubble::Float64 = 0.75e-3    # rayon [m] ; 0 = pas de bulle
    bubble_pos::Tuple{Float64,Float64} = (0.0, 0.0)   # (x, z) depuis le centre du glaçon [m]
    growth_area::Float64 = 1.0e-6  # croissance de la zone rompue [m²] qui signe un amorçage instable
    # --- mode de simulation --------------------------------------------------
    mode::Symbol = :simple         # :simple (premier événement) ou :complet (enchaînement)
    max_events::Int = 8            # mode :complet : nombre maximal d'événements
    relax_tol::Float64 = 1e-6      # tolérance de l'équilibre quasi-statique
    # --- amortissement (Kelvin-Voigt, facteur de qualité Q à f_ref) ---------
    damping::Bool = true           # false -> aucun amortissement interne
    f_ref::Float64 = 50e3          # fréquence de référence des Q [Hz]
    Q_ice::Float64 = 300.0         # frottement interne de la glace près de 0 °C
    Q_glass::Float64 = 1000.0      # verre sodocalcique (facteur de perte ~1e-3)
    Q_water::Float64 = 1.0e6       # viscosité de l'eau (absorption classique)
    Q_air::Float64 = 3000.0        # absorption de l'air
    # --- dynamique -----------------------------------------------------------
    t_dyn::Float64 = 300e-6        # durée simulée après chaque amorçage [s]
    n_pf_sweeps::Int = 2           # balayages du champ de phase par pas de temps
    cfl::Float64 = 0.6
    nsnap::Int = 40                # instantanés sauvegardés
    trace_every::Int = 2
    # --- optimisation de forme (scène :eau_infinie) ---------------------------
    ice_mask::Union{Nothing,Matrix{Bool}} = nothing  # glace/eau dans la zone de conception, à la résolution dx
    design_size::Float64 = 0.04    # côté de la zone de conception carrée [m]
    ring_R::Float64 = 0.0          # rayon du cercle de micros [m] ; 0 = pas de cercle
    defect_mask::Union{Nothing,Matrix{Bool}} = nothing   # mailles pré-endommagées (d = 1), même grille que ice_mask
    write_outputs::Bool = true     # false : aucun fichier écrit (évaluations rapides)
end

lame(E, ν) = (E * ν / ((1 + ν) * (1 - 2ν)), E / (2 * (1 + ν)))
bulk(E, ν) = E / (3 * (1 - 2ν))
Gc(p::Params) = p.KIc^2 * (1 - p.nu_i^2) / p.E_i
sigma_c(p::Params) = sqrt(3 * p.E_i * Gc(p) / (8 * p.l_pf))
dmode(p::Params) = p.driving == :rankine ? 1 : p.driving == :energie ? 2 : 3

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
    half = p.ice_mask === nothing ? p.L_ice / 2 + p.water_margin :
           max(p.design_size / 2 + p.water_margin, p.ring_R + 3e-3)
    half = max(half, p.ring_R + 3e-3)
    n = 2round(Int, half / dx) + 2p.sponge
    xc = zc = n * dx / 2
    mat = fill(WATER, n, n)
    if p.ice_mask === nothing
        for j in 1:n, i in 1:n
            x = (i - 0.5) * dx
            z = (j - 0.5) * dx
            if abs(x - xc) <= p.L_ice / 2 && abs(z - zc) <= p.L_ice / 2
                mat[i, j] = ICE
            end
        end
    else
        m = size(p.ice_mask, 1)            # masque m × m centré, à la résolution dx
        o = n ÷ 2 - m ÷ 2
        for j in 1:m, i in 1:m
            p.ice_mask[i, j] && (mat[o+i, o+j] = ICE)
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
    # amortissement visqueux (Kelvin-Voigt) : σ_v = ηK tr(ε̇) I + 2ημ dev(ε̇)
    etaK::Matrix{Float64}
    etamu::Matrix{Float64}
    etamuxz::Matrix{Float64}
    rxx::Matrix{Float64}        # différences de vitesse (ε̇ · dx) du dernier pas
    rzz::Matrix{Float64}
    rxz::Matrix{Float64}
    dxinv::Float64
    visc::Bool
    irng::UnitRange{Int}        # boîte englobant la glace
    jrng::UnitRange{Int}
end

harm4(a, b, c, d) = (a > 0 && b > 0 && c > 0 && d > 0) ? 4 / (1 / a + 1 / b + 1 / c + 1 / d) : 0.0

function State(ρ, K, μ, ice; dx=1.0, etaK=nothing, etamu=nothing)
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
    visc = etaK !== nothing
    eK = visc ? copy(etaK) : z()
    eμ = visc ? copy(etamu) : z()
    eμxz = z()
    if visc
        for j in 1:nz-1, i in 1:nx-1
            eμxz[i, j] = harm4(eμ[i, j], eμ[i+1, j], eμ[i, j+1], eμ[i+1, j+1])
        end
    end
    return State(nx, nz, bx, bz, copy(K), copy(μ), muxz, BitMatrix(ice), z(), z(), z(), ones(nx, nz),
        z(), z(), z(), z(), z(), z(), z(), z(), eK, eμ, eμxz, z(), z(), z(), 1 / dx, visc, irng, jrng)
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
            ax = vx[i, j] - vx[i-1, j]
            az = vz[i, j] - vz[i, j-1]
            S.exx[i, j] += c * ax
            S.ezz[i, j] += c * az
            S.rxx[i, j] = ax
            S.rzz[i, j] = az
        end
    end
    @threads for j in 1:S.nz-1
        @inbounds for i in 1:S.nx-1
            a = 0.5 * ((vx[i, j+1] - vx[i, j]) + (vz[i+1, j] - vz[i, j]))
            S.exz[i, j] += c * a
            S.rxz[i, j] = a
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
            if S.visc
                rx = S.rxx[i, j] * S.dxinv
                rz = S.rzz[i, j] * S.dxinv
                tr = rx + rz
                vv = g * S.etaK[i, j] * tr
                m2v = 2g * S.etamu[i, j]
                S.sxx[i, j] += vv + m2v * (rx - tr / 3)
                S.szz[i, j] += vv + m2v * (rz - tr / 3)
            end
        end
    end
    @threads for j in 1:S.nz-1
        @inbounds for i in 1:S.nx-1
            m = S.muxz[i, j]
            if m > 0
                g = 0.25 * (S.geff[i, j] + S.geff[i+1, j] + S.geff[i, j+1] + S.geff[i+1, j+1])
                S.sxz[i, j] = 2g * (m * S.exz[i, j] + (S.visc ? S.etamuxz[i, j] * S.rxz[i, j] * S.dxinv : 0.0))
            else
                S.sxz[i, j] = 0.0
            end
        end
    end
end

"""Force motrice de la rupture ψ+.
- `:hybride` (défaut) : énergie de traction (séparation d'Amor, en dilatation),
  mais seulement là où la contrainte principale dans le plan σ̄1 dépasse
  `gate_frac`·σc. On garde des fissures nettes (critère énergétique) sans
  endommager la sous-couche chaude où seule la contrainte hors plan est forte.
- `:energie` : énergie de traction seule (peut décoller la peau).
- `:rankine` : <σ̄1>²/(2E) (zones endommagées plus diffuses).
La contrainte (compute_stress!) ne dépend pas de ce choix."""
@inline function psi_plus(S::State, i, j, mode::Int, gate::Float64)
    e = S.eth[i, j]
    tr3 = S.exx[i, j] + S.ezz[i, j] - 3e
    exzc = 0.0
    for (I, J) in ((i - 1, j - 1), (i, j - 1), (i - 1, j), (i, j))
        S.muxz[I, J] > 0 && (exzc += 0.25 * S.exz[I, J])
    end
    dxx = S.exx[i, j] - e - tr3 / 3
    dzz = S.ezz[i, j] - e - tr3 / 3
    K = S.K[i, j]; μ = S.mu[i, j]
    sx = K * tr3 + 2μ * dxx
    sz = K * tr3 + 2μ * dzz
    txz = 2μ * exzc
    s1 = 0.5 * (sx + sz) + sqrt((0.5 * (sx - sz))^2 + txz^2)
    if mode == 1                                   # :rankine
        E = 9K * μ / (3K + μ)
        return s1 > 0 ? s1^2 / (2E) : 0.0
    end
    tr3 > 0 || return 0.0
    mode == 3 && s1 < gate && return 0.0           # :hybride : il faut une vraie traction dans le plan
    dyy = -e - tr3 / 3
    return 0.5 * K * tr3^2 + μ * (dxx^2 + dzz^2 + dyy^2 + 2exzc^2)
end

function update_H!(S::State, mode::Int, gate::Float64)
    @threads for j in S.jrng
        @inbounds for i in S.irng
            S.ice[i, j] || continue
            ψ = psi_plus(S, i, j, mode, gate)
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
        # convergence mesurée sur la glace intacte : dans les mailles rompues (rigidité
        # résiduelle ~1e-6) la déformation dérive lentement sans porter de contrainte
        ch = 0.0
        @inbounds for k in eachindex(prev)
            (S.ice[k] && S.d[k] < 0.5) && (ch = max(ch, abs(S.exx[k] - prev[k])))
        end
        prev .= S.exx
        ch < tol * ref && break
    end
    return it
end

crack_area(S::State, p) = count(k -> S.ice[k] && S.d[k] > 0.5, eachindex(S.d)) * p.dx^2

"""Énergie élastique de la glace par unité d'épaisseur [J/m] (séparation d'Amor, déformation plane)."""
function elastic_energy(S::State, kres, dx)
    W = 0.0
    for j in 2:S.nz-1, i in 2:S.nx-1
        S.ice[i, j] || continue
        e = S.eth[i, j]
        tr3 = S.exx[i, j] + S.ezz[i, j] - 3e
        g = gdeg(S, i, j, kres)
        dxx = S.exx[i, j] - e - tr3 / 3; dzz = S.ezz[i, j] - e - tr3 / 3; dyy = -e - tr3 / 3
        W += ((tr3 >= 0 ? g : 1.0) * 0.5 * S.K[i, j] * tr3^2 + g * S.mu[i, j] * (dxx^2 + dzz^2 + dyy^2)) * dx^2
    end
    for j in 1:S.nz-1, i in 1:S.nx-1
        m = S.muxz[i, j]
        m > 0 || continue
        g = 0.25 * (gdeg(S, i, j, kres) + gdeg(S, i + 1, j, kres) + gdeg(S, i, j + 1, kres) + gdeg(S, i + 1, j + 1, kres))
        W += g * 2m * S.exz[i, j]^2 * dx^2
    end
    return W
end

"""Énergie cinétique [J/m] des mailles où `sel[i,j]` est vrai (vitesses ramenées au centre)."""
function kinetic_energy(S::State, sel, dx)
    Ek = 0.0
    for j in 2:S.nz-1, i in 2:S.nx-1
        sel[i, j] || continue
        vx = 0.5 * (S.vx[i-1, j] + S.vx[i, j]); vz = 0.5 * (S.vz[i, j-1] + S.vz[i, j])
        ρ = 0.25 * (1 / S.bx[i-1, j] + 1 / S.bx[i, j] + 1 / S.bz[i, j-1] + 1 / S.bz[i, j])
        Ek += 0.5ρ * (vx^2 + vz^2) * dx^2
    end
    return Ek
end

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

"""Perturbation de pression p' = -½ Δ(σxx + σzz) par rapport à l'état initial."""
@inline pertf(S, sxx0, szz0, i, j) = @inbounds -0.5 * ((S.sxx[i, j] - sxx0[i, j]) + (S.szz[i, j] - szz0[i, j]))

"""Matériaux du domaine complet (+ viscosités si l'amortissement est actif)."""
function full_materials(p::Params, mat)
    Ki = bulk(p.E_i, p.nu_i); _, μi = lame(p.E_i, p.nu_i)
    Kg = bulk(p.E_g, p.nu_g); _, μg = lame(p.E_g, p.nu_g)
    ρ = similar(mat, Float64); K = similar(ρ); μ = similar(ρ); Q = similar(ρ)
    for k in eachindex(mat)
        m = mat[k]
        ρ[k], K[k], μ[k], Q[k] = m == AIR ? (p.rho_a, p.rho_a * p.c_a^2, 0.0, p.Q_air) :
                                 m == WATER ? (p.rho_w, p.rho_w * p.c_w^2, 0.0, p.Q_water) :
                                 m == ICE ? (p.rho_i, Ki, μi, p.Q_ice) : (p.rho_g, Kg, μg, p.Q_glass)
    end
    ω = 2π * p.f_ref
    etaK = p.damping ? K ./ (ω .* Q) : nothing
    etamu = p.damping ? μ ./ (ω .* Q) : nothing
    return ρ, K, μ, etaK, etamu
end

"""
    run_simulation(p; outdir)

`p.mode = :simple`  : une seule salve de fissuration (premier événement).
`p.mode = :complet` : on reprend la thermique après chaque salve, avec le glaçon
déjà fissuré, et on enchaîne les événements jusqu'à `t_max` ou `max_events`.
"""
function run_simulation(p::Params=Params(); outdir="output", verbose=true)
    p.write_outputs && mkpath(outdir)
    say(args...) = verbose && (println(args...); flush(stdout))
    g = build_geometry(p)
    say(@sprintf("Grille %d × %d (dx = %.2f mm), %d threads ; mode %s ; amortissement %s ; Gc = %.2f J/m², σc = %.2f MPa",
        g.nx, g.nz, p.dx * 1e3, nthreads(), p.mode, p.damping ? "actif" : "inactif", Gc(p), sigma_c(p) / 1e6))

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
    B = State(fill(p.rho_i, size(sub)), ifelse.(iceb, Ki, 0.0), ifelse.(iceb, μi, 0.0), iceb; dx=p.dx)
    xb = g.xc + p.bubble_pos[1]
    zb = g.zc + p.bubble_pos[2]
    for j in axes(sub, 2), i in axes(sub, 1)
        iceb[i, j] || continue
        x = (i0 - 1 + i - 0.5) * p.dx
        z = (j0 - 1 + j - 0.5) * p.dx
        hypot(x - xb, z - zb) <= p.r_bubble && (B.d[i, j] = 1.0)
    end
    if p.defect_mask !== nothing && p.ice_mask !== nothing     # défauts (micro-fissures, bulles)
        m = size(p.ice_mask, 1); o = g.nx ÷ 2 - m ÷ 2
        for j in 1:m, i in 1:m
            p.defect_mask[i, j] || continue
            ib = o + i - i0 + 1; jb = o + j - j0 + 1
            (checkbounds(Bool, iceb, ib, jb) && iceb[ib, jb]) && (B.d[ib, jb] = 1.0; B.H[ib, jb] = 1e12)
        end
    end
    pf_sweeps!(B, p, 400)                      # profil régularisé de la bulle et des défauts
    A_ref = crack_area(B, p)
    T = fill(p.T_ice0, size(sub))
    dt_th = 0.2 * p.dx^2 * p.rho_i * p.c_i / p.k_i
    nsub = max(1, ceil(Int, p.t_check / dt_th))
    dt_th = p.t_check / nsub
    t_th = 0.0
    ψthr = 3Gc(p) / (16p.l_pf)

    # ---------------- domaine complet ---------------------------------------
    ρ, Kf, μf, etaK, etamu = full_materials(p, g.mat)
    S = State(ρ, Kf, μf, g.mat .== ICE; dx=p.dx, etaK, etamu)
    cmax = maximum(sqrt((Kf[k] + 4μf[k] / 3) / ρ[k]) for k in eachindex(ρ))
    dt0 = p.cfl * p.dx / (cmax * sqrt(2))
    # stabilité du terme visqueux explicite (dt affecté une seule fois : pas de « Box » dans les boucles parallèles)
    νmax = p.damping ? maximum((etaK[k] + 4etamu[k] / 3) / ρ[k] for k in eachindex(ρ)) : 0.0
    dt = p.damping ? min(dt0, 0.2 * p.dx^2 / max(νmax, 1e-30)) : dt0
    nt = ceil(Int, p.t_dyn / dt)
    c = dt / p.dx
    W = cerjan(g.nx, g.nz, p.sponge)
    peak = zeros(Float32, g.nx, g.nz)
    energy = zeros(Float32, g.nx, g.nz)
    mics = p.scene == :eau_infinie ?
           [("eau_face_1cm", g.xc + p.L_ice / 2 + 0.01, g.zc),
        ("eau_diagonale_1cm", g.xc + p.L_ice / 2 + 0.007, g.zc + p.L_ice / 2 + 0.007),
        ("eau_face_2cm", g.xc, g.zc - p.L_ice / 2 - 0.0195)] :
           [("eau_paroi", g.xg0 + p.e_glass + 3e-3, g.zg0 + p.e_glass + 0.02),
        ("eau_sous_glacon", g.xc, g.zc - p.L_ice / 2 - 0.01),
        ("air_cote_verre", g.xg0 - 6e-3, g.zg0 + 0.04),
        ("air_au_dessus", g.xc, g.zw + 0.01)]
    micI = [(floor(Int, x / p.dx) + 1, floor(Int, z / p.dx) + 1) for (_, x, z) in mics]
    # cercle de micros : énergie acoustique qui le traverse, ∮∫ p²/(ρc) dt dl  [J/m]
    nring = p.ring_R > 0 ? max(64, round(Int, 2π * p.ring_R / p.dx)) : 0
    ringI = [(floor(Int, (g.xc + p.ring_R * cos(2π * k / nring)) / p.dx) + 1,
              floor(Int, (g.zc + p.ring_R * sin(2π * k / nring)) / p.dx) + 1) for k in 1:nring]
    dl_ring = nring > 0 ? 2π * p.ring_R / nring / (p.rho_w * p.c_w) : 0.0
    ring_E = 0.0
    ring_trace = Float64[]                      # puissance traversant le cercle [W/m], un point / trace_every
    # flux exact : ∮∫ p (v·n) dt dl, avec v au centre de la maille (moyenne des deux faces) et n radial
    ringN = [(cos(2π * k / nring), sin(2π * k / nring)) for k in 1:nring]
    dl_geo = nring > 0 ? 2π * p.ring_R / nring : 0.0
    ring_F = 0.0
    ring_ftrace = Float64[]
    trace_rows = Vector{Vector{Float64}}()      # (événement, t_evt, t_dyn, micros...)
    hist_rows = Vector{NTuple{3,Float64}}()     # (t_evt, t_dyn, zone rompue)
    events = NamedTuple[]
    snap_t = Float64[]; snap_ev = Float64[]
    nsn = 0
    d_init = nothing
    pf_iters = 0

    while t_th < p.t_max
        # ---------- phase quasi-statique jusqu'au prochain amorçage instable ----------
        initiated = false
        saved = nothing
        while t_th < p.t_max
            for _ in 1:nsub
                thermal_step!(T, sub, p, dt_th)
            end
            t_th += p.t_check
            @. B.eth = ifelse(iceb, p.alpha_i * (T - p.T_ice0), 0.0)
            relax!(B, p; tol=p.relax_tol)
            saved = (copy(B.exx), copy(B.ezz), copy(B.exz), copy(B.d), copy(B.H))
            for k in 1:8
                update_H!(B, dmode(p), p.gate_frac * sigma_c(p))
                maximum(B.H) < ψthr && break
                δ = pf_sweeps!(B, p, 300)
                δ < 1e-4 && break
                relax!(B, p; tol=p.relax_tol)
            end
            A = crack_area(B, p)
            verbose && @printf("  t = %6.2f s  Tmin = %6.2f °C  zone rompue = %.2f mm²\n", t_th, minimum(T[iceb]), A * 1e6)
            verbose && flush(stdout)
            if A > A_ref + p.growth_area
                initiated = true
                break
            end
            A_ref = max(A_ref, A)
        end
        initiated || break
        B.exx .= saved[1]; B.ezz .= saved[2]; B.exz .= saved[3]; B.d .= saved[4]; B.H .= saved[5]
        say(@sprintf("Événement %d : amorçage instable à t = %.2f s", length(events) + 1, t_th))

        # ---------- phase dynamique ----------
        for A in (S.vx, S.vz, S.exx, S.ezz, S.exz, S.rxx, S.rzz, S.rxz)
            fill!(A, 0.0)
        end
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
        d_init === nothing && (d_init = copy(S.d))
        Efrac0 = fracture_energy(S, p)
        Wel0 = elastic_energy(S, p.k_res, p.dx)
        # contrainte principale max dans le plan à l'amorçage (glace intacte)
        s1max = 0.0
        for j in 2:g.nz-1, i in 2:g.nx-1
            (S.ice[i, j] && S.d[i, j] < 0.5) || continue
            sx, sz = S.sxx[i, j], S.szz[i, j]
            txz = 0.25 * (S.sxz[i-1, j-1] + S.sxz[i, j-1] + S.sxz[i-1, j] + S.sxz[i, j])
            s1max = max(s1max, 0.5 * (sx + sz) + sqrt((0.5 * (sx - sz))^2 + txz^2))
        end
        snap_steps = Set(round.(Int, range(nt / p.nsnap, nt, length=p.nsnap)))
        pk_w = 0.0
        F_before = ring_F
        t0 = time()
        for it in 1:nt
            update_v!(S, c)
            update_strain!(S, c)
            compute_stress!(S, p.k_res)
            update_H!(S, dmode(p), p.gate_frac * sigma_c(p))
            pf_sweeps!(S, p, p.n_pf_sweeps)
            @threads for j in 1:g.nz
                @inbounds for i in 1:g.nx
                    w = W[i, j]
                    if w < 1
                        S.vx[i, j] *= w; S.vz[i, j] *= w
                        S.exx[i, j] *= w; S.ezz[i, j] *= w; S.exz[i, j] *= w
                    end
                    pp = pertf(S, sxx0, szz0, i, j)
                    a = abs(pp)
                    a > peak[i, j] && (peak[i, j] = a)
                    energy[i, j] += pp^2 * dt
                end
            end
            tt = it * dt
            if nring > 0
                pw_ring = 0.0
                for (i, j) in ringI
                    pw_ring += pertf(S, sxx0, szz0, i, j)^2
                end
                pw_ring *= dl_ring
                ring_E += pw_ring * dt
                fl = 0.0
                for (k, (i, j)) in enumerate(ringI)
                    vxc = 0.5 * (S.vx[i-1, j] + S.vx[i, j])
                    vzc = 0.5 * (S.vz[i, j-1] + S.vz[i, j])
                    fl += pertf(S, sxx0, szz0, i, j) * (vxc * ringN[k][1] + vzc * ringN[k][2])
                end
                fl *= dl_geo
                ring_F += fl * dt
                if it % p.trace_every == 0
                    push!(ring_trace, pw_ring); push!(ring_ftrace, fl)
                end
            end
            if it % p.trace_every == 0
                push!(trace_rows, vcat(Float64(length(events) + 1), t_th, tt, [pertf(S, sxx0, szz0, i, j) for (i, j) in micI]))
            end
            it % 20 == 0 && push!(hist_rows, (t_th, tt, crack_area(S, p)))
            if p.write_outputs && it in snap_steps
                nsn += 1
                writebin(joinpath(outdir, @sprintf("snap_%03d.bin", nsn)), [pertf(S, sxx0, szz0, i, j) for i in 1:g.nx, j in 1:g.nz])
                writebin(joinpath(outdir, @sprintf("dmg_%03d.bin", nsn)), S.d)
                push!(snap_t, tt); push!(snap_ev, t_th)
            end
        end
        Efrac = fracture_energy(S, p) - Efrac0
        Wel1 = elastic_energy(S, p.k_res, p.dx)
        Kice = kinetic_energy(S, S.ice, p.dx)
        # énergie acoustique encore dans l'eau à l'intérieur du cercle de micros
        inside = [!S.ice[i, j] && (nring == 0 || hypot((i - 0.5) * p.dx - g.xc, (j - 0.5) * p.dx - g.zc) < p.ring_R) for i in 1:g.nx, j in 1:g.nz]
        Ewat = kinetic_energy(S, inside, p.dx)
        for j in 2:g.nz-1, i in 2:g.nx-1
            inside[i, j] && (Ewat += pertf(S, sxx0, szz0, i, j)^2 / (2 * S.K[i, j]) * p.dx^2)
        end
        pw = maximum(peak[g.mat.==WATER])
        push!(events, (; n=length(events) + 1, t=t_th, Efrac, Lcrack=Efrac / Gc(p), area=crack_area(S, p), flux=ring_F - F_before,
            Wel0, Wel1, Kice, Ewat, s1max))
        say(@sprintf("  -> énergie de rupture %.3g J/m (longueur équivalente %.1f mm), %.0f s de calcul",
            Efrac, Efrac / Gc(p) * 1e3, time() - t0))
        # retour au quasi-statique avec le glaçon fissuré
        for j in axes(sub, 2), i in axes(sub, 1)
            I, J = i0 - 1 + i, j0 - 1 + j
            if iceb[i, j]
                B.d[i, j] = S.d[I, J]
                B.H[i, j] = S.H[I, J]
            end
        end
        A_ref = crack_area(B, p)
        (p.mode == :simple || length(events) >= p.max_events) && break
    end
    if isempty(events)
        say(@sprintf("Pas d'amorçage instable après %.1f s", t_th))
        return nothing
    end
    p.write_outputs || return (; g, events, t_end=t_th, peak, ring_E, ring_F, ring_trace, ring_ftrace, dt_trace=dt * p.trace_every, d=S.d)
    say(@sprintf("%d événement(s) de fissuration simulé(s) ; temps thermique final %.1f s", length(events), t_th))

    # ---------------- sorties -----------------------------------------------
    writebin(joinpath(outdir, "materiaux.bin"), g.mat)
    writebin(joinpath(outdir, "pic_pression.bin"), peak)
    writebin(joinpath(outdir, "energie_pression.bin"), energy)
    writebin(joinpath(outdir, "endommagement_final.bin"), S.d)
    writebin(joinpath(outdir, "endommagement_initial.bin"), d_init)
    writebin(joinpath(outdir, "temperature_glace.bin"), T)
    open(joinpath(outdir, "traces.csv"), "w") do io
        println(io, "evenement,t_evenement_s,t_dyn_s,", join(first.(mics), ","))
        for r in trace_rows
            println(io, Int(r[1]), ",", join(r[2:end], ","))
        end
    end
    if nring > 0
        open(joinpath(outdir, "cercle.csv"), "w") do io
            println(io, "t_dyn_s,puissance_p2_rhoc_W_par_m,flux_pv_W_par_m")
            for (k, pw) in enumerate(ring_trace)
                println(io, k * dt * p.trace_every, ",", pw, ",", ring_ftrace[k])
            end
        end
    end
    open(joinpath(outdir, "fissure.csv"), "w") do io
        println(io, "t_evenement_s,t_dyn_s,zone_rompue_m2")
        for r in hist_rows
            println(io, join(r, ","))
        end
    end
    open(joinpath(outdir, "evenements.csv"), "w") do io
        println(io, "n,t_s,energie_rupture_J_par_m,longueur_equiv_m,zone_rompue_m2")
        for e in events
            println(io, e.n, ",", e.t, ",", e.Efrac, ",", e.Lcrack, ",", e.area)
        end
    end
    open(joinpath(outdir, "meta.txt"), "w") do io
        kv(k, v) = println(io, k, "=", v)
        kv("nx", g.nx); kv("nz", g.nz); kv("dx", p.dx)
        kv("box_i0", i0 - 1); kv("box_j0", j0 - 1); kv("box_nx", size(sub, 1)); kv("box_nz", size(sub, 2))
        kv("xc", g.xc); kv("zc", g.zc); kv("zw", g.zw); kv("L_ice", p.L_ice)
        kv("mode", p.mode); kv("damping", p.damping); kv("n_events", length(events))
        kv("t_init_s", events[1].t); kv("t_thermal_end_s", t_th)
        kv("Gc", Gc(p)); kv("sigma_c_MPa", sigma_c(p) / 1e6); kv("l_pf", p.l_pf); kv("r_bubble", p.r_bubble)
        kv("E_fracture_J_per_m", sum(e.Efrac for e in events))
        kv("crack_length_equiv_m", sum(e.Lcrack for e in events))
        kv("peak_water_Pa", maximum(peak[g.mat.==WATER])); kv("peak_air_Pa", any(g.mat .== AIR) ? maximum(peak[g.mat.==AIR]) : 0.0)
        kv("dt", dt); kv("nt_per_event", nt); kv("t_dyn", p.t_dyn)
        nring > 0 && (kv("ring_R", p.ring_R); kv("ring_E_J_per_m", ring_E); kv("ring_flux_J_per_m", ring_F))
        kv("snap_times", join(snap_t, ";"))
        kv("snap_event_t", join(snap_ev, ";"))
        for (nm, x, z) in mics
            kv("mic_$(nm)", "$(x);$(z)")
        end
        kv("T_water", p.T_water); kv("T_ice0", p.T_ice0); kv("scene", p.scene)
    end
    say("Sorties écrites dans ", abspath(outdir))
    return (; g, events, t_end=t_th, peak, ring_E, ring_F, ring_trace, ring_ftrace, dt_trace=dt * p.trace_every, d=S.d)
end

end # module
