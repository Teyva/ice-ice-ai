# =============================================================================
#  GlaconAT2 : simulateur 2D (déformation plane) du craquement d'un glaçon,
#  en éléments finis avec Gridap, rupture par champ de phase AT2.
#
#  Base : le modèle et le code de Prakash, Behera & Rahaman (2021),
#  arXiv:2110.12284 (« A phase-field model for thermo-mechanical fracture… using
#  Gridap in Julia ») :
#   - champ de phase s (1 = intact, 0 = rompu), dégradation g(s) = s² + η ;
#   - énergie de fissure AT2  Gc((1-s)²/(2ℓ) + ℓ/2 |∇s|²)            (éq. 35) ;
#   - séparation volumique/déviatorique, choix selon le signe de tr ε_e  (éq. 46) ;
#   - force motrice H = max ψ+, ψ+ = énergie complète si tr ε_e ≥ 0,
#     sinon partie déviatorique seule                                      (éq. 50) ;
#   - conduction dégradée k = g(s) k0                                      (éq. 36) ;
#   - schéma alterné (« staggered ») : s avec H ancien, puis (T, u) avec s.
#  Adaptations au glaçon : échange de Robin avec l'eau, T ≤ 0 °C, déformation
#  plane avec dilatation thermique hors plan, glaçon libre (petit ressort pour
#  retirer les mouvements de corps rigide).
#
#  Option dynamique (`dynamique = true`), d'après Borden, Verhoosel, Scott,
#  Hughes & Landis (2012), CMAME 217-220 :
#   - ρ ü = ∇·σ(u, s) dans la glace, Newmark (β = 1/4, γ = 1/2) ;
#   - même champ de phase AT2 avec champ d'histoire, mis à jour à chaque pas ;
#  et, pour le son, l'eau en fluide acoustique (pression p) couplée à la glace
#  à l'interface (comme Liu, Zhong, Lopez-Pamies & Dolbow) :
#   (1/ρc²) p̈ - ∇·(∇p/ρ) = 0,  (1/ρ) ∂p/∂n_eau = ü·n_glace,  σ n = -p n ;
#   bord extérieur absorbant (1/ρ) ∂p/∂n = -ṗ/(ρc).
#  Son rayonné = énergie sortie par le bord absorbant, ∫∫ p²/(ρc) dΓ dt.
# =============================================================================
module GlaconAT2

using Gridap, Gridap.Geometry, Gridap.CellData, Gridap.FESpaces, Gridap.TensorValues
using Printf, LinearAlgebra

export ParamsAT2, run_at2, sigma_max_at2

Base.@kwdef struct ParamsAT2
    # géométrie
    L_ice::Float64 = 0.02             # côté du carré (si forme = nothing) [m]
    forme::Union{Nothing,Function} = nothing   # (x, y) -> true dans la glace (centre en 0)
    demi::Float64 = 0.025             # demi-côté du domaine (glace + eau) [m]
    h::Float64 = 0.25e-3              # taille de maille [m]
    # glace
    rho_i::Float64 = 917.0
    E_i::Float64 = 9.3e9
    nu_i::Float64 = 0.33
    alpha_i::Float64 = 5.1e-5
    k_i::Float64 = 2.2
    c_i::Float64 = 2050.0
    KIc::Float64 = 0.1e6
    l_pf::Float64 = 1.0e-3
    eta::Float64 = 1e-8               # raideur résiduelle (Prakash : η = 1e-8)
    split::Symbol = :prakash          # :prakash (volumique/déviatorique, éq. 46-50) ou :spectral (Miehe 2010)
    k_degrade::Bool = true            # k = g(s) k0 (Prakash, éq. 36)
    # eau
    rho_w::Float64 = 1000.0
    c_w::Float64 = 1480.0
    # thermique
    T_ice0::Float64 = -18.0
    T_water::Float64 = 20.0
    h_w::Float64 = 800.0
    t_check::Float64 = 0.02
    n_sub::Int = 4                    # sous-pas thermiques (Euler implicite) par contrôle
    t_max::Float64 = 3.0
    # rupture quasi-statique
    inner_max::Int = 20
    inner_tol::Float64 = 1e-4         # variation relative max de s entre deux itérations
    saut_L::Float64 = 1.0e-3          # amorçage : ΔL fissure > saut_L [m] ...
    saut_facteur::Float64 = 3.0       # ... et > saut_facteur × ΔL précédent
    # dynamique (Borden 2012) + eau acoustique
    dynamique::Bool = true
    t_dyn::Float64 = 100e-6
    dt_dyn::Float64 = 0.1e-6
    beta::Float64 = 0.25
    gamma::Float64 = 0.5
    nsnap::Int = 20
    passes_dyn::Int = 4               # passes par pas pour figer le choix dégradé / non dégradé
    # tests : vitesse initiale imposée à la glace (saute le quasi-statique), rupture désactivable
    # (malgré son nom : déplacement initial u0(x), vitesse nulle ; une vitesse initiale
    #  non nulle serait incohérente avec l'eau au repos, le couplage ne voit que ü)
    test_vitesse::Union{Nothing,Function} = nothing
    rupture::Bool = true
end

Gc(p) = p.KIc^2 * (1 - p.nu_i^2) / p.E_i
lame(E, ν) = (E * ν / ((1 + ν) * (1 - 2ν)), E / (2 * (1 + ν)))
bulk(E, ν) = E / (3 * (1 - 2ν))
"Pic de contrainte AT2 en traction uniaxiale (1D) : (9/16) √(E Gc / (3ℓ))."
sigma_max_at2(p) = 9 / 16 * sqrt(p.E_i * Gc(p) / (3 * p.l_pf))

const I2 = one(SymTensorValue{2,Float64})

# -----------------------------------------------------------------------------
#  Loi de comportement (déformation plane, dilatation thermique e = α(T-T0)
#  aussi hors plan) : tr3 = tr ε - 3e ; dev plan = ε - tr ε/3 I ; dev_zz = -tr ε/3.
#  σ = c_v K tr3 I + 2 g μ dev, avec c_v = g si tr3 ≥ 0 (pris sur l'état « ancien »
#  ε_in, comme dans σ_elasMod de Prakash), sinon 1.
#  Partie linéaire en ε : σlin ; partie thermique (ε = 0) : σth.
# -----------------------------------------------------------------------------
function make_laws(p)
    K = bulk(p.E_i, p.nu_i); _, μ = lame(p.E_i, p.nu_i)
    α = p.alpha_i; T0 = p.T_ice0; η = p.eta
    cv(εin, s, T) = (tr(εin) - 3α * (T - T0) >= 0) ? s^2 + η : 1.0
    σlin(ε, εin, s, T) = (c = cv(εin, s, T); g = s^2 + η;
        c * K * tr(ε) * I2 + 2g * μ * (ε - tr(ε) / 3 * I2))
    σth(εin, s, T) = -3 * cv(εin, s, T) * K * α * (T - T0) * I2
    function ψplus(ε, T)                      # force motrice (éq. 50), sans dégradation
        tr3 = tr(ε) - 3α * (T - T0)
        d = ε - tr(ε) / 3 * I2
        dd = d ⊙ d + (tr(ε) / 3)^2
        return (tr3 >= 0 ? 0.5 * K * tr3^2 : 0.0) + μ * dd
    end
    function wel(ε, s, T)                     # énergie élastique stockée (dégradée)
        tr3 = tr(ε) - 3α * (T - T0)
        d = ε - tr(ε) / 3 * I2
        g = s^2 + η
        return (tr3 >= 0 ? g : 1.0) * 0.5 * K * tr3^2 + g * μ * (d ⊙ d + (tr(ε) / 3)^2)
    end
    p.split == :spectral && return make_laws_spectral(p)
    return (; σlin, σth, ψplus, wel, K, μ)
end

# -----------------------------------------------------------------------------
#  Variante : séparation spectrale de Miehe et al. (2010), option split = :spectral.
#  Déformation élastique : plan ε - eI (valeurs propres e1, e2, projecteurs P1, P2),
#  hors plan -e.  ψ = λ/2 tr3² + μ (e1² + e2² + e²) ;
#  ψ+ = λ/2 <tr3>+² + μ (<e1>+² + <e2>+² + <-e>+²) : seules les extensions abîment.
#  Comme chez Prakash, les signes et les projecteurs sont pris sur l'état ancien ε_in,
#  ce qui rend σ linéaire en ε :
#  σ = λ c_v tr3 I + 2μ Σ c_i (P_i : ε_e) P_i, c = g si extension, 1 sinon.
# -----------------------------------------------------------------------------
function eig2(e)
    a, b, d = e[1, 1], e[1, 2], e[2, 2]
    m = (a + d) / 2; r = sqrt(((a - d) / 2)^2 + b^2)
    e1 = m + r; e2 = m - r
    P1 = r > 1e-14 * (abs(m) + 1e-30) && r > 1e-20 ? (e - e2 * I2) / (2r) : SymTensorValue(1.0, 0.0, 0.0)
    return e1, e2, P1, I2 - P1
end
function make_laws_spectral(p)
    λ, μ = lame(p.E_i, p.nu_i); K = bulk(p.E_i, p.nu_i)
    α = p.alpha_i; T0 = p.T_ice0; η = p.eta
    pos(x) = max(x, 0.0); neg(x) = min(x, 0.0)
    function coefs(εin, s, T)
        e = α * (T - T0); g = s^2 + η
        e1, e2, P1, P2 = eig2(εin - e * I2)
        cv = tr(εin) - 3e >= 0 ? g : 1.0
        return e, cv, (e1 >= 0 ? g : 1.0), (e2 >= 0 ? g : 1.0), P1, P2
    end
    function σlin(ε, εin, s, T)
        e, cv, c1, c2, P1, P2 = coefs(εin, s, T)
        return λ * cv * tr(ε) * I2 + 2μ * (c1 * (P1 ⊙ ε) * P1 + c2 * (P2 ⊙ ε) * P2)
    end
    function σth(εin, s, T)
        e, cv, c1, c2, P1, P2 = coefs(εin, s, T)
        return -3λ * cv * e * I2 - 2μ * e * (c1 * P1 + c2 * P2)
    end
    function ψplus(ε, T)
        e = α * (T - T0); tr3 = tr(ε) - 3e
        e1, e2, _, _ = eig2(ε - e * I2)
        return 0.5λ * pos(tr3)^2 + μ * (pos(e1)^2 + pos(e2)^2 + pos(-e)^2)
    end
    function wel(ε, s, T)
        e = α * (T - T0); tr3 = tr(ε) - 3e; g = s^2 + η
        e1, e2, _, _ = eig2(ε - e * I2)
        ψp = 0.5λ * pos(tr3)^2 + μ * (pos(e1)^2 + pos(e2)^2 + pos(-e)^2)
        ψm = 0.5λ * neg(tr3)^2 + μ * (neg(e1)^2 + neg(e2)^2 + neg(-e)^2)
        return g * ψp + ψm
    end
    return (; σlin, σth, ψplus, wel, K, μ)
end

# -----------------------------------------------------------------------------
#  Géométrie : grille cartésienne de quadrilatères, cellules étiquetées glace / eau
# -----------------------------------------------------------------------------
function geometrie(p)
    n = round(Int, 2p.demi / p.h)
    model = CartesianDiscreteModel((-p.demi, p.demi, -p.demi, p.demi), (n, n))
    labels = get_face_labeling(model)
    xc = vec([sum(c) / length(c) for c in get_cell_coordinates(Triangulation(model))])
    f = p.forme === nothing ? ((x, y) -> abs(x) <= p.L_ice / 2 && abs(y) <= p.L_ice / 2) : p.forme
    ice = [f(x[1], x[2]) for x in xc]
    ent = get_cell_entity(labels)
    e_i = maximum(ent) + 100; e_w = e_i + 1
    ent .= ifelse.(ice, e_i, e_w)
    add_tag!(labels, "glace", [e_i]); add_tag!(labels, "eau", [e_w])
    return model, n, count(ice)
end

"Valeurs d'un champ P1 aux centres des mailles (moyenne des 4 nœuds), écrites en CSV x,y,valeur."
function champ_csv(path, Ω, f)
    xc = [sum(c) / length(c) for c in get_cell_coordinates(Ω)]
    vc = [sum(v) / length(v) for v in get_cell_dof_values(f)]
    open(path, "w") do io
        println(io, "x,y,v")
        for (x, v) in zip(xc, vc); println(io, x[1], ",", x[2], ",", v); end
    end
end

"Copie profonde des valeurs d'un CellState (pour sauvegarder / restaurer H)."
savestate(H) = deepcopy(H.values)
function restorestate!(H, v)
    for (a, b) in zip(H.values, v); copyto!(a, b); end
end

# -----------------------------------------------------------------------------
#  Simulation
# -----------------------------------------------------------------------------
function run_at2(p::ParamsAT2; sortie="sortie_at2", verbose=true)
    mkpath(sortie)
    say(a...) = verbose && (println(a...); flush(stdout))
    t0 = time()
    G = Gc(p); ℓ = p.l_pf
    law = make_laws(p)
    model, n, nice = geometrie(p)
    say(@sprintf("Grille %d×%d (h = %.3f mm), %d mailles de glace ; Gc = %.3f J/m², ℓ = %.2f mm, pic AT2 = %.2f MPa ; dynamique : %s",
        n, n, p.h * 1e3, nice, G, ℓ * 1e3, sigma_max_at2(p) / 1e6, p.dynamique))

    Ωi = Triangulation(model, tags="glace"); Ωw = Triangulation(model, tags="eau")
    Γ = InterfaceTriangulation(Ωi, Ωw)       # plus = glace, minus = eau
    Γo = BoundaryTriangulation(model, tags="boundary")
    deg = 2
    dΩi = Measure(Ωi, deg); dΩw = Measure(Ωw, deg); dΓ = Measure(Γ, deg); dΓo = Measure(Γo, deg)
    nΓ = get_normal_vector(Γ)
    nint = nΓ.plus                           # normale sortant de la glace

    # espaces
    reffe_s = ReferenceFE(lagrangian, Float64, 1)
    reffe_u = ReferenceFE(lagrangian, VectorValue{2,Float64}, 1)
    Vs = TestFESpace(Ωi, reffe_s); Us = TrialFESpace(Vs)
    VT = TestFESpace(Ωi, reffe_s); UT = TrialFESpace(VT)
    Vu = TestFESpace(Ωi, reffe_u); Uu = TrialFESpace(Vu)
    Vp = TestFESpace(Ωw, reffe_s); Up = TrialFESpace(Vp)

    # état
    sh = interpolate_everywhere(1.0, Us)
    Th = interpolate_everywhere(p.T_ice0, UT)
    uh = interpolate_everywhere(VectorValue(0.0, 0.0), Uu)
    H = CellState(0.0, dΩi)
    ρc = p.rho_i * p.c_i
    kspring = 1e-6 * p.E_i / p.L_ice^2      # retire les mouvements de corps rigide (glaçon libre)

    # --- briques -------------------------------------------------------------
    function step_T(Th, sh, dt)
        kk(s) = p.k_degrade ? (s^2 + p.eta) * p.k_i : p.k_i
        a(T, w) = ∫(ρc / dt * T * w + (kk ∘ sh) * (∇(w) ⋅ ∇(T)))dΩi + ∫(T.plus * w.plus * p.h_w)dΓ
        b(w) = ∫(ρc / dt * Th * w)dΩi + ∫(w.plus * (p.h_w * p.T_water))dΓ
        Tn = solve(AffineFEOperator(a, b, UT, VT))
        v = get_free_dof_values(Tn); v .= clamp.(v, p.T_ice0, 0.0)  # fusion : T ≤ 0 °C (et pas de sous-oscillation sous T0)
        return FEFunction(UT, v)
    end
    function step_u(uin, sh, Th)
        a(u, v) = ∫(ε(v) ⊙ (law.σlin ∘ (ε(u), ε(uin), sh, Th)) + kspring * (v ⋅ u))dΩi
        b(v) = ∫(-(ε(v) ⊙ (law.σth ∘ (ε(uin), sh, Th))))dΩi
        return solve(AffineFEOperator(a, b, Uu, Vu))
    end
    function step_s(H)                       # stepPhaseField de Prakash
        a(s, φ) = ∫(G * ℓ * (∇(φ) ⋅ ∇(s)) + 2 * H * s * φ + G / ℓ * s * φ)dΩi
        b(φ) = ∫(G / ℓ * φ)dΩi
        return solve(AffineFEOperator(a, b, Us, Vs))
    end
    histupd(Hold, ψ) = (ψ > Hold, max(Hold, ψ))
    upd_H!(uh, Th) = update_state!(histupd, H, law.ψplus ∘ (ε(uh), Th))
    efrac(sh) = sum(∫(G * ((1 - sh) * (1 - sh) / (2ℓ) + ℓ / 2 * (∇(sh) ⋅ ∇(sh))))dΩi)
    welast(uh, sh, Th) = sum(∫(law.wel ∘ (ε(uh), sh, Th))dΩi)
    smin(sh) = minimum(get_free_dof_values(sh))

    # --- quasi-statique ------------------------------------------------------
    t = 0.0
    qs = NTuple{6,Float64}[]
    Lprev = 0.0; dLprev = 0.0; calme = 0
    amorce = false
    saved = nothing
    best = nothing                         # pas où la fissure a le plus avancé (avant / après)
    mkpath(joinpath(sortie, "s_quasistatique"))
    if p.test_vitesse !== nothing         # test des ondes : on part du repos, glace à T0
        saved = (uh=uh, sh=sh, H=savestate(H), Th=Th, t=0.0); amorce = true
    end
    while p.test_vitesse === nothing && t < p.t_max - 1e-9
        dt = p.t_check / p.n_sub
        for _ in 1:p.n_sub
            Th = step_T(Th, sh, dt)
        end
        t += p.t_check
        uh = step_u(uh, sh, Th); uh = step_u(uh, sh, Th)   # 2e passe : signe de tr ε_e à jour
        saved = (uh=uh, sh=sh, H=savestate(H), Th=Th, t=t)
        it = 0
        for k in 1:p.inner_max
            it = k
            upd_H!(uh, Th)
            sn = step_s(H)
            ds = maximum(abs, get_free_dof_values(sn) .- get_free_dof_values(sh))
            sh = sn
            uh = step_u(uh, sh, Th)
            ds < p.inner_tol && break
        end
        upd_H!(uh, Th)
        Ef = efrac(sh); L = Ef / G; W = welast(uh, sh, Th)
        Tmin = minimum(get_free_dof_values(Th))
        push!(qs, (t, Tmin, L, Ef, W, smin(sh)))
        say(@sprintf("  t = %5.2f s  Tmin = %6.2f °C  L fissure = %6.2f mm  E_frac = %.3g J/m  W_el = %.4g J/m  s_min = %.3f  (%d it., %.0f s)",
            t, Tmin, L * 1e3, Ef, W, smin(sh), it, time() - t0))
        dL = L - Lprev
        dL > 0.1e-3 && champ_csv(joinpath(sortie, "s_quasistatique", @sprintf("s_%05.2fs.csv", t)), Ωi, sh)
        if best === nothing || dL > best.dL
            best = (dL=dL, avant=saved, apres=(uh=uh, sh=sh, Th=Th))
        end
        if dL > p.saut_L && dL > p.saut_facteur * dLprev
            amorce = true
            say(@sprintf("Amorçage instable à t = %.2f s (ΔL = %.2f mm, précédent %.2f mm)", t, dL * 1e3, dLprev * 1e3))
            break
        end
        calme = (L > 1e-3 && dL < 1e-5) ? calme + 1 : 0
        if calme >= 10
            say(@sprintf("La fissure ne bouge plus depuis 10 contrôles : arrêt à t = %.2f s", t)); break
        end
        dLprev = max(dL, 0.0); Lprev = L
    end
    open(joinpath(sortie, "quasistatique.csv"), "w") do io
        println(io, "t_s,Tmin_C,L_fissure_m,E_frac_J_par_m,W_el_J_par_m,s_min")
        foreach(r -> println(io, join(r, ",")), qs)
    end
    writevtk(Ωi, joinpath(sortie, "quasistatique_fin"), cellfields=["u" => uh, "s" => sh, "T" => Th])
    champ_csv(joinpath(sortie, "s_quasistatique_fin.csv"), Ωi, sh)
    mode = amorce ? "saut instable" : "plus grand pas quasi-statique"
    if !amorce && p.test_vitesse === nothing
        # Pas de saut instable : la fissure AT2 avance de façon stable. Pour la dynamique,
        # on rejoue le pas où elle a le plus avancé (résultat dépendant de t_check).
        best === nothing && return (; amorce, mode, qs)
        say(@sprintf("Pas de saut instable : la dynamique rejoue le plus grand pas (t = %.2f s, ΔL = %.2f mm)", best.avant.t, best.dL * 1e3))
        saved = best.avant; uh, sh, Th = best.apres.uh, best.apres.sh, best.apres.Th
    end
    res = (; amorce, mode, t_amorce=saved.t, qs)

    # énergie « disponible » pendant le saut quasi-statique (indicateur sans ondes)
    W0 = welast(saved.uh, saved.sh, saved.Th); E0 = efrac(saved.sh)
    W1 = welast(uh, sh, Th); E1 = efrac(sh)
    Edispo = (W0 - W1) - (E1 - E0)
    say(@sprintf("Saut quasi-statique : W_el %.4g -> %.4g J/m, E_frac %.4g -> %.4g J/m ; énergie disponible pour le son = %.4g J/m",
        W0, W1, E0, E1, Edispo))
    res = merge(res, (; W0, W1qs=W1, E0, E1qs=E1, Edispo))
    p.dynamique || return res

    # --- dynamique (Borden 2012) + eau acoustique ----------------------------
    uh = saved.uh; sh = saved.sh; restorestate!(H, saved.H); Th = saved.Th
    β = p.beta; γ = p.gamma; dt = p.dt_dyn
    ρi = p.rho_i; ρw = p.rho_w; cw = p.c_w
    X = MultiFieldFESpace([Uu, Up]); Y = MultiFieldFESpace([Vu, Vp])
    zu = zero_free_values(Uu); zp = zero_free_values(Up)
    vu = copy(zu); au = copy(zu)                         # vitesse, accélération de la glace
    if p.test_vitesse !== nothing             # test : déplacement initial imposé, vitesse nulle
        uh = interpolate_everywhere(p.test_vitesse, Uu)
    end
    ph = FEFunction(Up, copy(zp)); pd = copy(zp); pdd = copy(zp)   # p, ṗ, p̈
    # accélérations initiales cohérentes (p = ṗ = 0 au départ) :
    #   ρ ü0 = ∇·σ(u0)  puis  (1/ρc²) p̈0 = ü0·n sur l'interface (sens faible)
    let u0 = uh
        aa(a_, v) = ∫(ρi * (v ⋅ a_))dΩi
        ba(v) = ∫(-(ε(v) ⊙ (law.σlin ∘ (ε(u0), ε(u0), sh, Th))) - ε(v) ⊙ (law.σth ∘ (ε(u0), sh, Th)) - kspring * (v ⋅ u0))dΩi
        a0 = solve(AffineFEOperator(aa, ba, Uu, Vu)); au .= get_free_dof_values(a0)
        ap(q, r) = ∫(r * q / (ρw * cw^2))dΩw
        bp(r) = ∫(r.minus * (a0.plus ⋅ nint))dΓ
        pdd .= get_free_dof_values(solve(AffineFEOperator(ap, bp, Up, Vp)))
    end
    wpot = copy(zp)                                      # ∫ p dt (vitesse de l'eau = -∇w/ρ)
    nt = ceil(Int, p.t_dyn / dt)
    snaps = Set(round.(Int, range(nt / p.nsnap, nt, length=p.nsnap)))
    Eout = 0.0
    W_0 = welast(uh, sh, Th); Ef_0 = efrac(sh)
    trace = NTuple{8,Float64}[]
    Pout(ph) = sum(∫(ph * ph / (ρw * cw))dΓo)
    Pprev = 0.0
    td = time()
    for it in 1:nt
        un = get_free_dof_values(uh)
        ũ = un .+ dt .* vu .+ dt^2 * (0.5 - β) .* au
        pn = get_free_dof_values(ph)
        p̃ = pn .+ dt .* pd .+ dt^2 * (0.5 - β) .* pdd
        ṗ̃ = pd .+ (1 - γ) * dt .* pdd
        ũh = FEFunction(Uu, ũ); p̃h = FEFunction(Up, p̃); ṗ̃h = FEFunction(Up, ṗ̃)
        # Le choix « dégradé ou non » de chaque partie de σ dépend du signe de la déformation.
        # On le prend sur une estimation de u au nouveau pas, et on refait le pas jusqu'à ce
        # qu'il ne change plus : sinon la raideur bascule d'un pas à l'autre dans la fissure
        # et le schéma fabrique de l'énergie (explosion constatée sans ces passes).
        uin = FEFunction(Uu, copy(ũ))
        c1 = 1 / (β * dt^2)
        local u1, p1
        for passe in 1:p.passes_dyn
            a((u, q), (v, r)) =
                ∫(ρi * c1 * (v ⋅ u) + ε(v) ⊙ (law.σlin ∘ (ε(u), ε(uin), sh, Th)))dΩi +
                ∫(c1 / (ρw * cw^2) * r * q + 1 / ρw * (∇(r) ⋅ ∇(q)))dΩw +
                # sur l'interface, le nombre doit venir APRÈS les champs : « c1 * r.minus * … » donne un
                # terme nul à l'assemblage (constaté avec Gridap 0.20), « r.minus * … * c1 » est correct
                ∫(q.minus * (v.plus ⋅ nint) - r.minus * (u.plus ⋅ nint) * c1)dΓ +
                ∫(γ / (β * dt * ρw * cw) * r * q)dΓo
            b((v, r)) =
                ∫(ρi * c1 * (v ⋅ ũh) - ε(v) ⊙ (law.σth ∘ (ε(uin), sh, Th)))dΩi +
                ∫(c1 / (ρw * cw^2) * r * p̃h)dΩw -
                ∫(r.minus * (ũh.plus ⋅ nint) * c1)dΓ -
                ∫(1 / (ρw * cw) * r * (ṗ̃h - γ / (β * dt) * p̃h))dΓo
            op = AffineFEOperator(a, b, X, Y)
            xh = solve(op)
            unew, pnew = xh
            u1n = get_free_dof_values(unew); p1 = get_free_dof_values(pnew)
            conv = passe > 1 && maximum(abs, u1n .- u1) <= 1e-6 * maximum(abs, u1n)
            u1 = u1n
            conv && break
            uin = FEFunction(Uu, copy(u1))
        end
        au_new = c1 .* (u1 .- ũ); vu .= vu .+ dt .* ((1 - γ) .* au .+ γ .* au_new); au .= au_new
        pdd_new = c1 .* (p1 .- p̃); pd .= ṗ̃ .+ γ * dt .* pdd_new; pdd .= pdd_new
        wpot .+= 0.5 * dt .* (pn .+ p1)
        uh = FEFunction(Uu, copy(u1)); ph = FEFunction(Up, copy(p1))
        # champ de phase (Borden : H mis à jour, puis s)
        if p.rupture
            upd_H!(uh, Th)
            sh = step_s(H)
        end
        Pn = Pout(ph); Eout += 0.5 * dt * (Pprev + Pn); Pprev = Pn
        if it % 10 == 0 || it in snaps
            vh = FEFunction(Uu, vu); wh = FEFunction(Up, wpot)
            W = welast(uh, sh, Th); Ef = efrac(sh)
            Ki = sum(∫(0.5ρi * (vh ⋅ vh))dΩi)
            Ew = sum(∫(ph * ph / (2ρw * cw^2) + (∇(wh) ⋅ ∇(wh)) / (2ρw))dΩw)
            push!(trace, (it * dt, W, Ef, Ki, Ew, Eout, Pn, smin(sh)))
            if it in snaps
                writevtk(Ωw, joinpath(sortie, @sprintf("eau_%03d", length(trace))), cellfields=["p" => ph])
                writevtk(Ωi, joinpath(sortie, @sprintf("glace_%03d", length(trace))), cellfields=["u" => uh, "s" => sh])
                champ_csv(joinpath(sortie, @sprintf("s_dyn_%03d.csv", length(trace))), Ωi, sh)
                champ_csv(joinpath(sortie, @sprintf("p_dyn_%03d.csv", length(trace))), Ωw, ph)
                bilan = (W_0 - W) - (Ef - Ef_0) - Ki - Ew - Eout
                say(@sprintf("  t = %6.1f µs  W_el %.4g  E_frac %.4g  K_glace %.3g  E_eau %.3g  son sorti %.4g J/m  écart bilan %.2g J/m  (%.0f s)",
                    it * dt * 1e6, W, Ef, Ki, Ew, Eout, bilan, time() - td))
            end
        end
    end
    open(joinpath(sortie, "dynamique.csv"), "w") do io
        println(io, "t_s,W_el,E_frac,K_glace,E_eau,E_son_sorti,P_sortie,s_min")
        foreach(r -> println(io, join(r, ",")), trace)
    end
    last = trace[end]
    res = merge(res, (; Eson=Eout, Wdyn=last[2], Efdyn=last[3], Kfin=last[4], Ewfin=last[5],
        bilan=(W_0 - last[2]) - (last[3] - Ef_0) - last[4] - last[5] - Eout, W_0, Ef_0))
    say(@sprintf("Son rayonné (sorti par le bord) : %.4g J/m ; reste glace %.3g, eau %.3g ; écart de bilan %.3g J/m ; total %.0f s",
        Eout, last[4], last[5], res.bilan, time() - t0))
    open(joinpath(sortie, "resultats.txt"), "w") do io
        for (k, v) in pairs(res)
            k == :qs && continue
            println(io, k, " = ", v)
        end
    end
    return res
end

end # module
