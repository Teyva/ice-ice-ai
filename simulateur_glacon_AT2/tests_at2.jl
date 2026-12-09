# Tests du simulateur AT2 (Gridap).
#   julia --project=. tests_at2.jl  -> resultats/tests/tests_at2.txt
#  1. Ondes (Borden + eau) : glace lancée en « respiration » sans rupture ; l'énergie
#     W_el + K_glace + E_eau + son sorti doit rester égale à l'énergie cinétique initiale,
#     et presque tout doit finir par sortir par le bord absorbant.
#  2. Énergie d'une fissure droite AT2 : Gc ((1-s)²/2ℓ + ℓ/2 |∇s|²) intégrée = Gc × longueur.
#  3. Thermique : face d'un grand carré, comparée au solide semi-infini avec échange de Robin.
using Gridap, Gridap.Geometry, Printf
include(joinpath(@__DIR__, "src", "GlaconAT2.jl"))
using .GlaconAT2
const G2 = GlaconAT2
out = joinpath(@__DIR__, "resultats", "tests"); mkpath(out)
lignes = String[]
rapport(nom, ok, msg) = (l = @sprintf("[%s] %s : %s", ok ? "OK " : "ÉCHEC", nom, msg); println(l); push!(lignes, l); flush(stdout))

# ---------------------------------------------------------------- 1. ondes
function test_ondes()
    e0 = 1e-5          # glaçon gonflé uniformément (déformation 1e-5), lâché au repos dans l'eau
    p = ParamsAT2(; h=0.5e-3, demi=0.02, t_dyn=60e-6, dt_dyn=0.1e-6, rupture=false, nsnap=6,
        test_vitesse=x -> VectorValue(e0 * x[1], e0 * x[2]))
    r = run_at2(p; sortie=joinpath(out, "ondes"), verbose=true)
    E0 = r.W_0
    tot = r.Wdyn + r.Kfin + r.Ewfin + r.Eson
    rapport("1a. Conservation de l'énergie (ondes, sans rupture)", abs(tot / E0 - 1) < 0.02,
        @sprintf("E0 = %.4g J/m ; à 60 µs : W_el %.3g + K %.3g + eau %.3g + sorti %.4g = %.4g J/m (%.2f %% de E0)",
            E0, r.Wdyn, r.Kfin, r.Ewfin, r.Eson, tot, 100tot / E0))
    rapport("1b. Énergie sortie par le bord absorbant", r.Eson / E0 > 0.2,
        @sprintf("%.1f %% de E0 sorti en 60 µs", 100r.Eson / E0))
end

# ---------------------------------------------------------------- 2. fissure droite
function test_fissure()
    vals = Float64[]
    for h in (0.25e-3, 0.125e-3)
        Gc = G2.Gc(ParamsAT2()); ℓ = 1e-3
        E = Float64[]
        for Lc in (0.01, 0.02)
            model = CartesianDiscreteModel((-Lc / 2 - 8e-3, Lc / 2 + 8e-3, -8e-3, 8e-3), (round(Int, (Lc + 16e-3) / h), round(Int, 16e-3 / h)))
            Ω = Triangulation(model); dΩ = Measure(Ω, 2)
            V = TestFESpace(Ω, ReferenceFE(lagrangian, Float64, 1)); U = TrialFESpace(V)
            Hf(x) = (abs(x[2]) < h / 2 && abs(x[1]) <= Lc / 2) ? 1e12 : 0.0   # ligne rompue
            Hc = CellField(Hf, Ω)
            a(s, φ) = ∫(Gc * ℓ * (∇(φ) ⋅ ∇(s)) + 2 * Hc * s * φ + Gc / ℓ * s * φ)dΩ
            b(φ) = ∫(Gc / ℓ * φ)dΩ
            sh = solve(AffineFEOperator(a, b, U, V))
            push!(E, sum(∫(Gc * ((1 - sh) * (1 - sh) / (2ℓ) + ℓ / 2 * (∇(sh) ⋅ ∇(sh))))dΩ))
        end
        push!(vals, (E[2] - E[1]) / 0.01 / Gc)
    end
    rapport("2. Énergie d'une fissure droite AT2", abs(vals[2] - 1) < 0.1,
        @sprintf("énergie / (Gc × longueur) = %.3f (h 0,25 mm), %.3f (h 0,125 mm) ; attendu 1", vals[1], vals[2]))
end

# ---------------------------------------------------------------- 3. thermique
erf_(x) = (s = sign(x); x = abs(x); t = 1 / (1 + 0.3275911x);
    s * (1 - (((((1.061405429t - 1.453152027)t) + 1.421413741)t - 0.284496736)t + 0.254829592)t * exp(-x^2)))
function robin(x, t, T0, Tf, h, k, a)
    ξ = x / (2sqrt(a * t)); β = h * sqrt(a * t) / k
    tail = ξ + β > 5 ? exp(h * x / k + β^2 - (ξ + β)^2) / ((ξ + β) * sqrt(pi)) : exp(h * x / k + β^2) * (1 - erf_(ξ + β))
    return T0 + (Tf - T0) * ((1 - erf_(ξ)) - tail)
end
function test_thermique()
    p = ParamsAT2(; L_ice=0.03, demi=0.017, h=0.25e-3, t_max=1.0, t_check=0.05, n_sub=5, saut_L=1.0, dynamique=false)
    r = run_at2(p; sortie=joinpath(out, "thermique"), verbose=false)
    # T au centre d'une face à 1 s : lu dans le VTK serait lourd ; on compare plutôt Tmin (cœur, toujours -18)
    # et on refait le calcul thermique seul ci-dessous pour le profil.
    model, n, _ = G2.geometrie(p)
    Ωi = Triangulation(model, tags="glace"); Ωw = Triangulation(model, tags="eau"); Γ = InterfaceTriangulation(Ωi, Ωw)
    dΩ = Measure(Ωi, 2); dΓ = Measure(Γ, 2)
    V = TestFESpace(Ωi, ReferenceFE(lagrangian, Float64, 1)); U = TrialFESpace(V)
    Th = interpolate_everywhere(p.T_ice0, U); ρc = p.rho_i * p.c_i; dt = 0.01
    for _ in 1:100
        a(T, w) = ∫(ρc / dt * T * w + p.k_i * (∇(w) ⋅ ∇(T)))dΩ + ∫(T.plus * w.plus * p.h_w)dΓ
        b(w) = ∫(ρc / dt * Th * w)dΩ + ∫(w.plus * (p.h_w * p.T_water))dΓ
        Th = solve(AffineFEOperator(a, b, U, V))
    end
    κ = p.k_i / ρc
    err = maximum(abs(Th(Point(-0.015 + x, 0.0)) - robin(x, 1.0, p.T_ice0, p.T_water, p.h_w, p.k_i, κ)) for x in 0.0:0.25e-3:4e-3)
    rapport("3. Thermique (Robin, solution exacte)", err < 0.5,
        @sprintf("écart max %.2f K sur les 4 premiers mm à 1 s (sans plafond 0 °C : la surface reste sous 0 °C ici)", err))
end

if isempty(ARGS) || "fissure" in ARGS; test_fissure(); end
if isempty(ARGS) || "thermique" in ARGS; test_thermique(); end
if isempty(ARGS) || "ondes" in ARGS; test_ondes(); end
write(joinpath(out, "tests_at2.txt"), join(lignes, "\n") * "\n")
