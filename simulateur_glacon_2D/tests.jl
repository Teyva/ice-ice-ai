# Tests de vérification du simulateur : chaque brique est comparée à une solution exacte
# ou à une propriété qu'elle doit respecter.
# Lancer :  julia tests.jl [dossier]   (défaut resultats/tests) -> tests_resultats.txt
#
#  1. Thermique   : bloc semi-infini avec échange convectif (Robin), solution exacte de
#                   Carslaw et Jaeger, à deux maillages.
#  2. Élasticité  : dilatation thermique uniforme d'un corps libre -> contrainte nulle.
#  3. Élasticité  : disque avec température parabolique T = A r², déformation plane ->
#                   σr = αEA (b² - r²) / (4(1-ν)),  σθ = αEA (b² - 3r²) / (4(1-ν)).
#  4. Rupture     : énergie d'une fissure droite régularisée = Gc × longueur.
#  5. Ondes       : vitesse du son mesurée entre trois cercles de micros, et flux d'énergie
#                   identique à travers les trois (milieu sans pertes) ; écart p²/ρc / flux.
#  6. Maillage    : carré de 2 cm à ΔT = 38 K avec dx = 0,5 / 0,33 / 0,25 / 0,2 mm.
using Distributed, Printf
outdir = length(ARGS) >= 1 ? ARGS[1] : joinpath(@__DIR__, "resultats", "tests")
mkpath(outdir)
nprocs() == 1 && addprocs(4; exeflags=["--threads=1"])
const SRC = joinpath(@__DIR__, "src")
@everywhere include(joinpath($SRC, "Glacon2D.jl"))
@everywhere using .Glacon2D
const G = Glacon2D

out = IOBuffer()
function report(name, ok, msg)
    line = @sprintf("[%s] %s : %s", ok ? "OK " : "ÉCHEC", name, msg)
    println(line); println(out, line); flush(stdout)
end

# ---------------------------------------------------------------------------
# 1. Thermique
# ---------------------------------------------------------------------------
erfc_(x) = 1 - erf_(x)
function erf_(x)                                   # Abramowitz-Stegun 7.1.26 (erreur < 1,5e-7)
    s = sign(x); x = abs(x)
    t = 1 / (1 + 0.3275911x)
    y = 1 - (((((1.061405429t - 1.453152027)t) + 1.421413741)t - 0.284496736)t + 0.254829592)t * exp(-x^2)
    return s * y
end
"""T(x, t) dans un solide semi-infini à T0, surface en contact avec un fluide à Tf (coefficient h)."""
function robin_exact(x, t, T0, Tf, h, k, a)
    ξ = x / (2sqrt(a * t)); β = h * sqrt(a * t) / k
    arg = h * x / k + β^2
    # exp(arg)·erfc(ξ+β) calculé sans débordement
    tail = ξ + β > 5 ? exp(arg - (ξ + β)^2) / ((ξ + β) * sqrt(pi)) : exp(arg) * erfc_(ξ + β)
    return T0 + (Tf - T0) * (erfc_(ξ) - tail)
end

function test_thermique()
    errs = Float64[]
    for dx in (0.25e-3, 0.125e-3)
        p = Params(; dx, T_ice0=-18.0, T_water=20.0)
        L = 0.03; n = round(Int, L / dx) + 2
        mat = fill(G.WATER, n, n); mat[2:n-1, 2:n-1] .= G.ICE
        T = fill(p.T_ice0, n, n)
        a = p.k_i / (p.rho_i * p.c_i)
        dt = 0.2 * dx^2 / a
        t = 0.0; err = 0.0
        for tcheck in (0.25, 0.5, 1.0)
            while t < tcheck - 1e-12
                h = min(dt, tcheck - t); G.thermal_step!(T, mat, p, h); t += h
            end
            jc = n ÷ 2
            for i in 2:2+round(Int, 4e-3 / dx)               # 4 premiers mm depuis la face gauche
                x = (i - 1.5) * dx
                err = max(err, abs(T[i, jc] - robin_exact(x, t, p.T_ice0, p.T_water, p.h_w, p.k_i, a)))
            end
        end
        push!(errs, err)
    end
    Ts = robin_exact(0.0, 1.0, -18.0, 20.0, 800.0, 2.2, 2.2 / (917 * 2050))
    report("1. Thermique (Robin, solution exacte)", errs[2] < 0.5 && errs[2] < errs[1],
        @sprintf("écart max %.2f K (dx 0,25 mm) puis %.2f K (dx 0,125 mm) sur 4 mm et 1 s ; surface à 1 s : %.1f °C (exact)", errs[1], errs[2], Ts))
end

# ---------------------------------------------------------------------------
# 2 et 3. Élasticité thermique (relaxation quasi-statique)
# ---------------------------------------------------------------------------
function box_state(mask, p)
    K = G.bulk(p.E_i, p.nu_i); _, μ = G.lame(p.E_i, p.nu_i)
    ice = BitMatrix(mask)
    return G.State(fill(p.rho_i, size(mask)), ifelse.(ice, K, 0.0), ifelse.(ice, μ, 0.0), ice; dx=p.dx)
end

function test_dilatation_libre()
    p = Params(; dx=0.25e-3, L_ice=0.02)
    n = 80 + 8; mask = falses(n, n); mask[5:n-4, 5:n-4] .= true
    S = box_state(mask, p)
    ΔT = 10.0
    S.eth .= ifelse.(S.ice, p.alpha_i * ΔT, 0.0)
    G.relax!(S, p; tol=1e-8, maxit=200000)
    G.compute_stress!(S, p.k_res)
    σs = p.E_i * p.alpha_i * ΔT / (1 - p.nu_i)
    m = maximum(max(abs(S.sxx[k]), abs(S.szz[k])) for k in eachindex(S.sxx) if S.ice[k])
    report("2. Dilatation libre uniforme", m < 0.01σs,
        @sprintf("contrainte max %.3g MPa, soit %.2f %% de E·α·ΔT/(1-ν) = %.1f MPa", m / 1e6, 100m / σs, σs / 1e6))
end

function test_disque()
    res = Float64[]
    for dx in (0.25e-3, 0.125e-3)
        p = Params(; dx, L_ice=0.02)
        b = 0.01; n = 2round(Int, b / dx) + 10
        c = (n + 1) / 2
        r(i, j) = hypot(i - c, j - c) * dx
        mask = [r(i, j) <= b for i in 1:n, j in 1:n]
        S = box_state(mask, p)
        A = 10.0 / b^2                                   # 10 K d'écart centre-bord
        S.eth .= [mask[i, j] ? p.alpha_i * A * r(i, j)^2 : 0.0 for i in 1:n, j in 1:n]
        G.relax!(S, p; tol=1e-9, maxit=400000)
        G.compute_stress!(S, p.k_res)
        k0 = p.alpha_i * p.E_i * A / (4(1 - p.nu_i))
        # profil le long de l'axe x (au-dessus du centre) : σxx = σr, σzz = σθ ; on s'arrête à 0,8 b
        jc = round(Int, c); e2 = 0.0; nn = 0
        for i in round(Int, c):n
            rr = r(i, jc); rr > 0.8b && break
            e2 += (S.sxx[i, jc] - k0 * (b^2 - rr^2))^2 + (S.szz[i, jc] - k0 * (b^2 - 3rr^2))^2; nn += 2
        end
        push!(res, sqrt(e2 / nn) / (k0 * b^2))
    end
    report("3. Disque à température parabolique", res[2] < 0.05,
        @sprintf("écart RMS sur σr et σθ (r < 0,8 b) : %.1f %% (dx 0,25 mm), %.1f %% (dx 0,125 mm) de σ(centre) exact", 100res[1], 100res[2]))
end

# ---------------------------------------------------------------------------
# 4. Énergie d'une fissure droite
# ---------------------------------------------------------------------------
function test_fissure_droite()
    vals = Float64[]
    for dx in (0.25e-3, 0.125e-3)
        p = Params(; dx)
        E = Float64[]
        Ls = (0.01, 0.02)
        for Lc in Ls
            nl = round(Int, Lc / dx); pad = round(Int, 8e-3 / dx)
            nx = nl + 2pad; nz = 2pad
            mask = falses(nx, nz); mask[2:nx-1, 2:nz-1] .= true
            S = box_state(mask, p)
            S.H[pad+1:pad+nl, pad] .= 1e12                # ligne rompue (d = 1)
            for _ in 1:40
                G.pf_sweeps!(S, p, 200)
            end
            push!(E, G.fracture_energy(S, p))
        end
        push!(vals, (E[2] - E[1]) / (Ls[2] - Ls[1]) / G.Gc(p))   # par unité de longueur, effets de pointe retirés
    end
    report("4. Énergie d'une fissure droite", abs(vals[2] - 1) < 0.1,
        @sprintf("énergie / (Gc × longueur) = %.3f (dx 0,25 mm), %.3f (dx 0,125 mm) ; attendu 1", vals[1], vals[2]))
end

# ---------------------------------------------------------------------------
# 5 et 6. Ondes et maillage : simulations complètes du carré de 2 cm (ΔT = 38 K)
# ---------------------------------------------------------------------------
@everywhere function carre(; L=0.02, dx=0.25e-3, R=0.035, half=0.038)
    n = round(Int, L / dx); m = n + 4
    mask = zeros(Bool, m, m); mask[3:n+2, 3:n+2] .= true
    p = Params(; scene=:eau_infinie, dx, sponge=round(Int, 0.01 / dx), damping=false, r_bubble=-1.0, L_ice=L,
        ice_mask=mask, design_size=m * dx, ring_R=R, water_margin=half - m * dx / 2,
        t_dyn=150e-6, nsnap=0, t_max=6.0, t_check=0.02, write_outputs=false)
    r = run_simulation(p; verbose=false)
    # instant d'arrivée : la puissance dépasse 1 % de son maximum
    k = findfirst(>(0.01 * maximum(abs, r.ring_ftrace)), abs.(r.ring_ftrace))
    return (; R, dx, F=r.ring_F, E=r.ring_E, t_arr=k * r.dt_trace, t=r.events[1].t)
end

function tests_simulation()
    jobs = vcat([(:R, (; R=R)) for R in (0.02, 0.0275, 0.035)],
                [(:dx, (; dx=dx)) for dx in (0.5e-3, 1e-3 / 3, 0.2e-3)])
    res = pmap(j -> (j[1], carre(; j[2]...)), jobs)
    rings = [x[2] for x in res if x[1] == :R]
    Fs = [r.F for r in rings]
    spread = (maximum(Fs) - minimum(Fs)) / (sum(Fs) / length(Fs))
    c = (rings[3].R - rings[1].R) / (rings[3].t_arr - rings[1].t_arr)
    report("5a. Flux identique à travers trois cercles", spread < 0.05,
        @sprintf("flux %s J/m pour R = 20 / 27,5 / 35 mm : écart %.1f %%", join([@sprintf("%.4g", f) for f in Fs], " / "), 100spread))
    report("5b. Vitesse du son mesurée", abs(c / 1480 - 1) < 0.05,
        @sprintf("%.0f m/s entre les cercles de 20 et 35 mm (eau : 1480 m/s)", c))
    report("5c. p²/ρc comparé au flux", true,
        "rapport p²/ρc / flux = " * join([@sprintf("%.3f", r.E / r.F) for r in rings], " / ") * " pour R = 20 / 27,5 / 35 mm (1 = onde plane)")
    ref = rings[3]                                          # dx 0,25 mm, R 35 mm
    all = sort(vcat([x[2] for x in res if x[1] == :dx], [ref]); by=r -> -r.dx)
    msg = join([@sprintf("dx %.2f mm : %.4g J/m (×%.2f), fissure à %.2f s", r.dx * 1e3, r.F, r.F / ref.F, r.t) for r in all], " ; ")
    fine = all[end]
    report("6. Convergence en maillage", abs(fine.F / ref.F - 1) < 0.15, msg)
end

println("Tests de vérification du simulateur\n")
test_thermique()
test_dilatation_libre()
test_disque()
test_fissure_droite()
tests_simulation()
write(joinpath(outdir, "tests_resultats.txt"), take!(out))
println("\nRésultats écrits dans ", joinpath(outdir, "tests_resultats.txt"))
