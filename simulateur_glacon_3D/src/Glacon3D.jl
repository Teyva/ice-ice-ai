# =============================================================================
#  Glacon3D : version 3D du simulateur Glacon2D (même physique), en Float32,
#  écrite pour tourner sur carte graphique (CUDA.jl) ou sur CPU (threads).
#
#  Chaîne de calcul (identique au 2D, scène « eau infinie », sans amortissement)
#   1. Thermique 3D dans la glace, échange de Robin avec l'eau, surface ≤ 0 °C.
#   2. Quasi-statique sur une boîte autour du glaçon : élasticité 3D avec
#      déformation propre α ΔT, séparation d'Amor, champ de phase AT1,
#      force motrice « hybride » (énergie de traction là où la contrainte
#      principale maximale 3D dépasse gate_frac·σc). Minimisation alternée.
#   3. Amorçage instable quand le volume rompu (d > 0,5) fait un saut entre deux
#      pas thermiques : ΔV > growth_vol et ΔV > jump_factor × ΔV précédent
#      (une croissance lente et régulière autour des défauts reste quasi-statique).
#   4. Dynamique : élastodynamique vitesse-déformation sur grille décalée 3D
#      (Virieux), eau = fluide (μ = 0), couche absorbante de Cerjan, champ de
#      phase mis à jour à chaque pas.
#   5. Son : flux acoustique exact ∯∫ p (v·n) dt dA sur une sphère de micros
#      (points de Fibonacci) -> énergie rayonnée en joules (vraie 3D).
#
#  Les noyaux sont des fonctions f(i, j, k, args...) ; `launch!` les exécute
#  avec des threads (CPU) ou avec un noyau CUDA générique (gpu.jl).
#
#  Grille décalée (indices [i,j,k]) :
#   vx en (i+½,j,k), vy en (i,j+½,k), vz en (i,j,k+½) ;
#   exx, eyy, ezz, sxx, syy, szz, d, H, eth en (i,j,k) ;
#   exy, sxy en (i+½,j+½,k) ; exz, sxz en (i+½,j,k+½) ; eyz, syz en (i,j+½,k+½).
#   Cisaillement tensoriel : σij = 2 g μ εij.
# =============================================================================
module Glacon3D

using Printf
using Base.Threads

export Params3D, run3d, CPUBackend

const F = Float32

abstract type Backend end
struct CPUBackend <: Backend end

"""Exécute f(i,j,k,args...) pour (i,j,k) dans les trois intervalles."""
function launch!(::CPUBackend, f, R::NTuple{3,UnitRange{Int}}, args...)
    ri, rj, rk = R
    @threads for k in rk
        for j in rj
            @inbounds for i in ri
                f(i, j, k, args...)
            end
        end
    end
    return nothing
end
todev(::CPUBackend, A) = A
tohost(A) = Array(A)
devsync(::CPUBackend) = nothing

Base.@kwdef struct Params3D
    dx::Float64 = 0.25e-3
    L_ice::Float64 = 0.02            # côté du cube [m]
    ice_mask::Union{Nothing,Array{Bool,3}} = nothing   # forme quelconque (m³, centrée), sinon cube
    defect_mask::Union{Nothing,Array{Bool,3}} = nothing # même grille que la boîte de glace (voir make_ice)
    ring_R::Float64 = 0.022          # rayon de la sphère de micros [m]
    water_margin::Float64 = 0.003    # eau entre la sphère de micros et l'éponge [m]
    sponge::Int = 30
    # glace
    rho_i::Float64 = 917.0
    E_i::Float64 = 9.3e9
    nu_i::Float64 = 0.33
    alpha_i::Float64 = 5.1e-5
    k_i::Float64 = 2.2
    c_i::Float64 = 2050.0
    KIc::Float64 = 0.1e6
    l_pf::Float64 = 1.0e-3
    k_res::Float64 = 1e-6
    gate_frac::Float64 = 0.5
    # eau
    rho_w::Float64 = 1000.0
    c_w::Float64 = 1480.0
    # thermique
    T_ice0::Float64 = -18.0
    T_water::Float64 = 20.0
    h_w::Float64 = 800.0
    t_check::Float64 = 0.02
    t_max::Float64 = 6.0
    growth_vol::Float64 = 2e-9       # [m³]
    mode::Symbol = :complet          # :simple (premier événement) ou :complet (enchaînement jusqu’à t_max)
    max_events::Int = 6
    jump_factor::Float64 = 3.0       # amorçage = saut : ΔV > growth_vol ET ΔV > jump_factor × ΔV du pas précédent
    relax_tol::Float64 = 1e-6
    # dynamique
    t_dyn::Float64 = 100e-6
    n_pf_sweeps::Int = 2
    cfl::Float64 = 0.6
    nsnap::Int = 40
    trace_every::Int = 4
    # sauvegarde des ondes 3D (pour un film) : "" = non
    ondes3d_dir::String = ""
    ondes3d_stride::Int = 1          # garder une maille sur ondes3d_stride dans chaque direction
end

lame(E, ν) = (E * ν / ((1 + ν) * (1 - 2ν)), E / (2 * (1 + ν)))
bulk(E, ν) = E / (3 * (1 - 2ν))
Gc(p) = p.KIc^2 * (1 - p.nu_i^2) / p.E_i
sigma_c(p) = sqrt(3 * p.E_i * Gc(p) / (8 * p.l_pf))

@inline harm4(a, b, c, d) = (a > 0 && b > 0 && c > 0 && d > 0) ? 4 / (1 / a + 1 / b + 1 / c + 1 / d) : zero(a)

# -----------------------------------------------------------------------------
#  État : NamedTuple de tableaux 3D (CPU Array ou CuArray)
# -----------------------------------------------------------------------------
function make_state(be, ρ::Array{F,3}, K::Array{F,3}, μ::Array{F,3}, ice::Array{Bool,3})
    n1, n2, n3 = size(ρ)
    bx = zeros(F, size(ρ)); by = zeros(F, size(ρ)); bz = zeros(F, size(ρ))
    mxy = zeros(F, size(ρ)); mxz = zeros(F, size(ρ)); myz = zeros(F, size(ρ))
    @threads for k in 1:n3
        for j in 1:n2, i in 1:n1
            i < n1 && (bx[i, j, k] = 2 / (ρ[i, j, k] + ρ[i+1, j, k]))
            j < n2 && (by[i, j, k] = 2 / (ρ[i, j, k] + ρ[i, j+1, k]))
            k < n3 && (bz[i, j, k] = 2 / (ρ[i, j, k] + ρ[i, j, k+1]))
            (i < n1 && j < n2) && (mxy[i, j, k] = harm4(μ[i, j, k], μ[i+1, j, k], μ[i, j+1, k], μ[i+1, j+1, k]))
            (i < n1 && k < n3) && (mxz[i, j, k] = harm4(μ[i, j, k], μ[i+1, j, k], μ[i, j, k+1], μ[i+1, j, k+1]))
            (j < n2 && k < n3) && (myz[i, j, k] = harm4(μ[i, j, k], μ[i, j+1, k], μ[i, j, k+1], μ[i, j+1, k+1]))
        end
    end
    z() = todev(be, zeros(F, size(ρ)))
    d = todev
    return (; bx=d(be, bx), by=d(be, by), bz=d(be, bz), K=d(be, K), mu=d(be, μ),
        mxy=d(be, mxy), mxz=d(be, mxz), myz=d(be, myz), ice=d(be, ice),
        eth=z(), d=z(), H=z(), geff=z(), tmp=z(),
        vx=z(), vy=z(), vz=z(),
        exx=z(), eyy=z(), ezz=z(), exy=z(), exz=z(), eyz=z(),
        sxx=z(), syy=z(), szz=z(), sxy=z(), sxz=z(), syz=z())
end

full(S) = (2:size(S.d, 1)-1, 2:size(S.d, 2)-1, 2:size(S.d, 3)-1)

# -----------------------------------------------------------------------------
#  Noyaux
# -----------------------------------------------------------------------------
@inline function cerjan_w(i, j, k, n1, n2, n3, nsp, a)
    dd = min(i - 1, n1 - i, j - 1, n2 - j, k - 1, n3 - k)
    dd < nsp || return one(F)
    x = a * F(nsp - dd)
    return exp(-x * x)
end

function k_v!(i, j, k, S, c, damp, nsp, a)
    @inbounds begin
        n1, n2, n3 = size(S.d)
        w = nsp > 0 ? cerjan_w(i, j, k, n1, n2, n3, nsp, a) : one(F)
        S.vx[i, j, k] = w * damp * (S.vx[i, j, k] + c * S.bx[i, j, k] * ((S.sxx[i+1, j, k] - S.sxx[i, j, k]) +
                                    (S.sxy[i, j, k] - S.sxy[i, j-1, k]) + (S.sxz[i, j, k] - S.sxz[i, j, k-1])))
        S.vy[i, j, k] = w * damp * (S.vy[i, j, k] + c * S.by[i, j, k] * ((S.sxy[i, j, k] - S.sxy[i-1, j, k]) +
                                    (S.syy[i, j+1, k] - S.syy[i, j, k]) + (S.syz[i, j, k] - S.syz[i, j, k-1])))
        S.vz[i, j, k] = w * damp * (S.vz[i, j, k] + c * S.bz[i, j, k] * ((S.sxz[i, j, k] - S.sxz[i-1, j, k]) +
                                    (S.syz[i, j, k] - S.syz[i, j-1, k]) + (S.szz[i, j, k+1] - S.szz[i, j, k])))
    end
    return nothing
end

function k_strain!(i, j, k, S, c, nsp, a)
    @inbounds begin
        n1, n2, n3 = size(S.d)
        w = nsp > 0 ? cerjan_w(i, j, k, n1, n2, n3, nsp, a) : one(F)
        h = F(0.5)
        S.exx[i, j, k] = w * (S.exx[i, j, k] + c * (S.vx[i, j, k] - S.vx[i-1, j, k]))
        S.eyy[i, j, k] = w * (S.eyy[i, j, k] + c * (S.vy[i, j, k] - S.vy[i, j-1, k]))
        S.ezz[i, j, k] = w * (S.ezz[i, j, k] + c * (S.vz[i, j, k] - S.vz[i, j, k-1]))
        S.exy[i, j, k] = w * (S.exy[i, j, k] + c * h * ((S.vx[i, j+1, k] - S.vx[i, j, k]) + (S.vy[i+1, j, k] - S.vy[i, j, k])))
        S.exz[i, j, k] = w * (S.exz[i, j, k] + c * h * ((S.vx[i, j, k+1] - S.vx[i, j, k]) + (S.vz[i+1, j, k] - S.vz[i, j, k])))
        S.eyz[i, j, k] = w * (S.eyz[i, j, k] + c * h * ((S.vy[i, j, k+1] - S.vy[i, j, k]) + (S.vz[i, j+1, k] - S.vz[i, j, k])))
    end
    return nothing
end

function k_stress_c!(i, j, k, S, kres)
    @inbounds begin
        e = S.eth[i, j, k]
        tr3 = S.exx[i, j, k] + S.eyy[i, j, k] + S.ezz[i, j, k] - 3e
        dd = S.d[i, j, k]
        g = S.ice[i, j, k] ? (1 - dd)^2 + kres : one(F)
        S.geff[i, j, k] = g
        K = S.K[i, j, k]
        vol = tr3 >= 0 ? g * K * tr3 : K * tr3
        m2 = 2g * S.mu[i, j, k]
        t = e + tr3 / 3
        S.sxx[i, j, k] = vol + m2 * (S.exx[i, j, k] - t)
        S.syy[i, j, k] = vol + m2 * (S.eyy[i, j, k] - t)
        S.szz[i, j, k] = vol + m2 * (S.ezz[i, j, k] - t)
    end
    return nothing
end

function k_stress_e!(i, j, k, S)
    @inbounds begin
        q = F(0.25)
        m = S.mxy[i, j, k]
        S.sxy[i, j, k] = m > 0 ? 2q * (S.geff[i, j, k] + S.geff[i+1, j, k] + S.geff[i, j+1, k] + S.geff[i+1, j+1, k]) * m * S.exy[i, j, k] : zero(F)
        m = S.mxz[i, j, k]
        S.sxz[i, j, k] = m > 0 ? 2q * (S.geff[i, j, k] + S.geff[i+1, j, k] + S.geff[i, j, k+1] + S.geff[i+1, j, k+1]) * m * S.exz[i, j, k] : zero(F)
        m = S.myz[i, j, k]
        S.syz[i, j, k] = m > 0 ? 2q * (S.geff[i, j, k] + S.geff[i, j+1, k] + S.geff[i, j, k+1] + S.geff[i, j+1, k+1]) * m * S.eyz[i, j, k] : zero(F)
    end
    return nothing
end

"""Plus grande valeur propre d'un tenseur symétrique 3×3 (formule trigonométrique)."""
@inline function eigmax3(a11, a22, a33, a12, a13, a23)
    p1 = a12 * a12 + a13 * a13 + a23 * a23
    q = (a11 + a22 + a33) / 3
    p1 <= F(1e-30) * (a11 * a11 + a22 * a22 + a33 * a33 + F(1e-30)) && return max(a11, a22, a33)
    b11 = a11 - q; b22 = a22 - q; b33 = a33 - q
    p2 = b11 * b11 + b22 * b22 + b33 * b33 + 2p1
    p = sqrt(p2 / 6)
    detB = b11 * (b22 * b33 - a23 * a23) - a12 * (a12 * b33 - a23 * a13) + a13 * (a12 * a23 - b22 * a13)
    r = detB / (2 * p * p * p)
    r = clamp(r, -one(F), one(F))
    φ = acos(r) / 3
    return q + 2p * cos(φ)
end

@inline function edge_avg(A, M, i1, j1, k1, i2, j2, k2, i3, j3, k3, i4, j4, k4)
    s = zero(F)
    @inbounds begin
        M[i1, j1, k1] > 0 && (s += A[i1, j1, k1])
        M[i2, j2, k2] > 0 && (s += A[i2, j2, k2])
        M[i3, j3, k3] > 0 && (s += A[i3, j3, k3])
        M[i4, j4, k4] > 0 && (s += A[i4, j4, k4])
    end
    return F(0.25) * s
end

"""Force motrice hybride ψ+ (énergie de traction d'Amor, seulement si σ1 ≥ gate)."""
function k_H!(i, j, k, S, gate)
    @inbounds begin
        S.ice[i, j, k] || return nothing
        e = S.eth[i, j, k]
        tr3 = S.exx[i, j, k] + S.eyy[i, j, k] + S.ezz[i, j, k] - 3e
        tr3 > 0 || return nothing
        exy = edge_avg(S.exy, S.mxy, i - 1, j - 1, k, i, j - 1, k, i - 1, j, k, i, j, k)
        exz = edge_avg(S.exz, S.mxz, i - 1, j, k - 1, i, j, k - 1, i - 1, j, k, i, j, k)
        eyz = edge_avg(S.eyz, S.myz, i, j - 1, k - 1, i, j, k - 1, i, j - 1, k, i, j, k)
        t = e + tr3 / 3
        dxx = S.exx[i, j, k] - t; dyy = S.eyy[i, j, k] - t; dzz = S.ezz[i, j, k] - t
        K = S.K[i, j, k]; μ = S.mu[i, j, k]
        s1 = eigmax3(K * tr3 + 2μ * dxx, K * tr3 + 2μ * dyy, K * tr3 + 2μ * dzz, 2μ * exy, 2μ * exz, 2μ * eyz)
        s1 < gate && return nothing
        ψ = F(0.5) * K * tr3 * tr3 + μ * (dxx * dxx + dyy * dyy + dzz * dzz + 2 * (exy * exy + exz * exz + eyz * eyz))
        ψ > S.H[i, j, k] && (S.H[i, j, k] = ψ)
    end
    return nothing
end

"""Gauss-Seidel projeté, damier rouge/noir, AT1. Écrit max(δ) dans tmp si track."""
function k_pf!(i, j, k, S, parity, a, c, track)
    @inbounds begin
        ((i + j + k) & 1 == parity && S.ice[i, j, k]) || return nothing
        Σ = zero(F); nn = 0
        S.ice[i+1, j, k] && (Σ += S.d[i+1, j, k]; nn += 1)
        S.ice[i-1, j, k] && (Σ += S.d[i-1, j, k]; nn += 1)
        S.ice[i, j+1, k] && (Σ += S.d[i, j+1, k]; nn += 1)
        S.ice[i, j-1, k] && (Σ += S.d[i, j-1, k]; nn += 1)
        S.ice[i, j, k+1] && (Σ += S.d[i, j, k+1]; nn += 1)
        S.ice[i, j, k-1] && (Σ += S.d[i, j, k-1]; nn += 1)
        h2 = 2S.H[i, j, k]
        d0 = S.d[i, j, k]
        dn = (h2 - a + c * Σ) / (h2 + nn * c)
        dn = clamp(dn, d0, one(F))
        track && (S.tmp[i, j, k] = max(S.tmp[i, j, k], dn - d0))
        S.d[i, j, k] = dn
    end
    return nothing
end

function k_thermal!(i, j, k, Tn, T, ice, kdx2, hdx, Tw, dtrc)
    @inbounds begin
        if !ice[i, j, k]
            Tn[i, j, k] = T[i, j, k]
            return nothing
        end
        t = T[i, j, k]; q = zero(F)
        q += ice[i+1, j, k] ? kdx2 * (T[i+1, j, k] - t) : hdx * (Tw - t)
        q += ice[i-1, j, k] ? kdx2 * (T[i-1, j, k] - t) : hdx * (Tw - t)
        q += ice[i, j+1, k] ? kdx2 * (T[i, j+1, k] - t) : hdx * (Tw - t)
        q += ice[i, j-1, k] ? kdx2 * (T[i, j-1, k] - t) : hdx * (Tw - t)
        q += ice[i, j, k+1] ? kdx2 * (T[i, j, k+1] - t) : hdx * (Tw - t)
        q += ice[i, j, k-1] ? kdx2 * (T[i, j, k-1] - t) : hdx * (Tw - t)
        Tn[i, j, k] = min(t + dtrc * q, zero(F))
    end
    return nothing
end

"""Densité d'énergie de fissuration AT1 (dans tmp)."""
function k_efrac!(i, j, k, S, a, l2, dx)
    @inbounds begin
        if !S.ice[i, j, k]
            S.tmp[i, j, k] = zero(F); return nothing
        end
        dd = S.d[i, j, k]
        gx = S.ice[i+1, j, k] ? (S.d[i+1, j, k] - dd) / dx : zero(F)
        gy = S.ice[i, j+1, k] ? (S.d[i, j+1, k] - dd) / dx : zero(F)
        gz = S.ice[i, j, k+1] ? (S.d[i, j, k+1] - dd) / dx : zero(F)
        S.tmp[i, j, k] = a * (dd + l2 * (gx * gx + gy * gy + gz * gz))
    end
    return nothing
end

"""Densité d'énergie élastique de la glace (dans tmp), cisaillement des arêtes compté via la moyenne."""
function k_eel!(i, j, k, S)
    @inbounds begin
        if !S.ice[i, j, k]
            S.tmp[i, j, k] = zero(F); return nothing
        end
        e = S.eth[i, j, k]
        tr3 = S.exx[i, j, k] + S.eyy[i, j, k] + S.ezz[i, j, k] - 3e
        g = S.geff[i, j, k]
        t = e + tr3 / 3
        dxx = S.exx[i, j, k] - t; dyy = S.eyy[i, j, k] - t; dzz = S.ezz[i, j, k] - t
        exy = edge_avg(S.exy, S.mxy, i - 1, j - 1, k, i, j - 1, k, i - 1, j, k, i, j, k)
        exz = edge_avg(S.exz, S.mxz, i - 1, j, k - 1, i, j, k - 1, i - 1, j, k, i, j, k)
        eyz = edge_avg(S.eyz, S.myz, i, j - 1, k - 1, i, j, k - 1, i, j - 1, k, i, j, k)
        S.tmp[i, j, k] = (tr3 >= 0 ? g : one(F)) * F(0.5) * S.K[i, j, k] * tr3 * tr3 +
                         g * S.mu[i, j, k] * (dxx * dxx + dyy * dyy + dzz * dzz + 2 * (exy * exy + exz * exz + eyz * eyz))
    end
    return nothing
end

"""Micros : flux p(v·n) et p²/(ρc) sur la sphère ; cumul dans acc, valeur instantanée dans inst."""
function k_mics!(m, _j, _k, S, pt0, mi, mj, mk, nx, ny, nz, accF, accE, instF, instE, dA, dt, rc)
    @inbounds begin
        i = mi[m]; j = mj[m]; k = mk[m]
        p = -((S.sxx[i, j, k] + S.syy[i, j, k] + S.szz[i, j, k]) - pt0[i, j, k]) / 3
        vxc = F(0.5) * (S.vx[i-1, j, k] + S.vx[i, j, k])
        vyc = F(0.5) * (S.vy[i, j-1, k] + S.vy[i, j, k])
        vzc = F(0.5) * (S.vz[i, j, k-1] + S.vz[i, j, k])
        f = p * (vxc * nx[m] + vyc * ny[m] + vzc * nz[m]) * dA
        eE = p * p * rc * dA
        instF[m] = f; instE[m] = eE
        accF[m] += f * dt; accE[m] += eE * dt
    end
    return nothing
end

"""Énergie cinétique (+ potentielle acoustique dans l'eau) par maille, dans tmp.
sel = 1 : glace ; sel = 2 : eau à l'intérieur de la sphère de rayon Rc (en mailles, centre c0)."""
function k_kin!(i, j, k, S, pt0, sel, c0, Rc2)
    @inbounds begin
        ic = S.ice[i, j, k]
        r2 = (F(i) - F(0.5) - c0)^2 + (F(j) - F(0.5) - c0)^2 + (F(k) - F(0.5) - c0)^2
        ok = sel == 1 ? ic : (!ic && r2 < Rc2)
        if !ok
            S.tmp[i, j, k] = zero(F); return nothing
        end
        h = F(0.5)
        vx = h * (S.vx[i-1, j, k] + S.vx[i, j, k]); vy = h * (S.vy[i, j-1, k] + S.vy[i, j, k]); vz = h * (S.vz[i, j, k-1] + S.vz[i, j, k])
        ρ = (1 / S.bx[i-1, j, k] + 1 / S.bx[i, j, k] + 1 / S.by[i, j-1, k] + 1 / S.by[i, j, k] + 1 / S.bz[i, j, k-1] + 1 / S.bz[i, j, k]) / 6
        e = h * ρ * (vx * vx + vy * vy + vz * vz)
        if !ic
            p = ((S.sxx[i, j, k] + S.syy[i, j, k] + S.szz[i, j, k]) - pt0[i, j, k]) / 3
            e += p * p / (2 * S.K[i, j, k])
        end
        S.tmp[i, j, k] = e
    end
    return nothing
end

# -----------------------------------------------------------------------------
#  Étapes composées
# -----------------------------------------------------------------------------
function stress!(be, S, kres)
    launch!(be, k_stress_c!, full(S), S, F(kres))
    launch!(be, k_stress_e!, (1:size(S.d, 1)-1, 1:size(S.d, 2)-1, 1:size(S.d, 3)-1), S)
end

function pf_sweeps!(be, S, p, n, R; track=false)
    G = Gc(p); l = p.l_pf
    a = F(3G / (8l)); c = F(3G * l / (4 * p.dx^2))
    track && fill!(S.tmp, zero(F))
    for _ in 1:n, par in 0:1
        launch!(be, k_pf!, R, S, par, a, c, track)
    end
    return track ? Float64(maximum(S.tmp)) : 0.0
end

function relax!(be, S, p, prev; tol=1e-6, maxit=40000)
    K = bulk(p.E_i, p.nu_i); _, μi = lame(p.E_i, p.nu_i)
    cp = sqrt((K + 4μi / 3) / p.rho_i); cs = sqrt(μi / p.rho_i)
    dt = 0.6 * p.dx / (cp * sqrt(3))
    c = F(dt / p.dx)
    damp = F(1 - 2π * cs / p.L_ice * dt)
    ref = Float64(maximum(abs, S.eth)) + 1e-12
    copyto!(prev, S.exx)
    stress!(be, S, p.k_res)
    it = 0
    while it < maxit
        for _ in 1:200
            launch!(be, k_v!, full(S), S, c, damp, 0, 0f0)
            launch!(be, k_strain!, full(S), S, c, 0, 0f0)
            stress!(be, S, p.k_res)
        end
        it += 200
        ch = Float64(mapreduce((a, b, m, dd) -> (m && dd < 0.5f0) ? abs(a - b) : 0f0, max, S.exx, prev, S.ice, S.d))
        copyto!(prev, S.exx)
        ch < tol * ref && break
    end
    return it
end

crack_vol(S, dx) = count(>(0.5f0), S.d) * dx^3

function efrac(be, S, p)
    G = Gc(p); l = p.l_pf
    launch!(be, k_efrac!, full(S), S, F(3G / (8l)), F(l^2), F(p.dx))
    return Float64(sum(S.tmp)) * p.dx^3
end

function eelastic(be, S, p)
    stress!(be, S, p.k_res)
    launch!(be, k_eel!, full(S), S)
    return Float64(sum(S.tmp)) * p.dx^3
end

# -----------------------------------------------------------------------------
#  Géométrie
# -----------------------------------------------------------------------------
"""Domaine complet : n³ mailles, glace au centre. Retourne (n, ice::Array{Bool,3})."""
function geometry(p::Params3D)
    dx = p.dx
    half = max(p.L_ice * sqrt(3) / 2, p.ring_R) + p.water_margin
    n = 2round(Int, half / dx) + 2p.sponge
    ice = falses(n, n, n)
    if p.ice_mask === nothing
        c = n * dx / 2
        for k in 1:n, j in 1:n, i in 1:n
            x = (i - 0.5) * dx - c; y = (j - 0.5) * dx - c; z = (k - 0.5) * dx - c
            (abs(x) <= p.L_ice / 2 && abs(y) <= p.L_ice / 2 && abs(z) <= p.L_ice / 2) && (ice[i, j, k] = true)
        end
    else
        m = size(p.ice_mask, 1); o = n ÷ 2 - m ÷ 2
        for k in 1:m, j in 1:m, i in 1:m
            p.ice_mask[i, j, k] && (ice[o+i, o+j, o+k] = true)
        end
    end
    return n, Array{Bool,3}(ice)
end

"""Boîte de la glace (marge de 4 mailles) dans le domaine complet."""
function ice_box(ice)
    idx = findall(ice)
    lo = ntuple(a -> minimum(I[a] for I in idx) - 4, 3)
    hi = ntuple(a -> maximum(I[a] for I in idx) + 4, 3)
    return lo, hi
end

function fibonacci_sphere(N)
    ga = π * (3 - sqrt(5))
    pts = Vector{NTuple{3,Float64}}(undef, N)
    for m in 0:N-1
        z = 1 - 2 * (m + 0.5) / N
        r = sqrt(1 - z^2)
        θ = ga * m
        pts[m+1] = (r * cos(θ), r * sin(θ), z)
    end
    return pts
end

writebin(path, A) = open(io -> write(io, Float32.(A)), path, "w")

"""Écrit un fichier VTK ImageData (.vti, binaire brut) avec les champs nommés (tableaux 3D de même taille).
origin et spacing en mm. ParaView regroupe automatiquement nom_001.vti, nom_002.vti… en série temporelle."""
function write_vti(path, fields::Vector{<:Pair}, origin, spacing)
    sz = size(last(first(fields)))
    nb = prod(sz) * 4
    open(path, "w") do io
        print(io, "<?xml version=\"1.0\"?>\n<VTKFile type=\"ImageData\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\">\n",
            "<ImageData WholeExtent=\"0 $(sz[1]-1) 0 $(sz[2]-1) 0 $(sz[3]-1)\" Origin=\"$(origin[1]) $(origin[2]) $(origin[3])\" Spacing=\"$spacing $spacing $spacing\">\n",
            "<Piece Extent=\"0 $(sz[1]-1) 0 $(sz[2]-1) 0 $(sz[3]-1)\">\n<PointData Scalars=\"$(first(first(fields)))\">\n")
        for (k, (name, _)) in enumerate(fields)
            print(io, "<DataArray type=\"Float32\" Name=\"$name\" format=\"appended\" offset=\"$((k-1)*(nb+8))\"/>\n")
        end
        print(io, "</PointData>\n</Piece>\n</ImageData>\n<AppendedData encoding=\"raw\">\n_")
        for (_, A) in fields
            write(io, UInt64(nb)); write(io, vec(Array{Float32}(A)))
        end
        print(io, "\n</AppendedData>\n</VTKFile>\n")
    end
end

# -----------------------------------------------------------------------------
#  Simulation : quasi-statique -> amorçage -> dynamique, enchaînée (mode :complet)
# -----------------------------------------------------------------------------
function run3d(p::Params3D, be::Backend=CPUBackend(); outdir="sortie3d", verbose=true)
    mkpath(outdir)
    say(args...) = verbose && (println(args...); flush(stdout))
    tstart = time()
    n, ice = geometry(p)
    Ki = bulk(p.E_i, p.nu_i); _, μi = lame(p.E_i, p.nu_i)
    G = Gc(p); l = p.l_pf
    say(@sprintf("Grille %d³ = %.1f M mailles (dx = %.3f mm), backend %s, mode %s ; Gc = %.2f J/m², σc = %.2f MPa",
        n, n^3 / 1e6, p.dx * 1e3, nameof(typeof(be)), p.mode, G, sigma_c(p) / 1e6))

    # ---------------- boîte quasi-statique ----------------
    lo, hi = ice_box(ice)
    R = (lo[1]:hi[1], lo[2]:hi[2], lo[3]:hi[3])
    iceb = ice[R...]
    sz = size(iceb)
    B = make_state(be, fill(F(p.rho_i), sz), F.(ifelse.(iceb, Ki, 0.0)), F.(ifelse.(iceb, μi, 0.0)), iceb)
    if p.defect_mask !== nothing
        @assert size(p.defect_mask) == sz "defect_mask doit avoir la taille de la boîte $(sz)"
        dm = p.defect_mask .& iceb
        B.d .= todev(be, F.(dm))
        B.H .= todev(be, F.(ifelse.(dm, 1f12, 0f0)))
        pf_sweeps!(be, B, p, 400, full(B))
        say(@sprintf("Défauts : %d mailles, volume régularisé d>0,5 = %.1f mm³", count(dm), crack_vol(B, p.dx) * 1e9))
    end
    V_ref = crack_vol(B, p.dx)
    T = todev(be, fill(F(p.T_ice0), sz)); Tn = similar(T); copyto!(Tn, T)
    κ = p.k_i / (p.rho_i * p.c_i)
    dt_th = 0.12 * p.dx^2 / κ
    nsub = max(1, ceil(Int, p.t_check / dt_th)); dt_th = p.t_check / nsub
    ψthr = 3G / (16l)
    gate = F(p.gate_frac * sigma_c(p))
    prev = similar(B.exx)
    saved = [similar(B.exx) for _ in 1:8]
    savelist(S) = (S.exx, S.eyy, S.ezz, S.exy, S.exz, S.eyz, S.d, S.H)

    # ---------------- domaine complet (alloué une fois) ----------------
    ρ = fill(F(p.rho_w), n, n, n); Kf = fill(F(p.rho_w * p.c_w^2), n, n, n); μf = zeros(F, n, n, n)
    ρ[ice] .= p.rho_i; Kf[ice] .= Ki; μf[ice] .= μi
    S = make_state(be, ρ, Kf, μf, ice)
    ρ = Kf = μf = nothing
    GC.gc()
    pt0 = similar(S.sxx)
    vS(A) = view(A, R...)
    N = max(2000, round(Int, 4π * p.ring_R^2 / p.dx^2))
    c0 = n * p.dx / 2
    pts = fibonacci_sphere(N)
    mi = todev(be, Int32[floor(Int, (c0 + p.ring_R * q[1]) / p.dx) + 1 for q in pts])
    mj = todev(be, Int32[floor(Int, (c0 + p.ring_R * q[2]) / p.dx) + 1 for q in pts])
    mk = todev(be, Int32[floor(Int, (c0 + p.ring_R * q[3]) / p.dx) + 1 for q in pts])
    nxv = todev(be, F[q[1] for q in pts]); nyv = todev(be, F[q[2] for q in pts]); nzv = todev(be, F[q[3] for q in pts])
    accF = todev(be, zeros(F, N)); accE = todev(be, zeros(F, N)); instF = todev(be, zeros(F, N)); instE = todev(be, zeros(F, N))
    dA = F(4π * p.ring_R^2 / N)
    rc = F(1 / (p.rho_w * p.c_w))
    cmax = sqrt((Ki + 4μi / 3) / p.rho_i)
    dt = p.cfl * p.dx / (cmax * sqrt(3))
    nt = ceil(Int, p.t_dyn / dt)
    c = F(dt / p.dx)
    asp = F(0.015 * 40 / p.sponge)
    jm = n ÷ 2
    apf = F(3G / (8l)); cpf = F(3G * l / (4 * p.dx^2))
    writebin(joinpath(outdir, "materiaux.bin"), [ice[i, jm, k] ? 3 : 2 for i in 1:n, k in 1:n])
    if !isempty(p.ondes3d_dir)
        mkpath(p.ondes3d_dir)
        open(io -> println(io, "image,evenement,t_evenement_s,t_dyn_s"), joinpath(p.ondes3d_dir, "instants.csv"), "w")
        o = -(n / 2 - 0.5) * p.dx * 1e3
        write_vti(joinpath(p.ondes3d_dir, "glace.vti"), ["glace" => Float32.(ice)], (o, o, o), p.dx * 1e3)
        say("Ondes 3D sauvegardées dans ", p.ondes3d_dir, @sprintf(" (%.0f Mo par instant)", 4 * cld(n, p.ondes3d_stride)^3 / 1e6))
    end
    writebin(joinpath(outdir, "endommagement_initial.bin"), tohost(B.d[:, jm-lo[2]+1, :]) |> A -> (Z = zeros(F, n, n); Z[R[1], R[3]] .= A; Z))
    say(@sprintf("Dynamique : %d pas de %.1f ns par événement, sphère de %d micros à R = %.0f mm", nt, dt * 1e9, N, p.ring_R * 1e3))

    t_th = 0.0
    qs_log = NTuple{5,Float64}[]
    events = NamedTuple[]
    tr_rows = NTuple{6,Float64}[]
    hist = NTuple{3,Float64}[]
    snap_t = Float64[]; snap_ev = Float64[]; nsn = 0
    t_qs = 0.0; t_dynwall = 0.0
    while t_th < p.t_max - 1e-9 && length(events) < p.max_events
        # ---------- quasi-statique jusqu'au prochain amorçage instable ----------
        tq = time()
        initiated = false
        dV_prev = 0.0
        while t_th < p.t_max - 1e-9
            for _ in 1:nsub
                launch!(be, k_thermal!, full(B), Tn, T, B.ice, F(p.k_i / p.dx^2), F(p.h_w / p.dx), F(p.T_water), F(dt_th / (p.rho_i * p.c_i)))
                T, Tn = Tn, T
            end
            t_th += p.t_check
            B.eth .= ifelse.(B.ice, F(p.alpha_i) .* (T .- F(p.T_ice0)), 0f0)
            nit = relax!(be, B, p, prev; tol=p.relax_tol)
            for (s, a) in zip(saved, savelist(B)); copyto!(s, a); end
            for _ in 1:8
                launch!(be, k_H!, full(B), B, gate)
                Float64(maximum(B.H)) < ψthr && break
                δ = pf_sweeps!(be, B, p, 300, full(B); track=true)
                δ < 1e-4 && break
                nit += relax!(be, B, p, prev; tol=p.relax_tol)
            end
            V = crack_vol(B, p.dx)
            Tmin = Float64(minimum(ifelse.(B.ice, T, 1f3)))
            push!(qs_log, (t_th, Tmin, V, nit, length(events)))
            say(@sprintf("  t = %5.2f s  Tmin = %6.2f °C  volume rompu = %7.2f mm³  (%d it, %.0f s)", t_th, Tmin, V * 1e9, nit, time() - tstart))
            dV = V - V_ref
            if dV > p.growth_vol && dV > p.jump_factor * dV_prev
                initiated = true
                break
            end
            dV_prev = max(dV, 0.0)       # croissance stable : on la suit sans lancer la dynamique
            V_ref = max(V_ref, V)
        end
        t_qs += time() - tq
        initiated || break
        for (s, a) in zip(saved, savelist(B)); copyto!(a, s); end
        ne = length(events) + 1
        say(@sprintf("Événement %d : amorçage instable à t = %.2f s", ne, t_th))

        # ---------- dynamique sur le domaine complet ----------
        for A in (S.vx, S.vy, S.vz, S.exx, S.eyy, S.ezz, S.exy, S.exz, S.eyz, S.eth, S.d, S.H)
            fill!(A, 0f0)
        end
        bi = B.ice
        vS(S.exx) .= ifelse.(bi, B.exx, 0f0); vS(S.eyy) .= ifelse.(bi, B.eyy, 0f0); vS(S.ezz) .= ifelse.(bi, B.ezz, 0f0)
        vS(S.eth) .= ifelse.(bi, B.eth, 0f0); vS(S.d) .= ifelse.(bi, B.d, 0f0); vS(S.H) .= ifelse.(bi, B.H, 0f0)
        vS(S.exy) .= ifelse.(B.mxy .> 0, B.exy, 0f0); vS(S.exz) .= ifelse.(B.mxz .> 0, B.exz, 0f0); vS(S.eyz) .= ifelse.(B.myz .> 0, B.eyz, 0f0)
        stress!(be, S, p.k_res)
        pt0 .= S.sxx .+ S.syy .+ S.szz
        E0 = efrac(be, S, p)
        Wel0 = eelastic(be, S, p)
        Vc0 = crack_vol(S, p.dx)
        F_before = Float64(sum(accF)); E_before = Float64(sum(accE))
        snap_steps = Set(round.(Int, range(nt / p.nsnap, nt, length=p.nsnap)))
        t1 = time()
        for it in 1:nt
            launch!(be, k_v!, full(S), S, c, 1f0, p.sponge, asp)
            launch!(be, k_strain!, full(S), S, c, p.sponge, asp)
            stress!(be, S, p.k_res)
            launch!(be, k_H!, R, S, gate)
            for _ in 1:p.n_pf_sweeps, par in 0:1
                launch!(be, k_pf!, R, S, par, apf, cpf, false)
            end
            launch!(be, k_mics!, (1:N, 1:1, 1:1), S, pt0, mi, mj, mk, nxv, nyv, nzv, accF, accE, instF, instE, dA, F(dt), rc)
            if it % p.trace_every == 0
                push!(tr_rows, (ne, t_th, it * dt, Float64(sum(instF)), Float64(sum(instE)), Float64(sum(accF)) - F_before))
            end
            it % 50 == 0 && push!(hist, (t_th, it * dt, crack_vol(S, p.dx)))
            if it in snap_steps
                nsn += 1
                pslice = -((view(S.sxx, :, jm, :) .+ view(S.syy, :, jm, :) .+ view(S.szz, :, jm, :)) .- view(pt0, :, jm, :)) ./ 3
                writebin(joinpath(outdir, @sprintf("snap_%03d.bin", nsn)), tohost(pslice))
                writebin(joinpath(outdir, @sprintf("dmg_%03d.bin", nsn)), tohost(S.d[:, jm, :]))
                push!(snap_t, it * dt); push!(snap_ev, t_th)
                if !isempty(p.ondes3d_dir)
                    st = p.ondes3d_stride
                    p3 = -((S.sxx .+ S.syy .+ S.szz) .- pt0) ./ 3
                    ph = tohost(st == 1 ? p3 : p3[1:st:end, 1:st:end, 1:st:end])
                    p3 = nothing
                    o = -(n / 2 - 0.5) * p.dx * 1e3
                    write_vti(joinpath(p.ondes3d_dir, @sprintf("ondes_%03d.vti", nsn)), ["pression_Pa" => ph], (o, o, o), st * p.dx * 1e3)
                    ob = ntuple(a -> (lo[a] - 1 - n / 2 + 0.5) * p.dx * 1e3, 3)
                    write_vti(joinpath(p.ondes3d_dir, @sprintf("fissures_%03d.vti", nsn)), ["d" => tohost(S.d[R...])], ob, p.dx * 1e3)
                    open(io -> println(io, nsn, ",", ne, ",", t_th, ",", it * dt), joinpath(p.ondes3d_dir, "instants.csv"), "a")
                end
                if verbose && nsn % 8 == 0
                    devsync(be)
                    @printf("  pas %d/%d  t = %.1f µs  énergie au micro = %.3g J  (%.0f s)\n", it, nt, it * dt * 1e6, Float64(sum(accF)) - F_before, time() - t1)
                    flush(stdout)
                end
            end
        end
        devsync(be)
        t_dynwall += time() - t1
        Ef = efrac(be, S, p) - E0
        Wel1 = eelastic(be, S, p)
        Eflux = Float64(sum(accF)) - F_before; Ep2 = Float64(sum(accE)) - E_before
        launch!(be, k_kin!, full(S), S, pt0, 1, F(n / 2), F((p.ring_R / p.dx)^2)); Kice = Float64(sum(S.tmp)) * p.dx^3
        launch!(be, k_kin!, full(S), S, pt0, 2, F(n / 2), F((p.ring_R / p.dx)^2)); Ewat = Float64(sum(S.tmp)) * p.dx^3
        Vc1 = crack_vol(S, p.dx)
        push!(events, (; n=ne, t=t_th, Eflux, Ep2, Ef, area=Ef / G, Wel0, Wel1, Kice, Ewat, Vc0, Vc1))
        say(@sprintf("  -> son rayonné (flux p·v) %.4g J, p²/ρc %.4g J ; rupture %.4g J (aire %.0f mm²) ; Wel %.4g -> %.4g J ; reste glace %.3g J, eau %.3g J ; %.0f s",
            Eflux, Ep2, Ef, Ef / G * 1e6, Wel0, Wel1, Kice, Ewat, time() - t1))
        # retour au quasi-statique avec le glaçon fissuré
        B.d .= ifelse.(B.ice, vS(S.d), 0f0)
        B.H .= ifelse.(B.ice, vS(S.H), 0f0)
        V_ref = crack_vol(B, p.dx)
        p.mode == :simple && break
    end

    # ---------------- sorties ----------------
    open(joinpath(outdir, "quasistatique.csv"), "w") do io
        println(io, "t_s,Tmin_C,volume_rompu_m3,iterations,evenements_avant")
        foreach(r -> println(io, join(r, ",")), qs_log)
    end
    if isempty(events)
        say(@sprintf("Pas d'amorçage instable après %.2f s", t_th))
        return nothing
    end
    Etot = sum(e.Eflux for e in events)
    say(@sprintf("%d événement(s) ; son total rayonné %.4g J (flux p·v) ; temps thermique final %.2f s ; calcul %.0f s",
        length(events), Etot, t_th, time() - tstart))
    writebin(joinpath(outdir, "endommagement_final.bin"), tohost(S.d[:, jm, :]))
    writebin(joinpath(outdir, "endommagement_3d_boite.bin"), tohost(B.d))
    writebin(joinpath(outdir, "glace_3d_boite.bin"), iceb)
    writebin(joinpath(outdir, "temperature_glace_3d_boite.bin"), tohost(T))
    open(joinpath(outdir, "sphere.csv"), "w") do io
        println(io, "evenement,t_evenement_s,t_dyn_s,flux_pv_W,puissance_p2_rhoc_W,energie_cumulee_evenement_J")
        foreach(r -> println(io, Int(r[1]), ",", join(r[2:end], ",")), tr_rows)
    end
    open(joinpath(outdir, "fissure.csv"), "w") do io
        println(io, "t_evenement_s,t_dyn_s,volume_rompu_m3")
        foreach(r -> println(io, join(r, ",")), hist)
    end
    open(joinpath(outdir, "evenements.csv"), "w") do io
        println(io, "n,t_s,E_son_flux_J,E_son_p2_J,E_rupture_J,aire_fissure_m2,W_el_avant_J,W_el_apres_J,K_glace_fin_J,E_eau_fin_J,V_rompu_avant_m3,V_rompu_apres_m3")
        for e in events
            println(io, join((e.n, e.t, e.Eflux, e.Ep2, e.Ef, e.area, e.Wel0, e.Wel1, e.Kice, e.Ewat, e.Vc0, e.Vc1), ","))
        end
    end
    open(joinpath(outdir, "meta.txt"), "w") do io
        kv(k, v) = println(io, k, "=", v)
        kv("dim", 3); kv("nx", n); kv("nz", n); kv("n", n); kv("dx", p.dx); kv("coupe", "plan xz a mi-hauteur en y (j=$jm)")
        kv("box_lo", join(lo, ";")); kv("box_hi", join(hi, ";")); kv("box_size", join(sz, ";"))
        kv("L_ice", p.L_ice); kv("mode", p.mode); kv("damping", false); kv("n_events", length(events))
        kv("t_init_s", events[1].t); kv("t_thermal_end_s", t_th); kv("Gc", G); kv("sigma_c_MPa", sigma_c(p) / 1e6); kv("l_pf", p.l_pf)
        kv("defauts_mailles", p.defect_mask === nothing ? 0 : count(p.defect_mask))
        kv("ring_R", p.ring_R); kv("n_micros", N)
        kv("E_son_total_flux_J", Etot); kv("E_son_total_p2_J", sum(e.Ep2 for e in events))
        kv("E_son_premier_evenement_J", events[1].Eflux); kv("E_son_max_evenement_J", maximum(e.Eflux for e in events))
        kv("E_fracture_total_J", sum(e.Ef for e in events)); kv("aire_fissure_totale_m2", sum(e.area for e in events))
        kv("dt", dt); kv("nt_per_event", nt); kv("t_dyn", p.t_dyn)
        kv("snap_times", join(snap_t, ";")); kv("snap_event_t", join(snap_ev, ";"))
        kv("T_water", p.T_water); kv("T_ice0", p.T_ice0); kv("scene", "eau_infinie_3D")
        kv("temps_calcul_quasistatique_s", t_qs); kv("temps_calcul_dynamique_s", t_dynwall); kv("temps_calcul_total_s", time() - tstart)
    end
    say("Sorties écrites dans ", abspath(outdir))
    return (; events, Etot, t_end=t_th, n, dt, nt)
end

end # module
