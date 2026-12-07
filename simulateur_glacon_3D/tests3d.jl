# Vérifications 3D : (1) une impulsion de pression dans l'eau -> l'énergie qui traverse la
# sphère de micros doit être égale à l'énergie initiale ; (2) vitesse du son.
include(joinpath(@__DIR__, "src", "Glacon3D.jl"))
using .Glacon3D, Printf
const G3 = Glacon3D
F = Float32
be = CPUBackend()
dx = 0.5e-3; nsp = 15; R = 0.010
n = 2round(Int, (R + 0.003) / dx) + 2nsp
ρw, cw = 1000.0, 1480.0; Kw = ρw * cw^2
S = G3.make_state(be, fill(F(ρw), n, n, n), fill(F(Kw), n, n, n), zeros(F, n, n, n), falses(n, n, n) |> Array{Bool,3})
c0 = n * dx / 2; σ = 1.0e-3; ε0 = 1e-6
E0 = 0.0
for k in 1:n, j in 1:n, i in 1:n
    r2 = ((i - 0.5) * dx - c0)^2 + ((j - 0.5) * dx - c0)^2 + ((k - 0.5) * dx - c0)^2
    e = ε0 * exp(-r2 / (2σ^2)) / 3
    S.exx[i, j, k] = e; S.eyy[i, j, k] = e; S.ezz[i, j, k] = e
    global E0 += 0.5 * Kw * (3e)^2 * dx^3
end
G3.stress!(be, S, 1e-6)
pt0 = zeros(F, n, n, n)
N = round(Int, 4π * R^2 / dx^2)
pts = G3.fibonacci_sphere(N)
mi = Int32[floor(Int, (c0 + R * q[1]) / dx) + 1 for q in pts]; mj = Int32[floor(Int, (c0 + R * q[2]) / dx) + 1 for q in pts]; mk = Int32[floor(Int, (c0 + R * q[3]) / dx) + 1 for q in pts]
nxv = F[q[1] for q in pts]; nyv = F[q[2] for q in pts]; nzv = F[q[3] for q in pts]
accF = zeros(F, N); accE = zeros(F, N); iF = zeros(F, N); iE = zeros(F, N)
dt = 0.6dx / (cw * sqrt(3)); c = F(dt / dx); nt = round(Int, 1.6 * (R + 4σ) / cw / dt)
tpk = 0.0; pk = 0.0
for it in 1:nt
    G3.launch!(be, G3.k_v!, G3.full(S), S, c, 1f0, nsp, F(0.015 * 40 / nsp))
    G3.launch!(be, G3.k_strain!, G3.full(S), S, c, nsp, F(0.015 * 40 / nsp))
    G3.stress!(be, S, 1e-6)
    G3.launch!(be, G3.k_mics!, (1:N, 1:1, 1:1), S, pt0, mi, mj, mk, nxv, nyv, nzv, accF, accE, iF, iE, F(4π * R^2 / N), F(dt), F(1 / (ρw * cw)))
    s = sum(iF); s > pk && (global pk = s; global tpk = it * dt)
end
Ef = sum(Float64, accF); Ep = sum(Float64, accE)
@printf("Impulsion dans l'eau : énergie initiale %.4g J ; flux p·v à travers la sphère %.4g J (%.1f %%) ; p²/ρc %.4g J\n", E0, Ef, 100Ef / E0, Ep)
@printf("Vitesse du son mesurée (pic de puissance) : %.0f m/s (attendu %.0f)\n", R / tpk, cw)
