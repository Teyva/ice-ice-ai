# Où est la traction juste avant la rupture ? Thermique + élasticité seules (pas de champ de phase),
# cube 2 cm, jusqu'à t donné ; carte de σ1 (plus grande contrainte principale) et de tr(ε) mécanique.
#   julia -t 4 outils/contrainte_avant_rupture.jl [dx_mm=0.5] [t=0.54]
include(joinpath(@__DIR__, "..", "src", "Glacon3D.jl"))
using .Glacon3D, Printf
const G = Glacon3D; F = Float32
dx = (length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 0.5) * 1e-3
tf = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : 0.54
p = Params3D(; dx, sponge=10, t_check=0.02)
be = CPUBackend()
n, ice = G.geometry(p); lo, hi = G.ice_box(ice); R = (lo[1]:hi[1], lo[2]:hi[2], lo[3]:hi[3]); iceb = ice[R...]
Ki = G.bulk(p.E_i, p.nu_i); _, μi = G.lame(p.E_i, p.nu_i)
B = G.make_state(be, fill(F(p.rho_i), size(iceb)), F.(ifelse.(iceb, Ki, 0.0)), F.(ifelse.(iceb, μi, 0.0)), iceb)
T = fill(F(p.T_ice0), size(iceb)); Tn = copy(T); prev = similar(B.exx)
κ = p.k_i / (p.rho_i * p.c_i); dtt = 0.12dx^2 / κ; ns = ceil(Int, p.t_check / dtt); dtt = p.t_check / ns
t = 0.0
while t < tf - 1e-9
    for _ in 1:ns
        G.launch!(be, G.k_thermal!, G.full(B), Tn, T, B.ice, F(p.k_i / dx^2), F(p.h_w / dx), F(p.T_water), F(dtt / (p.rho_i * p.c_i)))
        global T, Tn = Tn, T
    end
    global t += p.t_check
end
B.eth .= ifelse.(B.ice, F(p.alpha_i) .* (T .- F(p.T_ice0)), 0f0)
G.relax!(be, B, p, prev; tol=1e-7, maxit=200000)
G.stress!(be, B, p.k_res)
s1 = zeros(size(iceb)); trm = zeros(size(iceb))
for k in 2:size(iceb, 3)-1, j in 2:size(iceb, 2)-1, i in 2:size(iceb, 1)-1
    iceb[i, j, k] || continue
    av(A, M, a...) = G.edge_avg(A, M, a...)
    sxy = 0.25 * (B.sxy[i-1, j-1, k] + B.sxy[i, j-1, k] + B.sxy[i-1, j, k] + B.sxy[i, j, k])
    sxz = 0.25 * (B.sxz[i-1, j, k-1] + B.sxz[i, j, k-1] + B.sxz[i-1, j, k] + B.sxz[i, j, k])
    syz = 0.25 * (B.syz[i, j-1, k-1] + B.syz[i, j, k-1] + B.syz[i, j-1, k] + B.syz[i, j, k])
    s1[i, j, k] = G.eigmax3(B.sxx[i, j, k], B.syy[i, j, k], B.szz[i, j, k], F(sxy), F(sxz), F(syz))
    trm[i, j, k] = B.exx[i, j, k] + B.eyy[i, j, k] + B.ezz[i, j, k] - 3B.eth[i, j, k]
end
idx = findall(iceb); c = [(minimum(I[a] for I in idx) + maximum(I[a] for I in idx)) / 2 for a in 1:3]
h = (maximum(I[1] for I in idx) - minimum(I[1] for I in idx) + 1) / 2
depth(I) = (h - maximum(abs(I[a] - c[a]) for a in 1:3)) * dx * 1e3 + dx * 1e3 / 2    # distance à la face la plus proche [mm]
nface(I) = count(a -> abs(I[a] - c[a]) > h - 3.0e-3 / dx, 1:3)                       # 1 = près d'une face, 2 = arête, 3 = coin
σc = G.sigma_c(p); gate = p.gate_frac * σc
@printf("t = %.2f s, dx = %.2f mm ; σc = %.2f MPa, seuil de la force motrice σ1 ≥ %.2f MPa et tr(ε) > 0\n", tf, dx * 1e3, σc / 1e6, gate / 1e6)
Imax = argmax(s1)
@printf("σ1 max = %.2f MPa à %.2f mm sous la surface (zone %s)\n", s1[Imax] / 1e6, depth(Imax), ("centre", "face", "arête", "coin")[nface(Imax)+1])
println("profondeur_mm  σ1_moy_face  σ1_max_face  σ1_moy_arête  σ1_max_arête  σ1_moy_coin  σ1_max_coin  fraction_éligible(σ1≥seuil & tr>0)")
for dmm in 0.25:0.5:9.75
    row = Float64[]; elig = 0; tot = 0
    for z in 1:3
        sel = [I for I in idx if abs(depth(I) - dmm) < 0.26 && nface(I) == z]
        isempty(sel) ? append!(row, [NaN, NaN]) : append!(row, [sum(s1[sel]) / length(sel) / 1e6, maximum(s1[sel]) / 1e6])
    end
    sel = [I for I in idx if abs(depth(I) - dmm) < 0.26]
    elig = count(I -> s1[I] >= gate && trm[I] > 0, sel)
    @printf("%6.2f  %s  %.3f\n", dmm, join([@sprintf("%11.2f", v) for v in row], " "), elig / max(1, length(sel)))
end
c3 = [I for I in idx if depth(I) > 9]
@printf("Cœur (> 9 mm de la surface) : σ1 moyen %.2f MPa, tr(ε) moyen %.2e\n", sum(s1[c3]) / length(c3) / 1e6, sum(trm[c3]) / length(c3))
