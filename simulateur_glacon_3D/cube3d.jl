# Essai 3D : cube de glace dans un océan infini, sans défaut ou avec défauts au cœur.
#   julia -t auto cube3d.jl [sans|coeur] [--gpu] [--dx=0.25] [--sortie=dossier] [--tmax=6] [--mode=complet|simple] [--nevt=6] [--L=0.02] [--lpf=1.0] [--sponge=30] [--tdyn=100] [--ondes3d=dossier] [--pas3d=1]
# Sur GPU : julia --project=. cube3d.jl sans --gpu   (CUDA.jl doit être installé : ] add CUDA)
using Printf
cas = filter(a -> !startswith(a, "--"), ARGS)
cas = isempty(cas) ? "sans" : cas[1]
opt(name, def) = (a = findfirst(s -> startswith(s, "--$name="), ARGS); a === nothing ? def : parse(Float64, split(ARGS[a], "=")[2]))
optstr(name, def) = (a = findfirst(s -> startswith(s, "--$name="), ARGS); a === nothing ? def : split(ARGS[a], "=", limit=2)[2])
gpu = "--gpu" in ARGS
if gpu
    using CUDA
end
include(joinpath(@__DIR__, "src", "Glacon3D.jl"))
include(joinpath(@__DIR__, "src", "Defauts3D.jl"))
using .Glacon3D, .Defauts3D
gpu && include(joinpath(@__DIR__, "src", "gpu.jl"))
be = gpu ? GPUBackend() : CPUBackend()

dx = opt("dx", 0.25) * 1e-3
L = opt("L", 0.02)
base = Params3D(; dx, L_ice=L, t_max=opt("tmax", 6.0), l_pf=opt("lpf", 1.0) * 1e-3, sponge=round(Int, opt("sponge", 30)),
    ring_R=L * sqrt(3) / 2 + 0.005, t_dyn=opt("tdyn", 100.0) * 1e-6,
    mode=Symbol(optstr("mode", "complet")), max_events=round(Int, opt("nevt", 6)),
    ondes3d_dir=optstr("ondes3d", ""), ondes3d_stride=round(Int, opt("pas3d", 1)))
p = base
if cas == "coeur"
    n, ice = Glacon3D.geometry(base)
    lo, hi = Glacon3D.ice_box(ice)
    iceb = ice[lo[1]:hi[1], lo[2]:hi[2], lo[3]:hi[3]]
    mask, centres = generate3d(iceb, dx, DefautParams3D(profil=:coeur, graine=round(Int, opt("graine", 1))))
    println("Défauts au cœur : ", count(c -> c[1] == :fissure, centres), " fissures en disque, ", count(c -> c[1] == :bulle, centres), " bulles, ", count(mask), " mailles")
    p = Params3D(; (k => getfield(base, k) for k in fieldnames(Params3D))..., defect_mask=mask)
end
out = optstr("sortie", joinpath(@__DIR__, "resultats", "cube2cm_" * cas))
gpu && println("GPU : ", CUDA.name(CUDA.device()), ", mémoire libre ", round(CUDA.free_memory() / 2^30, digits=1), " Go")
res = run3d(p, be; outdir=out)
println(res)
