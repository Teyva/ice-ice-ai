# Octogone optimisé et carré de 28 mm recalculés avec les réglages du disque (t_check 0,02 s, 150 µs, mode complet 10 s).
using Distributed; addprocs(2; exeflags=["--threads=1"])
const SRC=joinpath(@__DIR__,"src")
@everywhere include(joinpath($SRC,"Glacon2D.jl")); @everywhere include(joinpath($SRC,"Forme.jl")); @everywhere using .Glacon2D, .Forme
using Printf
gb=BitVector(c=='1' for c in "0000000000000000000110001111001111110011111110011111111")
@everywhere function run1((nom,g))
 dx=0.25e-3; mask=Forme.sim_mask(Forme.full_grid(g),dx)
 p=Params(; scene=:eau_infinie, dx, sponge=40, damping=false, r_bubble=-1.0, L_ice=0.03, ice_mask=mask, design_size=Forme.ZONE, ring_R=0.035, water_margin=0.003, t_dyn=150e-6, nsnap=0, t_max=10.0, t_check=0.02, mode=:complet, max_events=40, write_outputs=false)
 r=run_simulation(p; verbose=false); (nom, count(mask)*dx^2, r.events)
end
for (nom,a,ev) in pmap(run1,[("octogone",gb),("carre_28",Forme.seed_genes(:carre))])
 @printf("%s,%.0f,%d,%.5g,%.5g,%.2f,%s\n",nom,a*1e6,length(ev),ev[1].flux,sum(e.flux for e in ev),ev[1].t,join([@sprintf("%.2f:%.4g",e.t,e.flux) for e in ev]," "))
end
