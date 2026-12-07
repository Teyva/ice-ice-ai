# Bilan d énergie du premier événement en fonction de ΔT (carré 2 cm) : énergie élastique stockée à l amorçage,
# restante après 150 µs, cinétique, rupture, flux rayonné, énergie acoustique restée dans le cercle.
# Lancer : julia bilan_energie.jl > bilan_energie_dT.csv
using Distributed; addprocs(4; exeflags=["--threads=1"])
@everywhere include(joinpath($(@__DIR__), "src", "Glacon2D.jl")); @everywhere using .Glacon2D
@everywhere function run1(dT; L=0.02, dx=0.25e-3)
 n=round(Int,L/dx); m=n+4; mask=zeros(Bool,m,m); mask[3:n+2,3:n+2].=true
 p=Params(; scene=:eau_infinie, dx, sponge=40, damping=false, r_bubble=-1.0, L_ice=L, ice_mask=mask, design_size=m*dx, ring_R=0.035, water_margin=0.003, T_water=20.0, T_ice0=20.0-dT, t_dyn=150e-6, nsnap=0, t_max=6.0, t_check=0.02, write_outputs=false)
 r=run_simulation(p; verbose=false); (dT, r.events[1])
end
using Printf
println("dT,t_init,s1max_MPa,Wel0,Wel1,Kice,Efrac,flux,Ewat,bilan_ratio,flux_sur_libere")
for (dT,e) in pmap(run1,[60.0,50.0,45.0,38.0,34.0,30.0])
  out=e.Wel1+e.Kice+e.Efrac+e.flux+e.Ewat
  @printf("%g,%.2f,%.3f,%.5g,%.5g,%.4g,%.5g,%.5g,%.4g,%.3f,%.3f\n",dT,e.t,e.s1max/1e6,e.Wel0,e.Wel1,e.Kice,e.Efrac,e.flux,e.Ewat,out/e.Wel0,e.flux/(e.Wel0-e.Wel1))
end
