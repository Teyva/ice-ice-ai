#!/bin/bash
# Aperçu provisoire de l'événement 1 (cas sans) pendant que le calcul continue.
cd "/c/Users/tomde/Desktop/Ice Ice/Code/simulateur_glacon_3D"
until grep -q "son rayonn" sans.log; do sleep 20; done
sleep 5
D=resultats/apercu_evt1_sans; mkdir -p $D
cp resultats/cube2cm_sans/materiaux.bin $D/
for i in $(seq -f %03g 1 40); do cp resultats/cube2cm_sans/snap_$i.bin resultats/cube2cm_sans/dmg_$i.bin $D/; done
julia -e 'nt=4477; dt=100e-6/nt; st=round.(Int, range(nt/40, nt, length=40)) .* dt
open(ARGS[1]*"/meta.txt","w") do io
println(io,"dim=3\nnx=262\nnz=262\nn=262\ndx=0.00025")
println(io,"snap_times=",join(st,";")); println(io,"snap_event_t=",join(fill(0.56,40),";")) end' $D
julia --project=. gif.jl $D
grep -A1 "Événement 1" sans.log
