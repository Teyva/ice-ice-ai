# Recalcule (à l'identique, même graine) le masque 3D des défauts initiaux du cas « coeur » de cube3d.jl
# et l'écrit dans le dossier de sortie : defauts_initiaux_3d_boite.bin (Float32, boîte box_size) et defauts_initiaux_3d.vti.
#   julia --project=. outils/defauts_initiaux.jl resultats/cube2cm_coeur [--dx=0.25] [--graine=1]
root = joinpath(@__DIR__, "..")
include(joinpath(root, "src", "Glacon3D.jl"))
include(joinpath(root, "src", "Defauts3D.jl"))
using .Glacon3D, .Defauts3D
opt(name, def) = (a = findfirst(s -> startswith(s, "--$name="), ARGS); a === nothing ? def : parse(Float64, split(ARGS[a], "=")[2]))
dir = filter(a -> !startswith(a, "--"), ARGS)[1]
dx = opt("dx", 0.25) * 1e-3
base = Params3D(; dx, L_ice=0.02, ring_R=0.02 * sqrt(3) / 2 + 0.005)
n, ice = Glacon3D.geometry(base)
lo, hi = Glacon3D.ice_box(ice)
iceb = ice[lo[1]:hi[1], lo[2]:hi[2], lo[3]:hi[3]]
mask, centres = generate3d(iceb, dx, DefautParams3D(profil=:coeur, graine=round(Int, opt("graine", 1))))
println("Boîte ", size(mask), ", ", count(mask), " mailles de défaut (cube3d.jl annonçait 2715), ",
    count(c -> c[1] == :fissure, centres), " fissures, ", count(c -> c[1] == :bulle, centres), " bulles")
open(io -> write(io, Float32.(mask)), joinpath(dir, "defauts_initiaux_3d_boite.bin"), "w")
c = (size(mask) .+ 1) ./ 2
o = -dx * 1e3 .* (c .- 1)
sz = size(mask); nb = prod(sz) * 4
open(joinpath(dir, "defauts_initiaux_3d.vti"), "w") do io
    print(io, """<?xml version="1.0"?>
<VTKFile type="ImageData" version="1.0" byte_order="LittleEndian" header_type="UInt64">
<ImageData WholeExtent="0 $(sz[1]-1) 0 $(sz[2]-1) 0 $(sz[3]-1)" Origin="$(o[1]) $(o[2]) $(o[3])" Spacing="$(dx*1e3) $(dx*1e3) $(dx*1e3)">
<Piece Extent="0 $(sz[1]-1) 0 $(sz[2]-1) 0 $(sz[3]-1)">
<PointData Scalars="defaut">
<DataArray type="Float32" Name="defaut" format="appended" offset="0"/>
</PointData>
</Piece>
</ImageData>
<AppendedData encoding="raw">
_""")
    write(io, UInt64(nb)); write(io, vec(Float32.(mask)))
    print(io, "\n</AppendedData>\n</VTKFile>\n")
end
println("Écrit : ", joinpath(dir, "defauts_initiaux_3d_boite.bin"), " et defauts_initiaux_3d.vti")
