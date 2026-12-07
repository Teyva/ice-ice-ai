# Données pour une vue 3D des fissures, à partir d'un dossier de sortie de cube3d.jl.
#   julia vue3d.jl resultats/cube2cm_sans
# Écrit dans le dossier :
#   fissures_3d.vti      -> à ouvrir dans ParaView (champs d = endommagement, glace, T) : filtre Contour d = 0.5
#   fissures_points.csv  -> mailles rompues (d > 0,5) : x, y, z en mm depuis le centre du cube, d
#   fissures_projections.png -> nombre de mailles rompues projeté le long de x, y, z (fissures vues de face)
include(joinpath(@__DIR__, "src", "ImagePNG.jl"))
using .ImagePNG, Printf
dir = isempty(ARGS) ? joinpath(@__DIR__, "resultats", "cube2cm_sans") : ARGS[1]
meta = Dict(split(l, "=", limit=2) for l in eachline(joinpath(dir, "meta.txt")) if occursin("=", l))
sz = Tuple(parse.(Int, split(meta["box_size"], ";")))
dx = parse(Float64, meta["dx"])
load(name) = reshape(reinterpret(Float32, read(joinpath(dir, name))), sz) |> copy
d = load("endommagement_3d_boite.bin")
ice = isfile(joinpath(dir, "glace_3d_boite.bin")) ? load("glace_3d_boite.bin") : Float32.(d .>= 0)
T = isfile(joinpath(dir, "temperature_glace_3d_boite.bin")) ? load("temperature_glace_3d_boite.bin") : zeros(Float32, sz)
c = (sz .+ 1) ./ 2

# ---- VTK ImageData (XML, binaire « appended » brut) ----
open(joinpath(dir, "fissures_3d.vti"), "w") do io
    nb = prod(sz) * 4
    o = -dx * 1e3 .* (c .- 1)
    print(io, """<?xml version="1.0"?>
<VTKFile type="ImageData" version="1.0" byte_order="LittleEndian" header_type="UInt64">
<ImageData WholeExtent="0 $(sz[1]-1) 0 $(sz[2]-1) 0 $(sz[3]-1)" Origin="$(o[1]) $(o[2]) $(o[3])" Spacing="$(dx*1e3) $(dx*1e3) $(dx*1e3)">
<Piece Extent="0 $(sz[1]-1) 0 $(sz[2]-1) 0 $(sz[3]-1)">
<PointData Scalars="d">
<DataArray type="Float32" Name="d" format="appended" offset="0"/>
<DataArray type="Float32" Name="glace" format="appended" offset="$(nb+8)"/>
<DataArray type="Float32" Name="T_C" format="appended" offset="$(2(nb+8))"/>
</PointData>
</Piece>
</ImageData>
<AppendedData encoding="raw">
_""")
    for A in (d, ice, T)
        write(io, UInt64(nb)); write(io, vec(Float32.(A)))
    end
    print(io, "\n</AppendedData>\n</VTKFile>\n")
end

# ---- liste des mailles rompues ----
open(joinpath(dir, "fissures_points.csv"), "w") do io
    println(io, "x_mm,y_mm,z_mm,d")
    for I in CartesianIndices(d)
        d[I] > 0.5 || continue
        @printf(io, "%.3f,%.3f,%.3f,%.3f\n", (I[1] - c[1]) * dx * 1e3, (I[2] - c[2]) * dx * 1e3, (I[3] - c[3]) * dx * 1e3, d[I])
    end
end

# ---- projections ----
cr = d .> 0.5
imgs = Array{UInt8,3}[]
for ax in 1:3
    P = dropdims(sum(cr; dims=ax); dims=ax)
    M = dropdims(maximum(ice .> 0.5; dims=ax); dims=ax)
    img = colorize(Float64.(P); name=:magma, vmin=0, vmax=max(1, maximum(P)), mask=M)
    edge = falses(size(M))
    for j in 2:size(M, 2)-1, i in 2:size(M, 1)-1
        edge[i, j] = M[i, j] && !(M[i-1, j] && M[i+1, j] && M[i, j-1] && M[i, j+1])
    end
    overlay!(img, edge)
    push!(imgs, upscale(img, max(1, cld(300, size(M, 1)))))
end
write_png(joinpath(dir, "fissures_projections.png"), tile(imgs))
@printf("%d mailles rompues (%.1f mm³). Fichiers : fissures_3d.vti (ParaView), fissures_points.csv, fissures_projections.png (vues le long de x, y, z)\n",
    count(cr), count(cr) * (dx * 1e3)^3)
