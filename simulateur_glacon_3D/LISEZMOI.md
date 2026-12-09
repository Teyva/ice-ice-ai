# Simulateur 3D du glaçon (GPU)

Même physique que la version 2D (`../simulateur_glacon`, figée dans `versions/2D_v1_2026-12-06`), en 3D, Float32, sur carte graphique NVIDIA (CUDA.jl) ou CPU.

- `src/Glacon3D.jl` : thermique, quasi-statique (relaxation + champ de phase AT1), dynamique (Virieux 3D), sphère de micros (flux p·v en joules).
- `src/gpu.jl` : backend CUDA (à inclure après `using CUDA`).
- `src/Defauts3D.jl` : défauts aléatoires 3D (fissures en disque + bulles), au cœur ou en surface.
- `cube3d.jl` : cube de 2 cm dans l'eau infinie, `sans` ou `coeur` (défauts au centre).
- `tests3d.jl` : vérification du flux acoustique (impulsion dans l'eau : 99,3 % de l'énergie retrouvée).
- `gif.jl` : GIF de la coupe xz à mi-hauteur (même format que le 2D).

## Lancer sur GPU

```
julia --project=. -e 'using Pkg; Pkg.add(["CUDA","Zlib_jll"])'
julia --project=. cube3d.jl sans  --gpu --dx=0.25 --tmax=3 --nevt=4 --sortie=resultats/cube2cm_sans  > sans.log  2>&1 &
julia --project=. cube3d.jl coeur --gpu --dx=0.25 --tmax=3 --nevt=4 --sortie=resultats/cube2cm_coeur > coeur.log 2>&1 &
julia --project=. gif.jl resultats/cube2cm_sans
```
Mémoire : environ 2,5 Go par cas à dx = 0,25 mm (1 Go à 0,35 mm).

## Sorties (par cas)
`meta.txt`, `evenements.csv` (son rayonné par événement en J, énergie de rupture, aire fissurée…), `sphere.csv` (puissance sur la sphère), `quasistatique.csv`, `snap_XXX.bin`/`dmg_XXX.bin` (coupe xz), `endommagement_3d_boite.bin` (fissures 3D finales sur la boîte `box_size`).

## Test CPU (dx = 0,5 mm, ici)
`resultats/test_cpu_dx05/` : sans défaut, amorçage à 0,56 s, 1,2e-5 J rayonnés ; défauts au cœur, amorçage à 0,54 s, 2,2e-5 J.

Fiche du modèle (équations, paramètres, comparaison avec Prakash et al. 2021) : FICHE_MODELE.md
