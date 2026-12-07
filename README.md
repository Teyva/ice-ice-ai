# Simulateur de glaçon 3D (Julia + CUDA.jl)

Simulation du son émis par la fracture d'un glaçon plongé dans l'eau : thermique, quasi-statique avec champ de phase AT1, dynamique élastique 3D, et flux acoustique mesuré sur une sphère de micros.

- `simulateur_glacon_3D/` : code principal (voir son `LISEZMOI.md`). Lancer : `julia --project=. cube3d.jl sans --gpu --dx=0.25`.
- `simulateur_glacon_3D_ondes3d/` : même code, avec en plus l'écriture des ondes de pression 3D (`--ondes3d=dossier`, `--pas3d=n`).

Dépendances : Julia 1.10+, `CUDA` (optionnel, pour le GPU) et `Zlib_jll`.
Les résultats (`resultats/`, `*.bin`, `*.vti`, `*.gif`) ne sont pas versionnés.
