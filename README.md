# Son de fissuration thermique d'un glaçon

Simulateurs du craquement d'un glaçon plongé dans l'eau et du son émis (Julia).

- `simulateur_glacon_2D/` : version 2D (déformation plane) : thermique, champ de phase AT1, élastodynamique, optimisation de forme, études de paramètres, défauts, tests de vérification. Voir son README. Version figée : `versions/2D_v1_2026-12-06/`.
- `simulateur_glacon_3D/` : version 3D en Float32, sur GPU NVIDIA (CUDA.jl) ou CPU. Voir `LISEZMOI.md`, `resultats/resultats_gpu_2080Ti.md` et `resultats/LISEZMOI_resultats.md` (calculs GPU du 6-7 décembre 2026 : cube de 2 cm sans défaut / défauts au cœur). Options `--ondes3d=dossier --pas3d=n` pour enregistrer les ondes de pression 3D (.vti, ParaView).
- `simulateur_glacon_3D_ondes3d/` : copie du code 3D utilisée pour les relances avec ondes 3D (même code que `simulateur_glacon_3D`, aux commentaires près).

Lancer (3D, GPU) : `cd simulateur_glacon_3D; julia --project=. -e 'using Pkg; Pkg.add(["CUDA","Zlib_jll"])'` puis `julia --project=. cube3d.jl sans --gpu --dx=0.25`.

Les petits résultats (CSV, TXT, PNG, meta.txt) sont inclus ; les gros fichiers (.bin, .gif, .vti, journaux) ne le sont pas.
