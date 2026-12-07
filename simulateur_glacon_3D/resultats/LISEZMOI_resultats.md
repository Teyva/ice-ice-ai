# Résultats GPU : cube de glace de 2 cm dans l'eau infinie (6-7 décembre 2026)

Calculs : RTX 2080 Ti, CUDA.jl 6.6, Julia 1.12.6, dx = 0,25 mm (grille 262³), --tmax=3 --nevt=4.
Les deux calculs se sont arrêtés au 4e craquement (limite --nevt=4), à t = 0,64 s (sans) et t = 0,60 s (cœur).

| Cas | Durée GPU | Craquements (t) | Son total flux p·v | Aire fissurée | Volume rompu final |
|---|---|---|---|---|---|
| cube2cm_sans  | 5 h 28 (19 697 s) | 0,56 / 0,60 / 0,62 / 0,64 s | 54,1 µJ | 730 mm² | 1 563 mm³ |
| cube2cm_coeur | 6 h 20 (22 789 s) | 0,46 / 0,50 / 0,54 / 0,60 s | 12,8 µJ | 318 mm² | 856 mm³ (dont défauts initiaux ≈ 177 mm³) |

## Fichiers de chaque dossier
- `meta.txt` : paramètres et totaux (clé=valeur). `box_lo`, `box_hi`, `box_size` donnent la boîte de la glace dans la grille (indices 1-based).
- `evenements.csv` : une ligne par craquement (son rayonné en J, rupture, aire, énergie élastique avant/après, …).
- `sphere.csv` : puissance acoustique sur la sphère de micros (R = 22,3 mm) au cours de chaque craquement.
- `quasistatique.csv`, `fissure.csv` : historique du volume rompu.
- `ondes.gif` : ondes de pression, coupe xz à mi-hauteur, les 4 craquements (40 images chacun).
- `fissures_3d.vti` : à ouvrir dans ParaView (champs `d`, `glace`, `T_C`) ; filtre Contour d = 0,5 pour voir les fissures.
- `fissures_points.csv` : mailles rompues (d > 0,5), x, y, z en mm depuis le centre du cube.
- `fissures_projections.png` : nombre de mailles rompues projeté le long de x, y, z.
- cœur seulement : `defauts_initiaux_3d_boite.bin` et `defauts_initiaux_3d.vti` (défauts de départ, recalculés à l'identique, graine 1).

## Relire les .bin
Float32 brut little-endian, ordre Julia/Fortran (le premier indice varie le plus vite), sans en-tête.
- `snap_XXX.bin` (pression p' en Pa), `dmg_XXX.bin` (endommagement), `materiaux.bin` (2 = eau, 3 = glace),
  `endommagement_initial.bin`, `endommagement_final.bin` : coupe 262 × 262, indices [x, z], plan y = 131.
  Image k ↔ instant `snap_times[k]` après l'amorçage du craquement `snap_event_t[k]` (dans meta.txt).
- `endommagement_3d_boite.bin`, `glace_3d_boite.bin`, `temperature_glace_3d_boite.bin` (°C), `defauts_initiaux_3d_boite.bin` :
  boîte 88 × 88 × 88, indices [x, y, z] ; maille (i, j, k) de la boîte = maille (i + 87, j + 87, k + 87) de la grille.
- Python : `np.fromfile(f, np.float32).reshape(nx, ny, nz, order="F")` (ou `(262, 262)` pour les coupes).
- Julia : `reshape(reinterpret(Float32, read(f)), 88, 88, 88)`.
- Taille de maille : 0,25 mm. Centre du cube au centre de la grille.

## Scripts
`gif.jl` (GIF des ondes), `vue3d.jl` (VTI/CSV/PNG des fissures), `outils/defauts_initiaux.jl`, `outils/apercu_fissures.py` (coupes en cours de calcul).
Modification de code : `cube3d.jl` ligne 34, `CUDA.available_memory()` → `CUDA.free_memory()` (fonction renommée dans CUDA.jl 6).
