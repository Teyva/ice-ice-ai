# Ondes 3D : cube de glace de 2 cm, 1er craquement

Champs 3D en pleine résolution, dans la Release GitHub (trop gros pour le dépôt) :
https://github.com/Teyva/ice-ice-ai/releases/tag/ondes3d-2026-12-06

| Archive | Taille | Contenu |
|---|---|---|
| ondes3d_sans_partie1.zip | 1,17 Go | sans défaut, images 001-020 |
| ondes3d_sans_partie2.zip | 1,29 Go | sans défaut, images 021-040 |
| ondes3d_coeur_partie1.zip | 1,19 Go | défauts au cœur, images 001-020 |
| ondes3d_coeur_partie2.zip | 1,32 Go | défauts au cœur, images 021-040 |

Chaque archive contient `glace.vti` (forme du glaçon), `instants.csv` et, pour chaque image k :
- `ondes_k.vti` : pression acoustique p' (Pa) sur toute la grille, 262³ mailles de 0,25 mm (65,5 mm de côté) ;
- `fissures_k.vti` : endommagement d (0 à 1, fissure si d > 0,5) dans la boîte 88³ du glaçon.

Calcul : `simulateur_glacon_3D_ondes3d`, `cube3d.jl [sans|coeur] --gpu --dx=0.25 --tmax=3 --nevt=1 --ondes3d=...` (RTX 2080 Ti, 1 h 48 et 2 h 01).
Craquement : sans défaut à t = 0,56 s (son rayonné 33,5 µJ, 351 mm²) ; défauts au cœur à t = 0,46 s (0,53 µJ, 24 mm²).
Les 40 images couvrent 2,5 à 100 µs après l'amorçage (pas de 2,5 µs) : voir `instants_sans.csv` et `instants_coeur.csv` ici.
Coordonnées en mm, origine au centre du cube.

## Ouvrir dans ParaView
1. Décompresser les deux parties d'un cas dans le même dossier.
2. File > Open, sélectionner le groupe `ondes_..vti` (ParaView les regroupe en série temporelle), Apply.
3. Filtre Slice (plan y = 0) ou Contour sur `pression_Pa` (par ex. ±2000 Pa) ; palette divergente centrée sur 0.
4. Ouvrir aussi `glace.vti` (Contour glace = 0,5, opacité 0,15) et le groupe `fissures_..vti` (Contour d = 0,5).
5. Lecture avec ▶ ; File > Save Animation pour faire le film.

## GIF 3D (rendu volumique, 480 px)
`gifs/dx025_sans_ondes_3d.gif`, `gifs/dx025_coeur_ondes_3d.gif` et leurs versions `_coupe` (moitié avant de l'eau retirée), faits avec `simulateur_glacon_3D/outils/ondes3d_gif.jl` à partir des champs de la Release. Rouge = surpression, bleu = dépression, échelle symlog séparée pour l'eau et pour la glace (contraintes résiduelles en MPa) ; le champ diffus de quelques kPa est laissé transparent. Versions 720 px sur le PC de calcul (E:\Results\videos3d).
