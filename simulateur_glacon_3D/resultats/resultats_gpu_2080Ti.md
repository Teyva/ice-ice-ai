# Essai 3D sur GPU : cube de glace de 2 cm (−18 °C) dans l'eau à 20 °C

RTX 2080 Ti, dx = 0,25 mm (grille 262³), 4 craquements maximum par cas, sans amortissement, σc = 1,83 MPa.
Les fichiers complets sont sur le PC (E:\Results\cube2cm_sans, E:\Results\cube2cm_coeur, E:\Results\resultats_gpu.zip).

| | Sans défaut | Défauts au cœur (30 fissures en disque + 4 bulles, graine 1) |
|---|---|---|
| 1er craquement | 0,56 s | 0,46 s |
| Son total (flux p·v sur sphère R = 22 mm) | **54,1 µJ** | **12,8 µJ** (4,2× moins) |
| Son total (p²/ρc) | 32,6 µJ | 9,0 µJ |
| Plus gros craquement | 33,5 µJ (n°1) | 8,4 µJ (n°3) |
| Énergie de rupture | 0,70 mJ | 0,30 mJ |
| Aire fissurée | 730 mm² | 318 mm² |
| Durée de calcul | 5 h 28 | 6 h 20 |

## Craquements
Sans défaut : 0,56 s 33,5 µJ (351 mm²) ; 0,60 s 0,018 µJ (8 mm²) ; 0,62 s 0,015 µJ (13 mm²) ; 0,64 s 20,6 µJ (359 mm²).
Cœur : 0,46 s 0,53 µJ (24 mm²) ; 0,50 s 0,42 µJ (27 mm²) ; 0,54 s 8,4 µJ (186 mm²) ; 0,60 s 3,4 µJ (81 mm²).

## Où sont les fissures
- Sans défaut : toutes à moins de 3 mm de la surface, en cadre le long des 12 arêtes, renforcé aux coins.
- Cœur : écaillage des coins moins étendu + une fissure intérieure de quelques mm issue des défauts centraux.
- Explication (vérifiée par la carte des contraintes à 0,54 s, `test_cpu_dx05/contrainte_avant_rupture_t054.txt`) : en 0,6 s la chaleur ne pénètre que ~1 mm ; la peau chaude est comprimée, la couche froide de 1 à 3 mm est en traction (σ1 max 3,1 MPa aux coins, 2,6 aux arêtes, 2,4 sur les faces ; cœur 0,8 MPa, sous le seuil).

## Limites
- Le son dépend encore de la résolution (×2,8 entre dx 0,5 et 0,25 mm pour le 1er craquement).
- Un seul tirage de défauts.
- Arrêt à 4 craquements (0,64 s), pas à 3 s : d'autres craquements sont possibles ensuite.
