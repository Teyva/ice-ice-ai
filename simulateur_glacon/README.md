# Simulateur 2D : son de fissuration d'un glaçon dans un verre d'eau

Le simulateur est entièrement en Julia et n'utilise aucun paquet externe : seulement la bibliothèque standard, plus `Zlib_jll`, livré avec Julia, pour écrire les PNG.

```bash
julia -t auto run.jl     # simulation, sorties dans output/ (≈ 9 min avec 4 threads ; essai rapide : dx = 0.5e-3)
julia figures.jl         # figures PNG + legendes.txt (échelles de couleur)
julia gif.jl             # GIF animé de l'onde (output/ondes.gif) ; option : seuil symlog en Pa
```

Il faut Julia 1.10 ou plus récent (https://julialang.org/downloads, ou `juliaup`). Aucun `Pkg.add` n'est nécessaire.

| Fichier | Rôle |
|---|---|
| `src/Glacon2D.jl` | Le modèle complet : thermique, champ de phase, ondes |
| `src/ImagePNG.jl` | Écriture PNG, cartes de couleurs, assemblage des panneaux |
| `run.jl` | Paramètres du cas, puis lancement |
| `figures.jl` | Figures produites à partir de `output/` |
| `gif.jl`, `src/ImageGIF.jl` | GIF animé (encodeur LZW en Julia pur), avec horodatage et échelle de pression |
| `run_eau_infinie.jl` | Cas symétrique : glaçon immergé dans une eau infinie à 20 °C (sorties dans `output_eau_infinie/`) |
| `archive/` | Ancienne version à trajectoire imposée (LEFM + loi de Berezovski), avec son script Python |

## Modèle : la fissure n'est pas imposée

1. **Thermique.** Diffusion de la chaleur dans la glace. L'échange est convectif avec l'eau (h = 800 W/m²/K) et quasi nul avec l'air. La surface est plafonnée à 0 °C pour représenter la fusion.
2. **Rupture par champ de phase AT1.** La longueur interne l = 1 mm fixe une résistance en traction σc ≈ 1,8 MPa, et la ténacité donne Gc = 0,96 J/m². La contrainte est séparée en partie volumique et partie déviatorique (séparation d'Amor). La force motrice ne compte que les zones en dilatation : la peau chaude, comprimée, ne casse pas. L'endommagement est irréversible.
3. **Phase quasi-statique.** On alterne équilibre élastique et mise à jour du champ de phase. Le défaut déterministe est une bulle d'air ronde au centre, donc sans direction privilégiée. On détecte l'amorçage quand la zone rompue grandit brusquement.
4. **Phase dynamique.** Ondes élastiques et acoustiques sur une grille décalée (schéma de Virieux), dans la glace, l'eau, le verre et l'air. Le champ de phase évolue à chaque pas. La direction, la vitesse, l'arrêt et les éventuelles bifurcations de la fissure émergent du calcul, et l'énergie libérée part en ondes.

## Résultat du cas par défaut (glace à −18 °C, eau à 20 °C, glaçon de 3 cm)

- La fissuration démarre après **1,0 s**, non pas à la bulle centrale mais **près des deux coins du bas**. C'est là que la traction thermique est la plus forte : les faces latérales et inférieure chauffent alors que la face émergée reste froide.
- Deux fissures diagonales se forment et coupent les coins. Elles courent en environ 30 µs, puis ne grandissent presque plus. Leur longueur équivalente totale est de 13,8 mm, pour une énergie de rupture de 0,013 J/m.
- Le pic de pression atteint 0,35 MPa dans l'eau et 126 Pa dans l'air près du verre.
- La bulle centrale ne s'ouvre pas, car à 1 s le cœur du glaçon est encore peu tendu.
- Le résultat ne dépend pas du maillage : à 0,5 mm, on obtient les mêmes fissures, une longueur à 9 % près et une pression dans l'eau à 10 % près.

## Limites

- En 2D, la fissure traverse toute l'épaisseur, donc les amplitudes absolues sont surestimées. Il faut comparer des cas entre eux.
- La résistance est uniforme. C'est donc la zone la plus tendue qui casse, et le choix de l (donc de σc) contrôle où et quand ça casse. Une bulle plus grosse ou une glace plus résistante fera partir la fissure du centre.
- Il n'y a pas d'amortissement dans l'eau ni dans le verre, et la bande passante est limitée à environ 100 kHz. La fusion ne déplace pas la forme du glaçon.

## Cas symétrique : eau infinie à 20 °C (`run_eau_infinie.jl`)

Le glaçon (3 cm, −18 °C, bulle au centre) est plongé d'un coup dans de l'eau à 20 °C qui l'entoure de tous côtés. Les bords du domaine sont absorbants. On obtient :

- un amorçage à 0,9 s, avec **quatre fissures identiques**, une par coin, qui coupent les coins à 45°. La symétrie d'ordre 4 est bien respectée ;
- des fissures qui s'arrêtent vers 47 µs, avec une longueur équivalente totale de 28 mm ;
- un pic de pression de 0,53 MPa dans l'eau ;
- après le passage du front, une surpression lente qui persiste : l'ouverture des fissures augmente le volume du glaçon. En 2D, cette composante décroît très lentement.
