# Simulateur AT2 en éléments finis (Gridap) : craquement d'un glaçon et son dans l'eau

Simulateur 2D (déformation plane) écrit en Julia avec Gridap 0.20, à côté du code
en différences finies `simulateur_glacon_2D/`. La fissure suit le modèle de
Prakash et al. (AT2) au lieu de notre AT1. En option, la rupture devient dynamique
selon Borden et al. (2012), et l'eau autour du glaçon porte le son jusqu'au bord.

## Lancer

```
julia --project=. tests_at2.jl          # tests (≈ 5 min)
julia --project=. calcul_carre.jl       # carré de 2 cm, maille 0,25 mm
julia --project=. calcul_carre.jl 0.5   # même calcul, maille 0,5 mm (plus rapide)
python outils/cartes.py resultats/carre_2cm_h250um   # images PNG
```

Les résultats vont dans `resultats/` :
- `quasistatique.csv`, `dynamique.csv`, `resultats.txt`, `journal.txt` ;
- des fichiers `.vtu` à ouvrir avec ParaView (pas mis dans git) ;
- les images `s_quasistatique.png` et `s_et_p_dynamique.png`.

Durées sur ce PC : 12 min avec une maille de 0,5 mm, 40 min avec 0,25 mm.

Options utiles de `ParamsAT2` :
- `forme = (x, y) -> …` : une autre forme de glaçon ;
- `split = :spectral` : la séparation de Miehe au lieu de celle de Prakash ;
- `dynamique = false` : sans la phase rapide ;
- `t_check` : le pas de la phase lente.

## Ce que fait le calcul

Le calcul a deux phases.

**1. Refroidissement et fissure lente (quasi-statique, Prakash).**
- Glaçon à −18 °C plongé dans l'eau à 20 °C. La chaleur entre par la surface
  (échange de Robin, h = 800 W/m²K) et la glace ne dépasse pas 0 °C.
- Toutes les 0,02 s : nouvelle température, puis boucle alternée
  « champ de phase s → déplacement u » jusqu'à convergence (schéma de Prakash).
- Énergie de fissure AT2 : `Gc((1−s)²/(2ℓ) + ℓ/2 |∇s|²)`, avec ℓ = 1 mm et
  `Gc = KIc²(1−ν²)/E` ≈ 0,96 J/m².
- Dégradation `g(s) = s² + η`, avec η = 1e-8.
- La force motrice H est le maximum dans le temps de ψ+ : l'énergie complète
  en traction, la partie déviatorique seule en compression (éq. 50 de Prakash).
- La conduction est aussi dégradée dans la fissure (k = g(s)·k0).
- Amorçage : on s'arrête dès que la longueur de fissure `L = E_frac/Gc` fait un
  saut de plus de 1 mm, plus grand que 3 fois le saut précédent.
- **S'il n'y a pas de saut**, et c'est le cas du carré (voir plus bas), la phase
  rapide rejoue le pas de 0,02 s où la fissure a le plus avancé.

**2. Rupture rapide et son (dynamique, Borden 2012), option `dynamique = true`.**
- On repart de l'état d'avant le saut. La glace suit `ρü = ∇·σ(u, s)`, en
  Newmark implicite (β = 1/4, γ = 1/2), avec dt = 0,1 µs pendant 100 µs.
- Chaque pas est refait jusqu'à 4 fois. Le but : que le choix « partie dégradée
  ou non » (selon le signe de la déformation) ne change plus pendant le pas.
  Sans ces passes, le calcul explose : la raideur bascule d'un pas à l'autre
  dans la zone rompue et crée de l'énergie.
- Le champ de phase est remis à jour à chaque pas, avec le même H.
- L'eau est un fluide acoustique en pression : `(1/ρc²) p̈ − ∇·(∇p/ρ) = 0`.
- Couplage glace/eau à l'interface : la glace reçoit la force `−p n`, et l'eau
  reçoit l'accélération normale de la glace, `(1/ρ) ∂p/∂n = ü·n`.
- Bord extérieur absorbant : `(1/ρ) ∂p/∂n = −ṗ/(ρc)`.
- **Son rayonné = énergie sortie par ce bord**, `∫∫ p²/(ρc) dΓ dt` (en J par
  mètre d'épaisseur). C'est la grandeur qui sert à classer les formes.

On suit aussi un bilan d'énergie complet : énergie élastique, énergie de fissure,
énergie cinétique de la glace, énergie de l'eau et son sorti.

## Tests (`resultats/tests/tests_at2.txt`)

| Test | Résultat |
|---|---|
| Fissure droite AT2 : énergie / (Gc × longueur) | 1,09 (h 0,25 mm), 1,05 (h 0,125 mm) ; attendu 1 |
| Thermique contre la solution exacte (Robin) | écart max 0,02 K |
| Ondes : glaçon gonflé lâché dans l'eau, sans rupture | énergie conservée à 0,6 % ; 98 % sort par le bord en 60 µs |

La perte du tableau de résultats (environ 7 % de l'énergie libérée) vient de la
mise à jour alternée du champ de phase. C'est le même terme que dans le code en
différences finies (voir `simulateur_glacon_2D/PLAN_VERIFICATION_SON.md`).

## Résultat : carré de 2 cm à −18 °C dans l'eau à 20 °C

| Maille | Pas rejoué | Énergie élastique libérée | Énergie de fissure créée | **Son sorti** | Perte (schéma alterné) |
|---|---|---|---|---|---|
| 0,5 mm | 0,18 → 0,20 s | 8,8 mJ/m | 7,9 mJ/m | **0,27 mJ/m** | 0,59 mJ/m |
| 0,25 mm | 0,22 → 0,24 s | 6,1 mJ/m | 5,5 mJ/m | **0,16 mJ/m** | 0,41 mJ/m |

Les énergies sont données par mètre d'épaisseur, car le calcul est en 2D.
Les images sont dans `resultats/carre_2cm_h250um/`.

**Ce qu'on voit.**
1. **La glace s'abîme en peau, pas en fissure.** Une couche abîmée de 1 à 2 mm
   se forme sur tout le tour du carré entre 0,05 et 0,3 s, puis s'arrête.
   La « longueur » de 35 mm est donc surtout cette couche, pas une fissure.
2. **Pourquoi la peau.** La surface se réchauffe, se dilate et se retrouve en
   **compression**. La force motrice de Prakash garde la partie déviatorique même
   en compression (éq. 50). AT2 n'a pas de seuil : la peau comprimée s'abîme dès
   les premiers centièmes de seconde. Le cœur, lui, se met en traction plus
   lentement et ne casse jamais.
3. **Pas de saut brutal.** La couche avance régulièrement, au rythme de la
   chaleur (au plus 5 à 7 mm par pas de 0,02 s). Aucun pas ne fait trois fois
   le précédent. Dans ce modèle, rien ne casse d'un coup.
4. **Le son dépend donc du pas de temps.** La phase rapide rejoue le plus grand
   pas de 0,02 s comme s'il arrivait d'un coup. Elle émet une onde de
   compression (≈ 0,7 bar près de la glace, image `s_et_p_dynamique.png`).
   Environ 3 % de l'énergie libérée sort en son. Ce chiffre dépend du pas
   `t_check` et de la maille : 0,27 contre 0,16 mJ/m, et le pas rejoué n'est pas
   le même. **Il ne peut pas encore servir à classer des formes.**
5. Avec `split = :spectral` (seules les extensions abîment, maille 0,5 mm), la
   peau s'abîme moins, mais les coins et les bords s'abîment quand même vers
   0,04 s. On ne voit toujours pas de fissure au cœur.

**Conséquence pour la question « quelle forme fait le plus de bruit ».**
La partie éléments finis marche : le couplage glace/eau, les ondes et le son sorti
sont testés, avec un bilan d'énergie fermé à 0,6 %. La loi de fissure AT2 de
Prakash, prise telle quelle, ne produit pas le craquement brutal qu'on cherche.
Pour classer des formes avec ce simulateur, il faut une loi qui garde la glace
intacte jusqu'à un seuil. Les pistes :
- l'AT1 de notre code en différences finies, ou AT2 avec une force motrice à
  seuil (Miehe 2015, critère en contrainte principale, « Rankine ») ;
- interdire l'endommagement en compression.

Ce sont des changements locaux dans `make_laws` et `step_s`.

## Différences avec notre code en différences finies (2D)

| | Différences finies (`simulateur_glacon_2D`) | Ce simulateur |
|---|---|---|
| Fissure | AT1 (seuil σc ≈ 1,8 MPa), porte hybride | AT2 (pas de seuil, pic ≈ 1,0 MPa à ℓ = 1 mm) |
| Force motrice | « hybride », pas cohérente avec la contrainte | ψ+ de Prakash, cohérente avec la contrainte |
| Conduction dans la fissure | non dégradée | k = g(s)·k0 |
| Ondes | grille décalée explicite, éponge | Newmark implicite, bord absorbant |
| Son | flux p·v sur un cercle | énergie sortie par le bord absorbant |
| Maillage | grille régulière | grille régulière de quadrangles (des triangles libres sont possibles) |

## Pièges Gridap rencontrés

- Sur une interface, il faut écrire `r.minus * (u.plus ⋅ n) * c1` et pas
  `c1 * r.minus * …`. Avec le nombre devant, le terme est **nul à l'assemblage**,
  sans aucun message d'erreur (Gridap 0.20.12).
- Il faut partir avec des accélérations initiales cohérentes. Le couplage ne
  voit que ü : une vitesse initiale non nulle de la glace face à une eau au
  repos crée de l'énergie.

## Références

- Prakash, Behera, Rahaman (2021), *A phase-field model for thermo-mechanical
  fracture*, arXiv:2110.12284 (code Gridap).
- Borden, Verhoosel, Scott, Hughes, Landis (2012), *A phase-field description of
  dynamic brittle fracture*, CMAME 217–220, 77–95.
- Miehe, Hofacker, Welschinger (2010), champ d'histoire H et séparation spectrale.
