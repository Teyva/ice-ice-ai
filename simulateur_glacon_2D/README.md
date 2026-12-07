# Simulateur 2D : son de fissuration d'un glaçon dans un verre d'eau

> **Version figée :** l'état 2D du 6 décembre 2026 est copié tel quel dans `versions/2D_v1_2026-12-06/` (code + README) et `versions/2D_v1_2026-12-06_code.zip`. Les résultats restent dans `resultats/`. La version 3D est dans le dossier voisin `simulateur_glacon_3D/`.


Le simulateur est entièrement en Julia et n'utilise aucun paquet externe : seulement la bibliothèque standard, plus `Zlib_jll`, livré avec Julia, pour écrire les PNG.

```bash
julia -t auto run.jl              # verre d'eau  -> resultats/verre
julia -t auto run_eau_infinie.jl  # eau infinie  -> resultats/eau_infinie
julia gif.jl resultats/verre      # GIF animé (options : seuil symlog en Pa, --echelle pour la barre de pression, --air-commun pour ne pas amplifier l'air)
julia figures.jl resultats/verre  # figures PNG + legendes.txt
julia optim_forme.jl              # optimisation de la forme (eau infinie) -> resultats/optim_forme
julia -t auto optim_affine.jl     # vérification sur maillage fin : carré contre meilleure forme
julia gif_optim.jl                # GIF de l'optimisation + graphes de performance
julia etude_parametres.jl         # influence de ΔT, L/H et taille -> resultats/etude_parametres
julia courbes_parametres.jl       # courbes de l'étude -> parametres.png
julia etude_dT_complet.jl         # son total sur 10 s en fonction de ΔT (mode complet)
julia tests.jl                    # tests de vérification (~2 min) -> resultats/tests/tests_resultats.txt
julia courbe_dT_complet.jl        # -> dT_complet.png
```

Il faut Julia 1.10 ou plus récent. Aucun `Pkg.add` n'est nécessaire.

### Options principales (dans `run.jl` / `run_eau_infinie.jl`)

| Paramètre | Valeurs | Effet |
|---|---|---|
| `mode` | `:simple` / `:complet` | Simple : 1re salve de fissuration seulement. Complet : après chaque salve, la thermique reprend avec le glaçon fissuré, et on enchaîne les événements jusqu'à `t_max` (ou `max_events`). |
| `damping` | `true` / `false` | Amortissement interne Kelvin-Voigt, avec un Q par matériau à `f_ref` = 50 kHz : glace 300, verre 1000, eau 10⁶, air 3000. Avec `false`, plus aucune perte interne. |
| `scene` | `:verre` / `:eau_infinie` | Verre d'eau, ou glaçon immergé dans une eau illimitée (bords absorbants). |
| `driving` | `:hybride` / `:energie` / `:rankine` | Force motrice de la rupture (voir plus bas). |
| `dx` | 0,25 mm (défaut) / 0,5 mm | Maillage fin, ou maillage grossier environ 8 fois plus rapide. |
| Fichier | Rôle |
|---|---|
| `src/Glacon2D.jl` | Le modèle complet : thermique, champ de phase, ondes, amortissement, modes |
| `src/ImagePNG.jl`, `src/ImageGIF.jl` | PNG et GIF en Julia pur |
| `run.jl`, `run_eau_infinie.jl` | Les deux cas types |
| `gif.jl`, `figures.jl` | GIF animé (horodatage) et figures |
| `optim_forme.jl`, `src/Forme.jl` | Optimisation de forme : grille glace/eau, symétrie, contraintes, algorithme génétique |
| `optim_affine.jl`, `gif_optim.jl`, `reclasse_flux.jl` | Vérification sur maillage fin, GIF et graphes, reclassement au flux exact |
| `disque.jl`, `comparaison_octogone.jl` | Disque comparé au carré et à l'octogone |
| `defauts.jl`, `src/Defauts.jl` | Défauts aléatoires (surtout en surface) et leur effet sur le son |
| `recalibre.jl` | Études refaites avec σc = 1,0 MPa (l_pf = 3,35 mm) |
| `analyse_son.jl` | Analyse des enregistrements de l'expérience (craquements, énergies, facteurs) |
| `tests.jl` | Tests de vérification contre des solutions exactes |
| `etude_dT_complet.jl`, `courbe_dT_complet.jl` | Son total sur 10 s en fonction de ΔT |
| `etude_parametres.jl`, `courbes_parametres.jl` | Étude de paramètres (ΔT, L/H, taille) et ses courbes |
| `src/Police.jl` | Police bitmap et tracés pour les GIF |
| `son.jl` | Signal d'un micro converti en WAV : vitesse réelle et ralenti ×1000 |
| `resultats/` | Résultats calculés (voir plus bas) |
| `archive/` | Ancienne version à trajectoire imposée |

Dans le GIF, l'air a sa propre échelle de couleur (amplification indiquée en bas à gauche, « air : xN »), car la pression y est ~1000 à 5000 fois plus faible que dans l'eau. `--air-commun` revient à une échelle unique.

## Modèle : la fissure n'est pas imposée

1. **Thermique.** Diffusion de la chaleur dans la glace. L'échange est convectif avec l'eau (h = 800 W/m²/K) et quasi nul avec l'air. La surface est plafonnée à 0 °C pour représenter la fusion.
2. **Rupture par champ de phase AT1.** La longueur interne l = 1 mm fixe une résistance en traction σc ≈ 1,8 MPa, et la ténacité donne Gc = 0,96 J/m². La contrainte est séparée en partie volumique et partie déviatorique (séparation d'Amor). La force motrice « hybride » est l'énergie de traction, comptée seulement là où la contrainte principale dans le plan dépasse 0,5 σc : on garde des fissures nettes, et la peau chaude comprimée ne casse pas. L'endommagement est irréversible.
5. **Amortissement** (désactivable). Viscosité de Kelvin-Voigt réglée par un facteur de qualité Q à 50 kHz. Les pertes augmentent avec la fréquence (Q ∝ 1/f).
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

## Résultats avec amortissement (`resultats/`)

| Dossier | Cas | Événements |
|---|---|---|
| `verre_simple` | Verre, mode simple, maillage fin | Coins du bas à 1,0 s ; pic dans l'eau 0,54 MPa, dans l'air 127 Pa |
| `eau_simple` | Eau infinie, mode simple, maillage fin | 4 coins à 1,0 s ; pic dans l'eau 0,37 MPa |
| `verre_complet_grossier` | Verre, mode complet sur 15 s, dx = 0,5 mm | 1,0 s (coins du bas), 2,4 s (coins du haut), 4,0 s et 4,9 s (fissures parallèles aux faces latérales) |
| `eau_complet` | Eau infinie, mode complet sur 6 s, maillage fin | 1,0 s (4 coins), 3,4 s (branches parallèles aux faces, à environ 5 mm de profondeur) |
| `eau_complet_grossier` | Eau infinie, mode complet sur 15 s, dx = 0,5 mm | 1,0 / 2,9 / 3,3 / 14,2 s. À 3,3 s, toute la périphérie s'endommage : c'est un artefact du maillage grossier, absent sur maillage fin |
| `*_sans_amortissement` | Anciennes versions, sans amortissement | |

Les fissures tardives, parallèles aux faces, sont à confirmer : il faudrait une comparaison maillage fin / grossier en mode complet sur le verre et une étude de sensibilité à `gate_frac` et à `l_pf`.


## Optimisation de la forme (scène eau infinie)

Réglages : eau infinie à 20 °C, glace à -18 °C, aucun amortissement, aucun défaut.
- **Zone de conception :** carré de 40 mm découpé en 20 × 20 cases de 2 mm, chacune glace ou eau.
- **Symétrie :** celle du carré, imposée, soit 55 booléens indépendants.
- **Contraintes :** volume fixé à 784 mm² (un carré de 28 mm), glace d'un seul tenant, pas de poche d'eau enfermée.
- **Lissage :** flou gaussien de 1 mm puis seuil, avant chaque calcul.
- **Critère :** énergie acoustique qui traverse un cercle de micros de rayon 30 mm, intégrée sur 120 µs après la première fissure. Une fissure qui arrive plus tard ne compte pas.
- **Algorithme :** génétique, 32 formes par génération, 40 générations, 1144 formes distinctes, ~30 min sur 4 cœurs (maille 0,5 mm).

| | Carré 28 mm | Meilleure forme (octogone arrondi, ~32 mm) |
|---|---|---|
| Maille 0,5 mm, p²/ρc | 0,0251 J/m, fissure à 1,0 s | 0,207 J/m (×8,2), fissure à 2,6 s |
| Maille 0,5 mm, flux p·v | 0,0302 J/m | 0,261 J/m (×8,7) |
| Maille 0,25 mm, p²/ρc | 0,0222 J/m, fissure à 1,0 s | 0,206 J/m (×9,3), fissure à 2,4 s |
| Maille 0,25 mm, flux p·v | 0,0260 J/m | 0,259 J/m (×10,0) |

**Mesure du son.** L'optimisation a utilisé ∮∫ p²/(ρc) dt dl, qui suppose une onde plane. `reclasse_flux.jl` recalcule les 30 meilleures formes avec le flux exact ∮∫ p (v·n) dt dl. Le flux vaut 15 à 25 % de plus que p²/ρc, mais le classement ne change presque pas : les 10 premières formes gardent leur place, à une inversion près entre la 2e et la 3e. Résultat dans `reclassement_flux.csv`.

**Ce qui fait gagner :** pas de coin vif. Le carré casse tôt à ses coins, avec peu d'énergie stockée. La forme arrondie retarde la rupture, la contrainte thermique monte plus haut, puis quatre fissures parallèles aux faces partent en même temps. Dans toutes les formes testées, l'énergie émise croît fortement avec le temps d'amorçage.

**Limites :**
- La forme optimale est déjà dans la population de départ, et 40 générations ne l'ont pas battue : c'est un bon optimum local, pas une preuve d'optimum global.
- Les fissures parallèles aux faces restent à confirmer (voir plus haut).
- En 2D, la composante « gonflement » (monopôle) est surestimée par rapport à la 3D.
- Seul le premier événement (120 µs) est compté.

Fichiers (`resultats/optim_forme/`) :
- `optim.gif`, `forme_optimale.png` ;
- `meilleure_forme.txt`, `historique.csv`, `evaluations.csv`, `affine.txt` ;
- `ondes_meilleure_forme.gif`, `ondes_carre.gif` (maille fine) ;
- `cercle_*.csv` (puissance qui traverse le cercle en fonction du temps).


## Influence des paramètres (`etude_parametres.jl`)

Réglages : eau infinie, rectangles à coins vifs, sans défaut ni amortissement, maille 0,25 mm.
- **Mesure :** flux exact sur un cercle de 35 mm pendant 150 µs, premier événement seulement.
- **Référence :** facteur 1 = carré de **2 cm** à ΔT = 38 K (glace -18 °C, eau 20 °C).
- **Détection :** amorçage cherché toutes les 0,02 s.

| Paramètre | Résultat |
|---|---|
| ΔT eau - glace (carré 2 cm) | Pas de fissure en dessous d'environ 30 K (en 12 s). Au-dessus, le son *diminue* quand ΔT augmente : ×1,5 à 30 K, ×1 à 38 K, ×0,5 à 60 K. Une glace très froide casse plus tôt, quand seule une fine couche est en contrainte, donc avec moins d'énergie stockée. |
| L/H (surface 4 cm²) | Baisse lente : ×0,95 à 1,5, ×0,89 à 2, ×0,68 à 3. Le point L/H = 4 (×1,08) a une épaisseur de 1 cm, dans la zone peu fiable. |
| Taille | Carré de 1 cm : ×0,26, soit un carré de 2 cm environ 3,8 fois plus fort (pas 2). Entre 1,25 et 2 cm, le son suit à peu près le côté. Au-delà, il plafonne : ×1,07 à 3 cm, ×1,19 à 4 cm. |

**Robustesse (`robustesse.csv`) :** on décale le côté de ±5 % ou on passe à une maille de 0,2 mm.
- Le carré de 2 cm varie de ±5 %.
- Le carré de 1 cm varie de ±20 %. Sa taille est proche de la longueur interne du champ de phase (1 mm), et la bande de fissure fait 2 à 4 mm.
- Les points dont une dimension fait 1 cm ou moins sont donc peu fiables.

L'ancienne version avec la référence de 1 cm est gardée dans `parametres_ref_1cm.*`.

### Son total sur 10 s en fonction de ΔT (`etude_dT_complet.jl`)

Carré de 2 cm en mode complet : tous les événements sur 10 s sont comptés.

| ΔT (K) | 30 | 32 | 34 | 38 | 42 | 45 | 50 | 55 | 60 |
|---|---|---|---|---|---|---|---|---|---|
| Événements | 1 | 1 | 2 | 2 | 2 | 3 | 5 | 7 | 4 |
| 1er événement | 1,49 | 1,45 | 1,26 | 1,00 | 0,93 | 0,83 | 0,65 | 0,59 | 0,51 |
| Total sur 10 s | 1,49 | 1,45 | 4,41 | 5,80 | 5,60 | 5,66 | 4,77 | 3,88 | 3,36 |

**Lecture :**
- Le son total est dominé par une deuxième fissuration, plus tardive (1,3 à 6,6 s) et 2 à 5 fois plus forte que la première.
- Le total est maximal entre 38 et 45 K.
- À 30-32 K, la deuxième fissuration n'arrive pas avant 10 s ; elle viendrait peut-être plus tard.
- Au-delà de 45 K, il y a plus d'événements, mais chacun est plus faible : la rupture arrive plus tôt, avec moins d'énergie stockée.

## Tests de vérification (`tests.jl`)

| Test | Résultat |
|---|---|
| Thermique : échange convectif, comparé à la solution exacte (Carslaw et Jaeger) | Écart max 0,39 K (dx 0,25 mm) puis 0,20 K (dx 0,125 mm) : converge |
| Dilatation uniforme d'un corps libre | Contrainte nulle (1e-9 MPa) |
| Disque à température parabolique, déformation plane | Écart RMS 2,6 % puis 1,3 % en divisant dx par 2 : converge |
| Énergie d'une fissure droite | 1,002 × Gc × longueur |
| Flux à travers des cercles de 20, 27,5 et 35 mm | Identiques à 0,2 % près (milieu sans pertes) |
| Vitesse du son mesurée | 1443 m/s (eau : 1480 m/s, -2,5 %) |
| p²/ρc / flux | 0,77 / 0,80 / 0,85 : on tend vers 1 en s'éloignant (champ proche) |
| Maillage 0,5 / 0,33 / 0,25 / 0,2 mm, carré de 2 cm | ×1,08 / ×1,05 / ×1,00 / ×1,09 : stable à ±5-9 %, sans convergence nette |

**Ce que ces tests ne vérifient pas :**
- Que la glace réelle casse au même endroit et au même moment. Cela demande des expériences (résistance, défauts, 3D).
- Le bilan d'énergie complet d'un événement (énergie élastique libérée = rupture + ondes).

### Bilan d'énergie du premier événement (`bilan_energie.jl`, carré 2 cm)

| ΔT (K) | 30 | 34 | 38 | 45 | 50 | 60 |
|---|---|---|---|---|---|---|
| Amorçage (s) | 1,58 | 1,08 | 0,86 | 0,66 | 0,54 | 0,42 |
| σ1 max à l'amorçage (MPa) | 1,52 | 1,62 | 1,66 | 1,74 | 1,82 | 1,89 |
| Énergie élastique stockée (J/m) | 0,166 | 0,169 | 0,167 | 0,171 | 0,166 | 0,175 |
| Libérée en 150 µs (J/m) | 0,094 | 0,086 | 0,085 | 0,087 | 0,078 | 0,074 |
| Rupture Gc·L (J/m) | 0,033 | 0,025 | 0,024 | 0,021 | 0,019 | 0,016 |
| Rayonnée (flux, J/m) | 0,017 | 0,015 | 0,012 | 0,010 | 0,008 | 0,006 |
| Part rayonnée de l'énergie libérée | 18 % | 17 % | 14 % | 11 % | 10 % | 8 % |

**Lecture :**
- L'énergie stockée à l'amorçage est la même pour tous les ΔT, à ±3 % près.
- À faible ΔT, la zone en traction est plus profonde. La fissure va plus loin (rupture ×2) et une plus grande part de l'énergie part en son.
- Le bilan ne se ferme qu'à ~70 %. Environ 30 % de l'énergie stockée disparaît pendant la rupture dynamique, au-delà de Gc·L. C'est une dissipation propre au schéma d'endommagement, à cause du champ d'histoire H et de la chute de raideur à déformation fixée. Le son absolu en dépend : il faut le lire en relatif.

## Glaçon « sphérique » (disque en 2D, `disque.jl`)

Réglages : eau infinie, glace à -18 °C, sans défaut ni amortissement, maille 0,25 mm. Le son est le flux exact, en mode complet sur 10 s (amorçage cherché toutes les 0,02 s).

| Surface 781 mm² | Carré 28 mm | Octogone optimisé | Disque |
|---|---|---|---|
| 1re fissuration | 0,92 s, 0,0198 J/m | 2,18 s, 0,229 J/m (×11,5) | 4,18 s, 0,437 J/m (×22) |
| Son total sur 10 s | 0,085 J/m (3 événements) | 0,229 J/m (×2,7) | 0,437 J/m (×5,1) |

| Surface 400 mm² | Carré 2 cm | Disque |
|---|---|---|
| 1re fissuration | 0,86 s, 0,0116 J/m | 2,76 s, 0,204 J/m (×17,6) |
| Son total sur 10 s | 0,067 J/m | 0,204 J/m (×3,0) |

**Lecture :**
- Le disque n'a aucune concentration de contrainte. Il casse le plus tard, en une seule fissuration annulaire tout autour, et c'est la forme la plus bruyante.
- L'optimisation ne l'avait pas trouvé pour deux raisons. Ses cases de 2 mm ne permettent pas un disque lisse. Et sa limite de 4 s aurait noté 0 le disque de 781 mm², qui casse à 4,18 s.

**Limites :**
- C'est la forme la plus sensible aux défauts réels : une bulle, ou le cœur opaque d'un glaçon, ferait casser bien plus tôt.
- La bande endommagée est large et légèrement à 4 lobes, à cause de l'anisotropie de la grille.

## Défauts aléatoires (`defauts.jl`, `src/Defauts.jl`)

**Modèle de défauts :** micro-fissures déjà rompues (d = 1), placées et orientées au hasard.
- Longueur : 0,5 à 2 mm, soit de l'ordre de l_pf ; un défaut plus petit compte peu dans ce modèle.
- Densité : environ 10 par cm² à la surface, divisée par e tous les 2 mm de profondeur (glaçon abîmé par un long séjour au congélateur).
- Option : bulles groupées au cœur (`bulles_coeur`), image de la congélation lente depuis l'extérieur.

**Test :** premier événement, flux exact, 6 tirages par forme.

| Forme | Sans défaut | Avec défauts : moyenne (min - max) | Amorçage avec défauts |
|---|---|---|---|
| Carré 2 cm | 0,0116 J/m, 0,86 s | 0,0017 (0,0003 - 0,0037) : ÷7 | 0,77 s (0,50 - 0,98) |
| Disque 400 mm² | 0,204 J/m, 2,76 s | 0,0109 (0,0003 - 0,024) : ÷19 | 1,29 s (0,66 - 1,92) |
| Carré 28 mm (lissé) | 0,0197 J/m, 0,92 s | 0,00074 (0,00014 - 0,0021) : ÷27 | 0,64 s (0,42 - 0,76) |
| Octogone | 0,229 J/m, 2,18 s | 0,0065 (0,0003 - 0,022) : ÷35 | 0,96 s (0,54 - 1,58) |
| Disque 781 mm² | 0,437 J/m, 4,18 s | 0,0055 (0,0002 - 0,014) : ÷80 | 1,09 s (0,50 - 1,44) |

**Lecture :**
- Les défauts font casser plus tôt, avec une petite fissure locale qui part d'un défaut : le premier événement est 7 à 80 fois plus faible.
- Les formes arrondies restent en moyenne 6 à 9 fois plus fortes que les carrés, mais l'écart entre tirages atteint un facteur 50.
- L'avantage du disque sur l'octogone disparaît.

**Limite :** seul le premier événement est compté. L'énergie non libérée peut partir dans des événements suivants.

### Défauts groupés au cœur (`julia defauts.jl resultats/defauts 6 coeur 1`)

Réglages : même nombre de micro-fissures que le profil surface, mais leur densité est maximale au centre (décroissance sur 3 mm depuis le point le plus profond). On ajoute 4 bulles de 0,25 à 0,6 mm au cœur.

| Forme | Sans défaut | Défauts en surface (médiane) | Défauts au cœur (médiane) | Amorçage, cœur |
|---|---|---|---|---|
| Carré 2 cm | 0,0116 | 0,0014 | 0,00017 | 0,42 - 0,56 s |
| Disque 400 mm² | 0,204 | 0,0095 | 0,0142 | 0,48 - 0,72 s |
| Carré 28 mm | 0,0197 | 0,00058 | 0,0046 | 0,54 - 0,78 s |
| Octogone | 0,229 | 0,0044 | 0,00035 | 0,70 - 1,36 s |
| Disque 781 mm² | 0,437 | 0,0037 | 0,048 | 0,38 - 1,10 s |

**Lecture :**
- Le cœur est en traction pendant le réchauffement, donc les défauts au cœur font casser encore plus tôt (0,4 à 0,8 s).
- Les résultats sont bimodaux. Soit une vraie fissure part (0,02 à 0,09 J/m pour les grandes formes), soit le « premier événement » n'est qu'une petite croissance autour d'un défaut (1e-6 à 1e-4 J/m).
- Avec des défauts, le premier événement n'est donc plus un bon critère : il faut sommer le son sur une durée (mode complet).

## Glace recalibrée à 1,0 MPa (`recalibre.jl`)

Réglages : la résistance mesurée de la glace (0,8 à 1,25 MPa, Schulson et Currier 1983) impose, avec Gc inchangé, l_pf = 3 E Gc / (8 σc²) ≈ 3,35 mm. Maille 0,5 mm, mode complet sur 10 s, ΔT = 38 K sauf mention contraire.

| Cas | Événements | Son total 10 s (J/m) | 1re fissure |
|---|---|---|---|
| Carré 2 cm | 40 (micro-événements) | 0,00031 | 0,72 s |
| Disque 400 mm² | 1 | 0,046 | 1,42 s |
| Carré 28 mm | 40 | 0,0011 | 0,76 s |
| Octogone | 1 | 0,0019 | 1,80 s |
| Disque 781 mm² | 1 | 0,149 | 2,06 s |
| Carré 3 cm / 4 cm | 26 / 40 | 0,0041 / 0,0026 | 0,70 s |
| Carré 2 cm, ΔT = 20 / 24 / 28 K | 0 / 0 / 24 | 0 / 0 / 0,00026 | — / — / 1,78 s |

**Lecture :**
- Avec une longueur interne de 3,35 mm, comparable à la taille du glaçon, les carrés ne cassent plus d'un coup. Ils s'endommagent progressivement, en dizaines de micro-événements presque silencieux : 40 à 200 fois moins de son qu'avec le réglage d'origine.
- Seules les formes rondes gardent un vrai craquement.
- Les défauts (1 à 4 mm) déclenchent l'endommagement tout de suite (0,02 à 1,5 s), avec très peu de son.
- Cela contredit l'observation courante : un glaçon cubique craque de façon audible dans un verre. C'est pourquoi la résistance plus faible de la vraie glace vient plus probablement de ses défauts (réglage d'origine l = 1 mm + défauts) que d'une longueur interne plus grande. L'expérience (protocole et `analyse_son.jl`) doit trancher.
