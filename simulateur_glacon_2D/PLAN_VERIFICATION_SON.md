# Plan : vérifier notre calcul du son (ce qu'on ajoute aux modèles de fissure de la littérature)

**Question :** l'article de Prakash et al. (et le champ de phase en général) dit où et quand la glace casse. Ce qu'on **ajoute**, c'est la partie qui transforme ce craquement en son : la phase dynamique, l'eau et la mesure de l'énergie rayonnée. Est-ce que cette partie est correcte, ou faut-il la changer ?

Tout se fait **en 2D** (`Glacon2D.jl`), sur le carré de 2 cm dans l'eau infinie, −18 °C / 20 °C, dx = 0,25 mm.

---

## 1. Ce qu'on ajoute, en équations

1. **Départ de la dynamique :** on part de l'état quasi-statique juste avant le saut. La glace est précontrainte et l'eau est au repos, avec $p' = 0$.
2. **Élastodynamique** dans la glace et dans l'eau, sur grille décalée (Virieux) :
   $\rho\,\partial_t\mathbf v = \nabla\cdot\boldsymbol\sigma$, $\partial_t\boldsymbol\varepsilon = \mathrm{sym}\,\nabla\mathbf v$. L'eau a $\mu = 0$ et $K = \rho c^2$. Les bords absorbent (Cerjan).
3. **Fissure pendant la dynamique :** à chaque pas, on met à jour $\mathcal H$ et on fait 2 balayages du champ de phase. La fissure s'ouvre, la raideur chute et l'énergie élastique part en ondes.
4. **Son :** $E_{son} = \int\!\oint p'\,(\mathbf v\cdot\mathbf n)\,\mathrm dl\,\mathrm dt$ sur un cercle de micros de 35 mm, pendant `t_dyn` = 60 à 150 µs.

## 2. Ce qui est déjà vérifié (`tests.jl`, tous OK)

| Test | Résultat | Ce que ça prouve |
|---|---|---|
| Flux à travers 3 cercles (20 / 27,5 / 35 mm) | identiques à 0,2 % | l'eau transporte l'énergie sans pertes ; la mesure ne dépend pas du rayon |
| Vitesse du son mesurée | 1443 m/s (−2,5 %) | la propagation dans l'eau est correcte |
| $p^2/\rho c$ / flux | 0,77 → 0,85 en s'éloignant | on est en champ proche ; le **flux** est la bonne mesure, pas $p^2/\rho c$ |
| Maillage 0,5 → 0,2 mm | son à ±9 % | stable, mais sans convergence nette |

## 3. Les points suspects (relevés en relisant le code et les résultats)

### ⚠️ A. Le bilan d'énergie ne se ferme pas
Pour un événement, il faudrait : énergie élastique libérée = rupture + son + ce qui reste dans la glace et dans l'eau.

| | Libérée | Rupture | Son | Reste (glace + eau) | **Bilan fermé à** |
|---|---|---|---|---|---|
| 2D, carré 2 cm, ΔT = 38 K (`bilan_energie.jl`) | 0,085 J/m | 0,024 | 0,012 | — | **≈ 70 %** (README) |
| 3D, cube 2 cm, 1er craquement | 0,717 mJ | 0,336 | 0,033 | 0,020 | **54 %** |

Il manque 30 à 46 % de l'énergie. C'est plus que le son lui-même : le son absolu n'est donc pas fiable tant qu'on ne sait pas où passe cette énergie.

**Cause probable :** la force motrice n'est pas cohérente avec la contrainte. La contrainte dégrade toute l'énergie déviatorique, même en compression, et l'énergie de traction partout. Mais la force motrice « hybride » vaut zéro en compression et sous le verrou $\sigma_1 < 0{,}5\,\sigma_c$. Quand $d$ augmente dans ces mailles, poussé par le Laplacien depuis les voisines, de l'énergie élastique disparaît sans être comptée comme rupture :

$$\dot E_{perdue} = \int (\psi_{dégradée} - \mathcal H)\,\bigl(-g'(d)\bigr)\,\dot d$$

Ce terme est positif là où la force motrice est sous-estimée (compression, verrou). Il est négatif là où le champ d'histoire $\mathcal H$ dépasse l'énergie actuelle. V1 dira lequel domine.

Ambati et al. (2015) signalent justement que la formulation hybride n'est pas variationnelle. Remarque : la force motrice de **Prakash** (énergie déviatorique comptée aussi en compression) est cohérente avec sa contrainte. Elle devrait mieux fermer le bilan. C'est un lien direct avec le plan AT2.

### ⚠️ B. La fenêtre de 100 à 150 µs coupe le son
Sans amortissement, la glace continue de vibrer après la fissure et rayonne encore dans l'eau. En 3D, à la fin des 100 µs, il reste **13 µJ** d'énergie cinétique dans la glace, contre **33,5 µJ** de son mesuré. Une partie de ce reste deviendra du son plus tard : on sous-estime peut-être le son jusqu'à environ 40 %.

### B. Autres points à contrôler
- **C. Champ de phase non convergé à chaque pas :** seulement 2 balayages par pas de temps. Si $d$ « traîne », la vitesse de la fissure et le son en dépendent.
- **D. Vitesse de la fissure :** elle doit rester sous la vitesse de Rayleigh de la glace, $c_R \approx 0{,}93\,c_s \approx 1800$ m/s, et en pratique sous 0,5 à 0,6 $c_R$. Elle n'a jamais été mesurée.
- **E. Interface glace/eau :** elle n'a jamais été testée seule. On utilise une moyenne harmonique de $\mu$, donc un glissement libre. À vérifier sur une onde plane, avec $T = 2Z_2/(Z_1+Z_2)$.
- **F. Surpression lente :** l'ouverture des fissures augmente le volume du glaçon, ce qui pousse l'eau. Une partie du flux $p\,v$ est ce travail de poussée, quasi statique, et pas une onde. Il faut séparer la partie rayonnée de la partie lente.

## 4. Les vérifications proposées

| # | Vérification | Comment | Critère « correct » | Durée |
|---|---|---|---|---|
| **V1** | **Où passe l'énergie manquante** | Ajouter au pas de temps le terme $\int(\psi_{dég}-\mathcal H)(-g')\dot d$ et la dissipation de $k_{res}$. Refaire le bilan. | Bilan fermé à ±5 % avec ce terme | 40 min |
| **V1b** | Force motrice cohérente | Même calcul avec $\psi^+$ = énergie dégradée exacte, sans verrou. C'est la force motrice de Prakash, en AT1. | Si le bilan se ferme, la cause est confirmée | 20 min |
| **V2** | Fenêtre de temps | `t_dyn` = 150 → 600 µs, flux cumulé en fonction du temps | Le flux cumulé atteint un plateau ; sinon, prendre la valeur au plateau ou ajouter l'amortissement de la glace (Q = 300, déjà codé) | 20 min |
| **V3** | Convergence du champ de phase | `n_pf_sweeps` = 2 / 10 / 50 | Son stable à ±5 % | 20 min |
| **V4** | Vitesse de la fissure | Position de la pointe ($d > 0{,}5$) en fonction du temps, à partir des images | $v < c_R$ ; ordre de grandeur 0,3 à 0,6 $c_R$ | 15 min |
| **V5** | Interface glace/eau | Onde plane P en incidence normale, de la glace vers l'eau | Coefficients de transmission et de réflexion à ±3 % de la théorie | 30 min |
| **V6** | Partie rayonnée / partie lente | Flux filtré : on retire la composante sous ~5 kHz | Dire quelle part du « son » est vraiment une onde | 20 min |

**Total : environ 3 h**, calculs compris (ils tournent en parallèle sur le PC).

## 5. Ce que ça peut changer

- Si **V1/V1b** confirment la perte : on passe à une force motrice cohérente, soit celle de Prakash, soit une correction de l'hybride, et on refait les résultats de référence. Le **classement** des formes pour l'optimisation devrait rester le même, mais les **valeurs absolues** du son changeront.
- Si **V2** montre que le flux continue de monter : on mesure le son jusqu'au plateau, ou on remet l'amortissement de la glace, qui est physique (Q ≈ 300).
- Si **V3, V4, V5** sont bons : la partie ondes est validée telle quelle.

Ordre proposé : **V1 → V1b → V2**, les trois qui peuvent changer le résultat, puis V3 à V6.
