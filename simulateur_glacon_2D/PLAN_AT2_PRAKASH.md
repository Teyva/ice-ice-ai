# Plan : la loi de fissure de Prakash et al. (2021) dans le simulateur 2D

**Question :** si on remplace notre calcul des fissures par celui de l'article arXiv:2110.12284, est-ce qu'on obtient encore un son, et lequel ?

**Principe :** on garde tout le reste du simulateur 2D (thermique, ondes, eau, son). On ne remplace que la partie « fissure » par celle de l'article. C'est une **option** (`fissure = :prakash`), pas une réécriture : le modèle actuel reste le défaut, et on peut comparer les deux sur exactement le même calcul.

Leur modèle est quasi-statique et n'a pas d'ondes. On utilise donc leur loi de fissure pendant notre phase quasi-statique **et** pendant notre phase dynamique. Cela revient à faire un modèle « AT2 dynamique », proche de Borden et al. (2012).

---

## 1. Ce qui change dans la physique

| Brique | Aujourd'hui (notre modèle) | Avec l'option `:prakash` | Fichier / fonction |
|---|---|---|---|
| **Énergie de fissure** | AT1 : $\dfrac{3G_c}{8\ell}\left(d + \ell^2\lvert\nabla d\rvert^2\right)$ | **AT2** : $G_c\left(\dfrac{d^2}{2\ell} + \dfrac{\ell}{2}\lvert\nabla d\rvert^2\right)$ | `pf_sweeps!`, `fracture_energy` |
| **Équation de $d$** | $2(1-d)\mathcal H - \dfrac{3G_c}{8\ell} + \dfrac{3G_c\ell}{4}\Delta d = 0$ | $2(1-d)\mathcal H - \dfrac{G_c}{\ell}\,d + G_c\ell\,\Delta d = 0$ (leur éq. 53, avec $d = 1-s$) | `pf_sweeps!` |
| **Seuil** | oui : rien tant que $\mathcal H < 3G_c/16\ell$, d'où $\sigma_c$ ≈ 1,8 MPa | **aucun** : $d > 0$ dès que $\mathcal H > 0$ ; pic de contrainte $\tfrac{9}{16}\sqrt{EG_c/3\ell}$ ≈ 1,0 MPa | (conséquence) |
| **Force motrice $\psi^+$** | « hybride » : énergie complète si $\mathrm{tr}\,\varepsilon^e > 0$ **et** $\sigma_1 \ge 0{,}5\,\sigma_c$, sinon 0 | **leur éq. 50** : énergie complète si $p \ge 0$, **partie déviatorique** si $p < 0$, sans verrou | `psi_plus` |
| **Irréversibilité** | champ d'histoire $\mathcal H$ **et** $d \ge d_{ancien}$ | champ d'histoire $\mathcal H$ seulement, comme dans l'article. On garde $0 \le d \le 1$ | `pf_sweeps!` |
| **Contrainte $\sigma$** | Amor : la partie volumique n'est pas dégradée en compression | **identique** (leur éq. 46 est la même séparation) | `compute_stress!`, pas de changement |
| **Dégradation** | $g = (1-d)^2 + 10^{-6}$ | $g = (1-d)^2 + \eta$, avec $\eta = 10^{-8}$ dans l'article ; on garde $10^{-6}$ pour la stabilité du schéma explicite | inchangé |
| **Conduction** | $k_i$ constant | **$k = g(d)\,k_i$** : la fissure isole (leur éq. 36) | `thermal_step!` |
| **Couplage thermique** | à sens unique, $T \to$ mécanique | **pareil en pratique** : leur couplage « fort » se réduit à $k = g(d)\,k_0$, car ils prennent $\pi_{dis} = 0$ (pas de chaleur dégagée par la fissure) | — |
| **Amorçage** | saut du volume rompu ($d > 0{,}5$) | même critère, mais **à surveiller** : avec AT2, la zone rompue peut grandir progressivement sans saut net | `run_simulation` |
| **Ondes, eau, son, schéma** | Virieux, Cerjan, flux $p\,v$ sur un cercle | **inchangés** | — |

En une phrase : on change la loi qui dit **quand et où** la glace s'endommage, mais pas la façon dont l'énergie libérée devient du son.

## 2. La longueur interne $\ell$

Avec AT2, la résistance dépend de $\ell$ autrement qu'avec AT1 :

$$\sigma_{max}^{AT2} = \frac{9}{16}\sqrt{\frac{E\,G_c}{3\,\ell}}$$

| $\ell$ | $\sigma_{max}$ AT2 | Remarque |
|---|---|---|
| 1 mm (comme aujourd'hui) | **≈ 1,0 MPa** | Tombe dans la résistance mesurée de la glace (0,8 à 1,25 MPa, Currier & Schulson) |
| 0,29 mm | ≈ 1,8 MPa (même $\sigma_c$ que notre AT1) | Trop petit pour une maille de 0,25 mm (il faut $\ell \ge 2\,\Delta x$) : il faudrait dx = 0,125 mm, soit 4× plus de mailles et 8× plus long |

**Choix proposé :** $\ell$ = 1 mm, dx = 0,25 mm, comme le modèle actuel. On compare donc deux modèles « à $\ell$ égal ».

## 3. Les calculs prévus (carré de 2 cm, eau infinie, −18 °C / 20 °C, dx = 0,25 mm, sans défaut)

| Cas | Fissure | Force motrice | Conduction | But |
|---|---|---|---|---|
| **A** (référence) | AT1 | hybride | $k_i$ | notre modèle actuel, déjà validé |
| **B** | AT2 | Prakash | $g(d)\,k_i$ | **leur modèle complet** : la réponse à ta question |
| **C** | AT2 | hybride | $k_i$ | isoler l'effet « pas de seuil » (AT1 → AT2) |
| **D** | AT1 | Prakash | $k_i$ | isoler l'effet « force motrice sans verrou » |

Toutes en mode `:simple` (premier craquement). Si B donne un son, on refait B en mode `:complet` pour voir l'effet de $k = g\,k_i$ sur les craquements suivants.

**Ce qu'on compare :** l'instant d'amorçage, le trajet des fissures (image), la longueur de fissure, l'énergie de rupture, l'**énergie du son** (flux sur le cercle de micros), le pic de pression et la forme du signal au micro.

## 4. Ce que j'attends (avant calcul, à confirmer)

- **B :** un endommagement diffus qui commence tôt aux coins et sur la peau. Un « craquement » moins net, peut-être sans saut détectable. **Un son plus faible**, car l'énergie élastique s'est en partie dissipée lentement avant la rupture. La peau risque de se décoller.
- **C :** amorçage plus tôt que A, parce que 1,0 MPa < 1,8 MPa. Moins d'énergie stockée, donc moins de son.
- **D :** la peau comprimée s'endommage, comme avec l'ancienne option `driving = :energie`.

## 5. Le code de l'article

Je reprends leurs formules (éq. 46 à 53, et les fonctions `ΨPos`, `σ_elasMod`, `stepPhaseField`). Je ne reprends pas leur code tel quel : il est écrit pour les éléments finis (Gridap), alors que notre simulateur est en différences finies. Sur notre grille, leur `stepPhaseField` devient une mise à jour de Gauss-Seidel :

$$d \leftarrow \mathrm{clamp}\!\left(\frac{2\mathcal H + c\,\Sigma_{voisins}\,d}{2\mathcal H + G_c/\ell + n_v\,c},\;0,\;1\right),\qquad c = \frac{G_c\,\ell}{\Delta x^2}$$

## 6. Étapes et durée estimée

| Étape | Durée |
|---|---|
| 1. Option `fissure = :at1 / :at2`, force motrice `:prakash`, `k = g k` en option (`Glacon2D.jl`, environ 40 lignes) | 45 min |
| 2. Tests : barreau 1D en traction (pic AT2 = $\tfrac{9}{16}\sqrt{EG_c/3\ell}$), et vérifier que le cas A redonne exactement les anciens résultats | 30 min |
| 3. Calculs A, B, C, D en parallèle (environ 10 à 20 min chacun sur ce PC) | 30 min |
| 4. Images, GIF de B, tableau comparatif, fiche des résultats, commit et push | 45 min |
| **Total** | **environ 2 h 30**, ou 3 h si la détection de l'amorçage doit être adaptée pour AT2 |

**Risque principal :** avec AT2, il n'y a pas forcément de saut du volume rompu. Dans ce cas, je détecterai l'amorçage autrement, par la chute de l'énergie élastique entre deux pas, et je le signalerai.
