# Fiche : le modèle du simulateur de glaçon (3D, même physique que le 2D)

Glaçon à −18 °C plongé d'un coup dans de l'eau à 20 °C. La surface se réchauffe et se dilate, alors que le cœur reste froid : la peau est comprimée, l'intérieur et les coins sont mis en traction. Quand la traction est assez forte, une fissure part, court en quelques dizaines de µs et rayonne une onde de pression dans l'eau : c'est le craquement qu'on entend.

Le calcul enchaîne 5 étapes. Code : `src/Glacon3D.jl` (3D, GPU ou CPU) et `simulateur_glacon_2D/src/Glacon2D.jl` (2D).

```
thermique  ──►  équilibre élastique + champ de phase  ──►  amorçage ?  ──►  dynamique (ondes + fissure)  ──►  son
(lent, s)        (quasi-statique, pas de 0,02 s)           (saut de V)       (rapide, 100 µs, pas de ~22 ns)
     ▲                                                                                │
     └──────────────────── mode complet : on repart avec le glaçon fissuré ◄──────────┘
```

---

## 1. Thermique (dans la glace)

$$\rho_i c_i\,\frac{\partial T}{\partial t} = k_i\,\Delta T$$

Sur la surface du glaçon, échange convectif avec l'eau (condition de Robin), l'eau restant à $T_w$ :

$$-k_i\,\frac{\partial T}{\partial n} = h\,(T - T_w)$$

Fusion représentée de façon simple : $T \le 0\ °\mathrm{C}$ partout (la forme ne fond pas). Schéma explicite en différences finies.

La conduction n'est pas modifiée par les fissures, et la mécanique ne rétroagit pas sur la température (couplage à sens unique).

## 2. Thermo-élasticité avec endommagement

Déformation propre thermique :

$$\boldsymbol\varepsilon^{th} = \alpha\,(T - T_0)\,\mathbf I, \qquad \boldsymbol\varepsilon^{e} = \boldsymbol\varepsilon - \boldsymbol\varepsilon^{th}$$

Loi de comportement avec séparation volumique/déviatorique d'Amor : la fissure ne s'ouvre pas en compression, mais elle perd sa raideur en cisaillement.

$$\boldsymbol\sigma = \begin{cases} g(d)\,K\,\mathrm{tr}\,\boldsymbol\varepsilon^{e}\,\mathbf I + 2\,g(d)\,\mu\,\mathrm{dev}\,\boldsymbol\varepsilon^{e} & \text{si } \mathrm{tr}\,\boldsymbol\varepsilon^{e} \ge 0\\[4pt] K\,\mathrm{tr}\,\boldsymbol\varepsilon^{e}\,\mathbf I + 2\,g(d)\,\mu\,\mathrm{dev}\,\boldsymbol\varepsilon^{e} & \text{si } \mathrm{tr}\,\boldsymbol\varepsilon^{e} < 0\end{cases}$$

$$g(d) = (1-d)^2 + k_{res}, \qquad k_{res} = 10^{-6}$$

$d$ est l'endommagement : 0 pour la glace saine, 1 pour la glace rompue. Une maille est comptée comme fissure quand $d > 0{,}5$.

## 3. Rupture : champ de phase AT1 avec force motrice « hybride »

Énergie de fissuration (modèle AT1) :

$$E_{frac} = \int_\Omega \frac{3\,G_c}{8\,\ell}\left(d + \ell^2\,|\nabla d|^2\right)\mathrm dV$$

Équation du champ de phase, avec la contrainte $d_{n} \le d \le 1$ (irréversibilité) :

$$2\,(1-d)\,\mathcal H \;-\; \frac{3\,G_c}{8\,\ell} \;+\; \frac{3\,G_c\,\ell}{4}\,\Delta d \;=\; 0, \qquad \frac{\partial d}{\partial n} = 0 \text{ sur la surface}$$

Elle est résolue par Gauss-Seidel projeté (damier rouge/noir). Sur la grille :

$$d \leftarrow \mathrm{clamp}\!\left(\frac{2\mathcal H - a + c\,\Sigma_{voisins}\,d}{2\mathcal H + n_v\,c},\; d_{n},\; 1\right), \qquad a = \frac{3G_c}{8\ell},\quad c = \frac{3G_c\,\ell}{4\,\Delta x^2}$$

Le modèle AT1 a un **seuil élastique** : rien ne s'endommage tant que $\mathcal H < 3G_c/(16\ell)$. Cela donne une vraie résistance en traction :

$$\sigma_c = \sqrt{\frac{3\,E\,G_c}{8\,\ell}} \approx 1{,}8\ \mathrm{MPa}, \qquad G_c = \frac{K_{Ic}^2\,(1-\nu^2)}{E} \approx 0{,}96\ \mathrm{J/m^2}$$

**Force motrice hybride** (champ d'histoire, il ne fait que croître) :

$$\mathcal H(t) = \max_{\tau \le t} \psi^+(\tau), \qquad \psi^+ = \begin{cases}\tfrac12 K\,(\mathrm{tr}\,\boldsymbol\varepsilon^{e})^2 + \mu\,\mathrm{dev}\,\boldsymbol\varepsilon^{e} : \mathrm{dev}\,\boldsymbol\varepsilon^{e} & \text{si } \mathrm{tr}\,\boldsymbol\varepsilon^{e} > 0 \text{ et } \sigma_1 \ge 0{,}5\,\sigma_c\\ 0 & \text{sinon}\end{cases}$$

$\sigma_1$ est la plus grande contrainte principale 3D, celle de la glace saine. Ce « verrou » à $0{,}5\,\sigma_c$ garde des fissures nettes et empêche la peau chaude, comprimée, de s'endommager.

## 4. Phase quasi-statique, puis détection de l'amorçage

Tous les $\Delta t_{th} = 0{,}02$ s de thermique :

1. On calcule l'équilibre $\nabla\cdot\boldsymbol\sigma = 0$ sur une boîte autour du glaçon, avec une surface libre : la pression de l'eau est négligée à ce stade. La méthode est une relaxation dynamique amortie, jusqu'à ce que la déformation change de moins de $10^{-6}$ en relatif.
2. On alterne la mise à jour de $\mathcal H$, 300 balayages du champ de phase et un nouvel équilibre, jusqu'à 8 fois.
3. **Amorçage instable** quand le volume rompu $V$ (cellules où $d > 0{,}5$) fait un saut : $\Delta V > 2\ \mathrm{mm^3}$ et $\Delta V > 3 \times$ le $\Delta V$ du pas précédent. Une croissance lente et régulière reste quasi-statique.

## 5. Phase dynamique : ondes et propagation de la fissure

On part de l'état précontraint du pas d'avant l'amorçage. L'élastodynamique est résolue sur tout le domaine, glace et eau, en formulation vitesse-déformation sur grille décalée (schéma de Virieux) :

$$\rho\,\frac{\partial \mathbf v}{\partial t} = \nabla\cdot\boldsymbol\sigma, \qquad \frac{\partial \boldsymbol\varepsilon}{\partial t} = \tfrac12\left(\nabla\mathbf v + \nabla\mathbf v^{T}\right), \qquad \boldsymbol\sigma = \boldsymbol\sigma(\boldsymbol\varepsilon, T, d)$$

- **Eau :** fluide acoustique, avec $\mu = 0$ et $K = \rho_w c_w^2$. La pression acoustique vaut $p' = -\tfrac13\left(\mathrm{tr}\,\boldsymbol\sigma - \mathrm{tr}\,\boldsymbol\sigma_0\right)$.
- **Interface glace-eau :** traitée dans le même schéma. Les moyennes harmoniques de $\mu$ y donnent un glissement libre avec continuité de la vitesse normale.
- **Bords du domaine :** couche absorbante de Cerjan (30 mailles), pour simuler une eau infinie.
- **Pas de temps :** $\Delta t = 0{,}6\,\Delta x/(c_p\sqrt3)$, soit environ 22 ns à $\Delta x = 0{,}25$ mm. On simule 100 µs, sans amortissement.
- **Fissure :** à chaque pas de temps, on met à jour $\mathcal H$ et on fait 2 balayages du champ de phase. La direction, la vitesse, l'arrêt et les branchements de la fissure ne sont pas imposés : ils sortent du calcul.

## 6. Son rayonné

L'énergie acoustique est calculée par le flux exact à travers une sphère de micros (points de Fibonacci), de rayon $R = L\sqrt3/2 + 5$ mm :

$$E_{son} = \int_0^{t_{dyn}} \oint_{S_R} p'\,(\mathbf v\cdot\mathbf n)\,\mathrm dA\,\mathrm dt \qquad \left(\text{contrôle : } \oint\!\!\int \frac{p'^2}{\rho_w c_w}\right)$$

Bilan d'énergie de l'événement : l'énergie élastique libérée se répartit en énergie de rupture ($E_{frac}$, d'où l'aire $=E_{frac}/G_c$), en son rayonné, et en énergie qui reste dans la glace et dans l'eau.

En mode `complet`, la thermique reprend ensuite avec le glaçon fissuré, et on enchaîne les événements jusqu'à `t_max`.

## Paramètres (cube de 2 cm, valeurs par défaut)

| Symbole | Valeur | Rôle |
|---|---|---|
| $\rho_i, E, \nu$ | 917 kg/m³, 9,3 GPa, 0,33 | glace |
| $\alpha$ | 5,1·10⁻⁵ K⁻¹ | dilatation thermique |
| $k_i, c_i$ | 2,2 W/m/K, 2050 J/kg/K | conduction, chaleur massique |
| $K_{Ic}$ | 0,1 MPa·√m | ténacité, d'où $G_c$ = 0,96 J/m² |
| $\ell$ | 1 mm | longueur interne, d'où $\sigma_c$ ≈ 1,8 MPa |
| `gate_frac` | 0,5 | verrou de la force motrice ($\sigma_1 \ge 0{,}5\,\sigma_c$) |
| $\rho_w, c_w$ | 1000 kg/m³, 1480 m/s | eau |
| $T_0, T_w, h$ | −18 °C, 20 °C, 800 W/m²/K | choc thermique |
| $\Delta x$ | 0,25 mm (grille 262³) | maillage |

**Défauts au cœur** (`Defauts3D.jl`) : 30 petites fissures en disque, de rayon 0,5 à 2 mm et d'orientation aléatoire, plus 4 bulles. Elles sont placées surtout au centre et initialisées avec $d = 1$.

**Différences en 2D** : la fissure traverse toute l'épaisseur. Il y a une option d'amortissement de Kelvin-Voigt (Q à 50 kHz) et une scène « verre d'eau » avec le verre et l'air.

---

## Comparaison avec Prakash, Behera & Rahaman (arXiv:2110.12284, 2021)

*« A phase-field model for thermo-mechanical fracture with an open-source implementation of it using Gridap in Julia »*

**Réponse courte : même famille de modèle, mais la propagation des fissures n'est pas la même.** Les deux sont des modèles de rupture fragile par champ de phase en thermo-élasticité, mais quatre points importants diffèrent.

### Points communs
- Fissure diffuse décrite par un champ scalaire, avec une longueur interne $\ell$. Critère de Griffith ($G_c$).
- Déformation thermique $\alpha(T-T_0)\mathbf I$, élasticité linéaire isotrope en petites déformations.
- Séparation volumique/déviatorique : pas de dégradation de la raideur en compression volumique.
- Irréversibilité par un champ d'histoire $\mathcal H = \max_\tau \psi^+$.
- Résolution alternée (« staggered ») : mécanique, puis champ de phase.
- Écrit en Julia.

### Différences

| | Article (Prakash et al.) | Notre simulateur |
|---|---|---|
| **Énergie de fissure** | **AT2** : $G_c\left(\frac{(1-s)^2}{2\ell} + \frac{\ell}{2}|\nabla s|^2\right)$, avec $s=1$ intact | **AT1** : $\frac{3G_c}{8\ell}\left(d + \ell^2|\nabla d|^2\right)$, avec $d=0$ intact |
| **Seuil** | aucun : l'endommagement commence dès qu'il y a de l'énergie de traction | seuil élastique : rien avant $\sigma_c = \sqrt{3EG_c/8\ell}$ ≈ 1,8 MPa |
| **Force motrice** | $\psi^+$ complet si $p \ge 0$ ; si $p<0$, seulement la part déviatorique (le cisaillement fait toujours avancer la fissure) | « hybride » : $\psi^+$ seulement si $\mathrm{tr}\,\varepsilon^e > 0$ **et** $\sigma_1 \ge 0{,}5\,\sigma_c$, et zéro en compression |
| **Irréversibilité** | seulement par $\mathcal H$ | $\mathcal H$ **et** la contrainte $d_n \le d \le 1$ (Gauss-Seidel projeté) |
| **Mécanique** | **quasi-statique** ($\nabla\cdot\sigma=0$, temps fictif piloté par le chargement) | quasi-statique avant l'amorçage, puis **élastodynamique** ($\rho\,\dot{\mathbf v} = \nabla\cdot\sigma$) pendant la propagation : la vitesse de la fissure et les ondes émises sortent du calcul |
| **Couplage thermique** | **fort** : $T$ et $\mathbf u$ résolus ensemble ; conduction dégradée par la fissure, $k = g(s)\,k_0$ ; terme de dissipation possible dans l'équation de la chaleur | **à sens unique** : $T \to$ mécanique ; $k$ ne dépend pas de $d$ ; échange de Robin avec l'eau et plafond à 0 °C |
| **Fluide** | aucun | eau acoustique couplée : c'est elle qui transporte le son |
| **Numérique** | éléments finis (triangles CST, 2D en déformations planes), Gridap, solveurs linéaires directs | différences finies 3D sur grille régulière, schéma de Virieux, relaxation dynamique pour la statique, GPU (CUDA) |
| **Raideur résiduelle** | $\eta = 10^{-8}$ | $k_{res} = 10^{-6}$ |

### Ce que ces différences changent concrètement
1. **Instant d'amorçage.** Avec AT2, sans seuil, la glace s'endommagerait de façon diffuse dès les premières contraintes thermiques, et il n'y aurait pas d'« instant de craquement » net. Le seuil AT1, plus le verrou à $0{,}5\,\sigma_c$, donnent un amorçage brutal à un instant précis (0,46 s et 0,56 s pour le cube de 2 cm). C'est ce qu'il faut pour un son.
2. **Son.** L'article est quasi-statique : il prédit le trajet et la longueur de la fissure, mais pas sa vitesse ni l'énergie rayonnée. Notre phase dynamique est indispensable pour obtenir des ondes et une énergie acoustique.
3. **Trajet de la fissure.** Avec la force motrice de l'article, la peau chaude, comprimée mais cisaillée, pourrait s'endommager. Notre verrou l'interdit. Les trajets peuvent donc différer près de la surface.
4. **Ce que l'article a et pas nous :** l'effet isolant de la fissure sur la chaleur ($k = g\,k_0$) et le couplage thermique fort. Pour un craquement qui dure environ 50 µs, cela ne joue presque pas. Mais en mode `complet`, où la thermique reprend sur plusieurs secondes après la fissure, ce serait une amélioration possible et facile à ajouter : remplacer $k_i$ par $g(d)\,k_i$ dans `k_thermal!`.

En résumé : on pourrait reprendre la formulation de l'article, en AT2, pour un calcul thermo-mécanique quasi-statique. Mais pour un son de fissuration, il faut un seuil (AT1 ou équivalent) et l'inertie, ce que l'article n'a pas.

---

## Comparaison avec Berezovski & Berezovski (Struct. Control Health Monit. 2017, e1996)

*« Numerical simulation of acoustic emission during crack growth in 3-point bending test »*

**Réponse courte : même objectif et même partie « ondes », mais la fissure est traitée de façon très différente.** Les deux calculent le son, ou émission acoustique, d'une fissure qui avance, en résolvant l'élastodynamique. Dans l'article, la fissure est une ligne droite imposée qui avance d'une maille quand une loi cinétique le décide. Chez nous, la fissure est un champ de phase qui choisit seul son trajet.

### Points communs
- Les **mêmes équations d'ondes**, en formulation vitesse-contrainte du premier ordre : $\rho\,\partial_t v_i = \partial_j\sigma_{ij}$, $\partial_t\sigma_{ij} = \lambda\,\partial_k v_k\,\delta_{ij} + \mu(\partial_j v_i + \partial_i v_j)$. Nous écrivons la même chose en vitesse-déformation.
- Le **critère de Griffith**, avec la même relation $G = K_I^2(1-\nu^2)/E$. C'est exactement comme ça que nous calculons $G_c$ à partir de $K_{Ic}$.
- Le **son est l'onde rayonnée** par la pointe qui avance. Il se mesure avec des « capteurs » numériques : contrainte normale au bord dans l'article, flux $p\,v$ sur une sphère dans l'eau chez nous.
- La fissure peut **avancer par à-coups** : dans l'article, la relaxation fait retomber $J$ sous $J_c$, puis la fissure repart.

### Différences

| | Berezovski & Berezovski | Notre simulateur |
|---|---|---|
| **Représentation de la fissure** | discrète, ligne droite imposée (mode I, banc 3 points) | diffuse, champ de phase AT1 ; le trajet n'est pas imposé (coins, branchements) |
| **Quand ça casse** | $J \ge J_c$, avec $J$ calculé par intégrale de domaine autour de la pointe | seuil $\sigma_c$ du champ de phase, plus la force motrice hybride ; pas de pointe à repérer |
| **Vitesse de la fissure** | **imposée par une loi cinétique** : $V_C^2/V_T^2 = 1-(1+M\,J^2/J_c)^{-1}$, avec $V_T$ limite et $M = 0{,}375$ ajusté | **émerge** de l'équilibre énergie élastique / énergie de rupture et de l'inertie ; aucune loi de vitesse |
| **Avancée** | une maille d'un coup, quand le déplacement virtuel cumulé dépasse $\Delta x$ | continue : $d$ croît à chaque pas (2 balayages du champ de phase) |
| **Chargement** | mécanique : vitesse de traverse imposée | thermique : choc glace −18 °C / eau 20 °C |
| **Milieu** | une seule poutre 2D en déformations planes (aérogel de silice, $c_p$ = 80 m/s) | glace et eau en 3D, avec l'interface et une couche absorbante |
| **Schéma** | volumes finis de LeVeque (« wave-propagation »), conservatif, Courant = 1 | différences finies de Virieux sur grille décalée, Courant = 0,6/√3 |
| **Sortie** | forme d'onde au bord, comparée qualitativement aux mesures | énergie acoustique en joules, signaux de micros, champs 3D |

### Ce que ces différences changent concrètement
1. **Dans l'article, la vitesse de la fissure est un paramètre** ($V_T$, $M$). L'amplitude et le spectre du son en dépendent directement. Chez nous, la vitesse sort du calcul. Le défaut, c'est qu'elle dépend un peu de $\ell$ et du maillage.
2. **Dans l'article, le trajet est connu d'avance** (droit, au milieu). Pour un glaçon, on ne sait pas où ça casse : ce sont les coins en 3D, avec plusieurs fissures. Il faut donc un modèle qui choisit le trajet, comme le champ de phase.
3. **L'énergie dissipée est seulement estimée dans l'article**, à cause du suivi de pointe maille par maille, ce que les auteurs reconnaissent. Chez nous, elle se calcule directement : $E_{frac} = \int \frac{3G_c}{8\ell}(d+\ell^2|\nabla d|^2)$. Le bilan élastique = rupture + son + reste est fermé.
4. **Ce qu'on pourrait leur emprunter :** calculer l'intégrale $J$ dynamique autour de nos pointes de fissure, pour vérifier que $J \approx G_c$ pendant la propagation. Ce serait un bon test de cohérence. On pourrait aussi tracer la forme d'onde d'un capteur, comme leur figure 12. Nos micros enregistrent déjà $p(t)$ : c'est `son.jl` en 2D.

En résumé, l'article de Berezovski est plus proche de notre **phase dynamique** que celui de Prakash : mêmes équations d'ondes, même idée du son vu comme les ondes émises par la pointe. Mais leur fissure est « pilotée » (trajet et vitesse imposés), alors que la nôtre est « libre » (champ de phase et inertie).
---

## Références : d'où vient chaque brique du modèle

Le code n'a pas été écrit en suivant un article précis : c'est un assemblage de méthodes classiques. Les deux articles comparés plus haut (Prakash et al., Berezovski) n'en font pas partie. Voici les références de base de chaque brique. Les volumes et les pages sont donnés de mémoire : à vérifier avant de les citer dans un rapport.

**Rupture par champ de phase (formulation variationnelle)**
- G. A. Francfort, J.-J. Marigo, *Revisiting brittle fracture as an energy minimization problem*, J. Mech. Phys. Solids 46 (1998) 1319-1342. Le principe : la fissure minimise énergie élastique + $G_c \times$ aire.
- B. Bourdin, G. A. Francfort, J.-J. Marigo, *Numerical experiments in revisited brittle fracture*, J. Mech. Phys. Solids 48 (2000) 797-826. La fissure diffuse avec une longueur $\ell$, et la minimisation alternée.
- K. Pham, H. Amor, J.-J. Marigo, C. Maurini, *Gradient damage models and their use to approximate brittle fracture*, Int. J. Damage Mech. 20 (2011) 618-652. **Le modèle AT1**, son seuil élastique et $\sigma_c = \sqrt{3EG_c/8\ell}$.
- H. Amor, J.-J. Marigo, C. Maurini, *Regularized formulation of the variational brittle fracture with unilateral contact: numerical experiments*, J. Mech. Phys. Solids 57 (2009) 1209-1229. **La séparation volumique/déviatorique** (pas de rupture en compression).
- C. Miehe, M. Hofacker, F. Welschinger, *A phase field model for rate-independent crack propagation: robust algorithmic implementation based on operator splits*, Comput. Methods Appl. Mech. Eng. 199 (2010) 2765-2778. **Le champ d'histoire** $\mathcal H = \max \psi^+$.
- M. Ambati, T. Gerasimov, L. De Lorenzis, *A review on phase-field models of brittle fracture and a new fast hybrid formulation*, Comput. Mech. 55 (2015) 383-405. **La formulation « hybride »** : contrainte non séparée, force motrice limitée à la traction. Notre verrou $\sigma_1 \ge 0{,}5\,\sigma_c$ est un ajout maison.

**Choc thermique (le plus proche de notre problème)**
- B. Bourdin, J.-J. Marigo, C. Maurini, P. Sicsic, *Morphogenesis and propagation of complex cracks induced by thermal shocks*, Phys. Rev. Lett. 112 (2014) 014301. Le champ de phase sur un choc thermique, avec des fissures en réseau qui émergent seules.
- P. Sicsic, J.-J. Marigo, C. Maurini, *Initiation of a periodic array of cracks in the thermal shock problem: a gradient damage modeling*, J. Mech. Phys. Solids 63 (2014) 256-284.

**Rupture dynamique par champ de phase**
- B. Bourdin, C. J. Larsen, C. L. Richardson, *A time-discrete model for dynamic fracture based on crack regularization*, Int. J. Fract. 168 (2011) 133-143.
- M. J. Borden, C. V. Verhoosel, M. A. Scott, T. J. R. Hughes, C. M. Landis, *A phase-field description of dynamic brittle fracture*, Comput. Methods Appl. Mech. Eng. 217-220 (2012) 77-95. Champ de phase et inertie : la vitesse et les branchements de la fissure émergent.

**Ondes : schéma numérique**
- J. Virieux, *P-SV wave propagation in heterogeneous media: velocity-stress finite-difference method*, Geophysics 51 (1986) 889-901. **La grille décalée.**
- C. Cerjan, D. Kosloff, R. Kosloff, M. Reshef, *A nonreflecting boundary condition for discrete acoustic and elastic wave equations*, Geophysics 50 (1985) 705-708. **La couche absorbante.**
- P. Moczo, J. Kristek, V. Vavryčuk, R. J. Archuleta, L. Halada, *3D heterogeneous staggered-grid finite-difference modeling of seismic motion with volume harmonic and arithmetic averaging of elastic moduli and densities*, Bull. Seismol. Soc. Am. 92 (2002) 3042-3066. **Les moyennes harmoniques** aux interfaces, ici glace/eau.
- Á. González, *Measurement of areas on a sphere using Fibonacci and latitude-longitude lattices*, Math. Geosci. 42 (2010) 49-64. La sphère de micros.

**Propriétés de la glace**
- V. F. Petrenko, R. W. Whitworth, *Physics of Ice*, Oxford University Press (1999). $E$, $\nu$, $\alpha$, $k$, $c$.
- E. M. Schulson, P. Duval, *Creep and Fracture of Ice*, Cambridge University Press (2009). Ténacité $K_{Ic} \approx 0{,}1$ MPa·√m et résistance en traction.
- J. H. Currier, E. M. Schulson, *The tensile strength of ice as a function of grain size*, Acta Metall. 30 (1982) 1511-1514. Résistance de 0,8 à 1,25 MPa, utilisée pour la recalibration 2D.