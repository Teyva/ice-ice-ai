# Fiche : ce que je recommande pour la suite (8 décembre 2026)

**Objectif du projet :** simuler le son d'un glaçon qui se fissure dans l'eau, puis optimiser sa forme (« inverse design »).
**Décision prise :** on repart en **2D** et on arrête le 3D pour l'instant.

---

## En une phrase

**D'abord vérifier et corriger notre calcul du son dans le code 2D actuel, puis comparer AT1 et AT2 (Prakash) dans ce même code. On ne passe aux éléments finis que si ces deux étapes montrent qu'il le faut.**

---

## 1. Où on en est

| Brique | État | Commentaire |
|---|---|---|
| Thermique (choc −18 °C / 20 °C) | ✅ validée | comparée à la solution exacte |
| Élasticité thermique | ✅ validée | dilatation libre, disque parabolique |
| Fissure (champ de phase AT1, force motrice hybride) | ⚠️ à revoir | elle ne conserve pas l'énergie : il manque 30 % (2D) à 46 % (3D) de l'énergie libérée |
| Ondes dans l'eau, mesure du flux | ✅ validées | flux identique à 0,2 % sur 3 cercles, vitesse du son à −2,5 % |
| Durée de la dynamique (100 à 150 µs) | ⚠️ à revoir | la glace vibre encore à la fin ; il reste peut-être jusqu'à 40 % du son à compter |
| Interface glace/eau, vitesse de fissure | ❓ jamais testées | — |

Les deux articles lus ne règlent pas ces points :
- **Prakash et al. (2021) :** bonne loi de fissure thermique (AT2), mais quasi-statique. Elle ne donne pas de son.
- **Berezovski (2017) :** même calcul d'ondes que nous, mais la fissure y est droite et sa vitesse est imposée. Ça ne convient pas pour un glaçon.

## 2. Ce que je recommande, dans l'ordre

### Étape 1 : vérifier et corriger le son (2D, différences finies), environ 3 h
Détail : `simulateur_glacon_2D/PLAN_VERIFICATION_SON.md`.

1. **V1 :** mesurer à chaque pas l'énergie qui disparaît.
2. **V1b :** refaire le calcul avec une force motrice **cohérente** avec la contrainte. C'est celle de Prakash, mais gardée en AT1.
3. **V2 :** prolonger la dynamique jusqu'à ce que le son cumulé atteigne un plateau, ou remettre l'amortissement de la glace (Q ≈ 300, déjà codé).
4. V3 à V6 : convergence du champ de phase, vitesse de la fissure (< 1800 m/s), interface glace/eau, et part « onde » / part « surpression lente ».

**Pourquoi d'abord :** c'est ce qui décide si nos valeurs de son sont justes. Tout le reste en dépend, y compris la comparaison avec Prakash.

### Étape 2 : comparer AT1 et AT2 (Prakash) dans le même code 2D, environ 2 h 30
Détail : `simulateur_glacon_2D/PLAN_AT2_PRAKASH.md`.

- On ajoute l'option `fissure = :prakash` : AT2, leur force motrice, et la fissure qui isole la chaleur ($k = g\,k_i$).
- 4 cas : A (nous), B (Prakash), C et D (les mélanges, pour savoir ce qui compte).
- On compare l'instant du craquement, le trajet, l'énergie de rupture et l'énergie du son.

**Pourquoi dans notre code :** on change une seule chose à la fois, sur exactement la même thermique, les mêmes ondes et la même mesure du son. Toute différence vient donc de la loi de fissure.

### Étape 3 : choisir le modèle de référence et refaire les résultats
- On garde la loi de fissure qui **ferme le bilan d'énergie** et donne un craquement net. Mon pronostic : AT1 avec une force motrice cohérente, ou AT2 si la résistance d'environ 1 MPa colle mieux à la vraie glace.
- On refait l'étude de paramètres et l'optimisation de forme 2D avec ce modèle. Je pense que le **classement** des formes tiendra, mais les **valeurs absolues** du son changeront.

### Étape 4 (seulement si nécessaire) : passer aux éléments finis
**Quand :**
- si on a besoin de formes **courbes précises** (bords lisses au lieu de marches d'escalier) ;
- ou de mailles plus fines près des fissures ;
- ou de reprendre le 3D avec des formes libres.

**Comment :** partir de **RACCOON** (sur MOOSE, libre). Le code de Liu et al. y couple déjà le fluide acoustique, l'élastodynamique et le champ de phase. Il suffirait d'y ajouter AT2, ou notre AT1, et notre thermique.
**Pas recommandé :** partir de Gridap et du code de Prakash. Il faudrait y ajouter nous-mêmes l'inertie, le fluide et les bords absorbants, ce qui fait beaucoup de travail pour refaire ce que notre code fait déjà.

## 3. Ce que je ne recommande pas

- **Remplacer notre modèle par celui de Prakash tel quel :** il n'a pas d'ondes, donc pas de son.
- **Prendre la fissure « pilotée » de Berezovski :** le trajet est imposé, alors que pour un glaçon on ne sait pas d'avance où ça casse.
- **Passer aux éléments finis tout de suite :** le problème principal (le bilan d'énergie) vient de la loi de fissure, pas de la méthode de discrétisation. Les éléments finis ne le régleraient pas.
- **Lire le son absolu actuel comme une vraie valeur :** tant que l'étape 1 n'est pas faite, seules les **comparaisons** entre cas sont fiables.

## 4. Calendrier proposé

| Étape | Durée | Ce que tu obtiens |
|---|---|---|
| 1. Vérification du son | ~3 h | les valeurs de son sont justes ou corrigées ; une fiche de résultats |
| 2. AT1 contre AT2 (Prakash) | ~2 h 30 | la réponse à « le modèle de l'article donne-t-il le son ? » |
| 3. Modèle de référence et nouveaux résultats | ~3 à 4 h de calcul | étude de paramètres et forme optimale, refaites |
| 4. Éléments finis (optionnel) | plusieurs jours | formes courbes précises, retour possible en 3D |

## 5. Les références à lire en priorité

1. **Bourdin, Marigo, Maurini, Sicsic**, *Morphogenesis and propagation of complex cracks induced by thermal shocks*, Phys. Rev. Lett. 112 (2014) 014301 : le champ de phase appliqué au choc thermique.
2. **Borden et al.**, *A phase-field description of dynamic brittle fracture*, CMAME 217-220 (2012) 77-95 : le champ de phase avec inertie.
3. **Ambati, Gerasimov, De Lorenzis**, *A review on phase-field models of brittle fracture and a new fast hybrid formulation*, Comput. Mech. 55 (2015) 383-405 : explique pourquoi notre force motrice « hybride » ne conserve pas l'énergie.
4. **Liu, Zhong, Lopez-Pamies, Dolbow**, *A model-based simulation framework for coupled acoustics, elastodynamics, and damage with application to nano-pulse lithotripsy* (Duke) : le couplage fluide/solide/champ de phase en éléments finis, et le code RACCOON.
5. **Prakash, Behera, Rahaman**, arXiv:2110.12284 (2021) : AT2 thermique, et un code Julia/Gridap.

Les volumes et les pages des références 1 à 3 sont donnés de mémoire : à vérifier avant de les citer. Les autres références par brique sont dans `simulateur_glacon_3D/FICHE_MODELE.md`.
