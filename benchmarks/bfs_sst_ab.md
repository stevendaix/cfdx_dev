# PR 1194 — coût du couplage SST sur marche réduite

Base ca1c7d6b. Le pilote reprend le cas local 26c221c (528 cellules,
Re_h 37500, entrée reconstruite à −4h, TVD, SIMPLE, αU 0,2 et αp 0,15).
La grille ne résout pas la sous-couche visqueuse. La référence à 6,26 h
ne sert à aucun réglage. Ce test n'exerce ni le cas natif à 20 540 cellules,
ni PCD, ni le redémarrage DAT.

## Deux plafonds différents

Dans sst_solver.h le calcul dynamique appelait solve_sst_transport avec
200 balayages possibles avant actualisation de F1/F2 et amortissement.
Le nouveau paramètre raw_settings sst_frozen_blending_sweeps autorise
1 à 200, avec 200 par défaut. Il ne modifie pas le solveur linéaire.
Sur une seule itération externe avec amortissement Picard 0,5, le cas 200
a expiré après 60 s pendant les tentatives de la première itération.
Les lots déjà écrits comptent au moins 12 288 assemblages scalaires et
46,90 s de résolution scalaire. Le cas 1 termine cette étape en 0,215 s
avec 69 assemblages. Le statut 4 est attendu pour une seule itération
sans convergence. Le statut 124 indique une limite de temps et les compteurs
correspondants sont incomplets. Aucun ratio de temps total contre 200
ne peut en être déduit.

Dans steady_incompressible_solver.h, sst_transport_loose_iterations règle
le budget provisoire après 20 itérations de démarrage. Mesures avec un
balayage à F1/F2 figés, budget général 10, certification automatique 20,
amortissement Picard 0,5, contrôles finaux inchangés à 1e-8.

| Budget provisoire | Temps mural | Itérations | Assemblages scalaires | Retours provisoires | xr/h |
|---:|---:|---:|---:|---:|---:|
| 20 | 179,046 s | 1143 | 126705 | 140 | 5,97567 |
| 2 | 133,983 s | 1123 | 55065 | 130 | 5,97567 |

Un essai par configuration en parallèle sur deux cœurs partagés.
Gain observé de 25,2 % en durée et 56,5 % en assemblages.
Les deux certifications finales réussissent. Avec 2, résidus k et ω
de 1,57e-10 et 9,31e-11, quantité de mouvement après SST 9,97e-9,
continuité 1,19e-11. L'égalité à la précision affichée du recollement
ne démontre pas l'identité des champs. Tester sur grille plus fine avant
de généraliser. Les retours provisoires méritent une étude séparée.

## Reproduction en série depuis la racine

    g++ -std=c++20 -O1 -Isrc benchmarks/bfs_sst_ab.cpp src/cfdx/core/mesh/boundary.cpp \
      src/cfdx/core/linalg/hypre_amg.cpp src/cfdx/runtime/gpu/gpu_kernels.cpp \
      src/cfdx/core/memory/memory_planner.cpp -o /tmp/bfs_ab
    python3 scripts/benchmark_bfs_sst_budget.py /tmp/bfs_ab

Les journaux et le CSV sont écrits dans build/bfs_budget. Un dépassement
du délai est signalé après les quatre essais. Pour isoler le coût des
balayages sans modifier les seuils, conserver les autres réglages fixes.

## Déclenchement de la certification

Essais antérieurs à la fusion de 58ddd03, sur le cas réduit à 528 cellules.
L'option sst_certification_use_post_momentum exige le contrôle V7.
Elle ajoute le résidu de quantité de mouvement réassemblé après SST aux
critères de déclenchement de la certification. Le seuil de déclenchement
reste 100 fois la tolérance relative. Les conditions finales sont conservées.
Pour reproduire la comparaison avec le pilote compilé, utiliser

    python3 scripts/benchmark_bfs_sst_budget.py /tmp/bfs_ab --certification

| Déclenchement | Retours provisoires | Assemblages scalaires | Itérations | Continuité | xr/h |
|---|---:|---:|---:|---:|---:|
| Initial | 130 | 55065 | 1123 | 1,19331e-11 | 5,97567 |
| Avec résidu après SST | 2 | 28599 | 1121 | 1,22771e-11 | 5,97567 |

Les durées de 325 et 194 secondes ont été mesurées sous des charges CPU
différentes. La réduction de 48,1 % des assemblages est plus représentative
que leur rapport de temps. La nouvelle option reste désactivée par défaut.

## Démarrage sur la grille reconstruite à six blocs

La base de la PR est désormais 58ddd03. La commande suivante utilise le
générateur Python du dépôt (NumPy et h5py) avec la résolution full.

    bash scripts/run_bfs_full_startup.sh /tmp/bfs_ab high

Le pilote traite 20 540 cellules sur une couche, à Re_h = 44,2 × 0,0127 /
1,56e-5 = 35 983,3. L'entrée uniforme est à −130 h et la sortie à 50 h.
Les parois sans glissement sont regroupées et les tronçons initiaux de
symétrie conservés. Les équations sont adimensionnées. Ce diagnostic TVD
n'utilise ni la chaîne OpenFOAM native ni le couple de cas SST expérimental
de la PR. Il ne valide pas le recollement de Driver–Seegmiller.

Le script limite le lancement à trois itérations externes par défaut.
Le code 4 indique un budget atteint sans convergence, 1 une exception et
124 une limite de temps. Les traces restent dans build/bfs_full_startup.
Les paramètres BFS_STEPS et BFS_TIMEOUT permettent de prolonger l'essai.

| Mode | Pression | Temps mural | Résultat |
|---|---|---:|---|
| normal | SIMPLE de base | 13,04 s | Échec à 1 |
| compensated | Assemblage compensé | 5,93 s | Échec à 1 |
| scaled | Échelle diagonale symétrique et 3 raffinements | 18,15 s | Échec à 1 |
| high | V18, V19 et pression haute/basse, plafond 3000 | 54,94 s | 3 étapes |
| combined | high et scaled | 104,09 s | 3 étapes |
| short | high, plafond de pression 250 | 28,55 s | 3 étapes |

Les durées incluent le chargement du maillage et excluent la compilation et
la génération Python. Un essai par mode sur CPU partagé. Le gain de 48,0 %
entre high et short concerne trois étapes, sans extrapolation au calcul total.
Le mode short réduit le plafond du solveur de pression et maintient 3000
pour la quantité de mouvement. Sur les deux premières étapes le résidu
algébrique relatif reste supérieur à 1e-10. Le raffinement haute/basse
ramène le résidu physique relatif aux faces à 8,03e-18 puis 7,52e-18.
La troisième étape atteint 6,42e-11 sans raffinement. Aucune tolérance
n'a été augmentée. Le contrôle aux faces reste obligatoire.

Reproduction du démarrage prolongé

    BFS_STEPS=10 bash scripts/run_bfs_full_startup.sh /tmp/bfs_ab short

Les 10 étapes ont terminé en 96,731 s avec 10 contrôles de pression aux
faces réussis. Continuité 2,77e-12, résidu relatif de quantité de mouvement
après SST 0,778 et variation relative de viscosité turbulente 0,564.
Le calcul est encore en démarrage. Il ne produit pas de recollement validé.

## Coût du démarrage sur 20 540 cellules

Les dix étapes précédentes occupaient 96,73 s, dont 55,91 s pour la
pression et 33,65 s pour SST. Les 10 premières étapes font partie du
démarrage, dont le budget SST était de 10 balayages sur 20 étapes externes.
Le budget provisoire de 2 n'intervenait donc pas encore.

La comparaison suivante utilise le même exécutable pour les quatre modes,
la même grille reconstruite et les mêmes contrôles finaux. La pression
utilise ILU0 et le contrôle haute/basse sur les faces, tolérance 1e-10,
avec un plafond de 250 itérations linéaires. La discrétisation TVD est
inchangée. Le mode fast active deux options expérimentales, accessibles
aussi par les réglages bruts v18_bicgstab_pressure (true, nécessite la
pression haute/basse) et sst_bootstrap_iterations (2, avec transport
provisoire autorisé). Le lanceur de la grille complète sélectionne désormais fast si le mode
est omis. Les autres cas du solveur gardent leurs propres réglages.
Le mode short reproduit la référence FGMRES à 10 mises à jour SST de ce
tableau. Le mode normal désactive aussi la pression haute/basse.

| Mode | Pression | Budget SST initial | Durée des 3 étapes |
|---|---|---:|---:|
| short | FGMRES | 10 | 26,466 s |
| light | FGMRES | 2 | 28,381 s |
| bicg | BiCGStab | 10 | 15,034 s |
| fast | BiCGStab | 2 | 9,559 s |

Un lancement par mode, séquentiellement, sur machine partagée. Le temps
inclut la lecture du maillage, hors compilation et génération. Le ratio
de 2,77 porte sur le démarrage. Changer le nombre de mises à jour décale
l'évolution de la viscosité turbulente et peut modifier le nombre de pas
jusqu'à convergence. Aucune comparaison directe avec OpenFOAM n'a été
réalisée. Le protocole natif du dépôt utilise un autre pilote.

La finalisation des matrices creuses répartit les entrées par ligne
avant de trier les colonnes. Les doublons sont additionnés dans l'ordre
d'insertion comme auparavant. Les quatre modes utilisent ce changement.

### Reproduction sur la même architecture

    g++ -std=c++20 -O3 -march=native -DNDEBUG -ffp-contract=off -Isrc \
      benchmarks/bfs_sst_ab.cpp src/cfdx/core/mesh/boundary.cpp \
      src/cfdx/core/linalg/hypre_amg.cpp src/cfdx/runtime/gpu/gpu_kernels.cpp \
      src/cfdx/core/memory/memory_planner.cpp -o /tmp/bfs_fast
    for mode in short light bicg fast; do
      bash scripts/run_bfs_full_startup.sh /tmp/bfs_fast "$mode"
    done
    BFS_OUT=build/bfs60 BFS_STEPS=60 BFS_TIMEOUT=300 \
      bash scripts/run_bfs_full_startup.sh /tmp/bfs_fast

Les 60 étapes du mode fast prennent 155,229 s au total, dont 85,36 s en
pression et 35,13 s en SST. Les 10 premières étapes cumulent 28,05 s de
temps interne, contre 96,54 s lors du précédent essai avec l'ancien
binaire. Les 60 contrôles de pression aux faces passent sans rejet.
La continuité atteint 5,30e-14. Le résidu relatif de quantité de mouvement
après SST reste à 0,627 et la variation relative de viscosité turbulente à
0,112. Le solveur sort avec le code 4. Il reste à démontrer la convergence
globale et à mesurer la durée nécessaire pour l'atteindre.

## Mode par défaut et optimisation du solveur linéaire

Depuis la racine, `bash scripts/run_bfs_full_startup.sh /tmp/bfs_fast`
choisit fast et conserve le budget de démarrage de trois étapes. Le mode
explicite normal reste disponible. Les autres applications CFDX ne changent
pas de choix de solveur.

BiCGStab ne prépare plus trois fois le même préconditionneur avant une
résolution. Il réutilise la norme du résidu de référence de la récurrence
jusqu'à son redémarrage et le tampon de produit matrice-vecteur pour
recalculer le résidu réel en FP64. ILU0 réutilise le vecteur de sortie
pour les substitutions triangulaires et les positions diagonales connues.

Comparaison avec 52e861b, deux processus en parallèle sur la même machine,
mêmes options de compilation et même maillage. La génération du maillage
et la compilation sont exclues des chronométrages.

| Mesure sur 60 étapes | Avant | Après |
|---|---:|---:|
| Durée murale (s) | 232,827 | 213,630 |
| Pression (s) | 121,649 | 95,764 |
| SST (s) | 55,876 | 59,315 |
| Préparations de préconditionneur, toutes équations | 717 | 519 |
| Contrôles de pression aux faces réussis | 60 | 60 |

Les 188 lignes comparées sont identiques à la précision des journaux
(pression haute/basse, fin du transport SST, quantité de mouvement après
SST, historiques externes et bilan final). Aucun des deux essais ne
converge en 60 étapes. Les durées de cette paire ne sont pas directement
comparables au temps isolé de 155,229 s mesuré précédemment.

En lançant séparément les deux binaires sur dix étapes, le temps passe
de 31,897 à 26,168 s (−18,0 %). Une seule répétition par binaire.
Les 132 tests C++ des quatre fichiers ciblés et le test Python du mode
par défaut passent. La qualification physique reste ouverte.

## Option de pression directe sur le maillage à 20 540 cellules

Le mode `fast` (BiCGStab) reste le défaut du lanceur. Le mode `direct`
requiert les en-têtes et la bibliothèque partagée UMFPACK de SuiteSparse
(par exemple `libsuitesparse-dev` sous Debian). La dépendance est facultative.
Vérifier les conditions de licence d’UMFPACK avant redistribution.

```bash
cmake -S . -B build/direct -DCMAKE_BUILD_TYPE=Release -DCFDX_WITH_UMFPACK=ON
cmake --build build/direct --target cfdx_bfs_sst_ab test_umfpack_pressure
for mode in direct fast; do
    status=0
    BFS_STEPS=60 BFS_TIMEOUT=400 bash scripts/run_bfs_full_startup.sh \
        build/direct/cfdx_bfs_sst_ab "$mode" || status=$?
    if [ "$status" != 0 ] && [ "$status" != 4 ]; then exit "$status"; fi
    tail -1 "build/bfs_full_startup/$mode/startup.log"
done
```

Le code 4 indique un calcul non convergé. Vérifier le nombre d’étapes
effectivement terminées et les contrôles de pression dans chaque journal.
Dans le solveur de production, `v18_umfpack_pressure` nécessite la chaîne
SIMPLE V18/V19 avec pression haute/basse et exclut `v18_bicgstab_pressure`.
Le contexte appartient au calcul en cours. Il réutilise l’analyse symbolique
si les indices CSR restent identiques et la factorisation numérique si les
coefficients restent eux aussi identiques. La correction est toujours
contrôlée avec le flux réel aux faces, y compris après raffinement.

### Mesures à réglages identiques

Deux exécutions successives sur CPU partagé, une par mode, même exécutable
GCC C++20 (`-O3 -march=native -ffp-contract=off -DNDEBUG`), même maillage
déjà exporté, entrée uniforme, Re_h ≈ 35 983, TVD, αU = 0,2, αp = 0,15.
Les durées excluent la compilation et la génération du maillage.

| Mesure sur 60 étapes | fast | direct |
|---|---:|---:|
| Durée murale (s) | 142,046 | 106,879 |
| Pression (s) | 69,184 | 22,240 |
| Dont résolution linéaire (s) | 63,286 | 15,443 |
| Transport SST (s) | 36,452 | 41,486 |
| Contrôles de pression aux faces à 10⁻¹⁰ | 60/60 | 60/60 |
| Continuité finale | 5,30 × 10⁻¹⁴ | 3,14 × 10⁻¹⁴ |
| Résidu de quantité de mouvement après SST | 0,626655 | 0,626655 |

Le gain observé est de 24,8 % en durée totale et de 67,9 % sur la pression.
La charge variable du CPU limite la précision de la comparaison. L’écart
absolu maximal entre les deux historiques de résidu de quantité de mouvement
après SST est de 1,17 × 10⁻¹⁰. Aucun calcul ne converge en 60 étapes.
Le résidu final de ω vaut encore 2,98. Cette comparaison ne mesure donc
ni le temps jusqu’à convergence ni la longueur de recollement.

Ces mesures précèdent la synchronisation avec 3f07d78 (base PR 58ddd03).
Un essai complémentaire avec `BFS_ALPHA_U=0.5 BFS_ALPHA_P=0.3` en mode
direct réduit les résidus de quantité de mouvement et de ω à 0,273 et 0,936
après 60 étapes. Les 60 contrôles de pression passent. La convergence
globale reste ouverte et les valeurs par défaut demeurent 0,2 et 0,15.

## Synchronisation avec la PR 1194 à 3f07d78

Le pilote C++17 applique la convention de signe du diagnostic TH-03.
Il vérifie au moins quatre abscisses distinctes en aval et exige une
transition du cisaillement négatif au positif après convergence. Une
valeur nulle isolée entre ces signes localise le recollement. Plusieurs
zéros consécutifs donnent seulement un intervalle et le code 5, sans
longueur unique. Un profil sans changement de signe donne aussi le code 5.
Le diagnostic demeure non qualifié pour la comparaison expérimentale.

Pour reproduire la variante de relaxation avec le même exécutable,
utiliser un répertoire distinct afin de conserver les journaux précédents.

```bash
BFS_OUT=build/bfs_full_startup/relax BFS_ALPHA_U=0.5 BFS_ALPHA_P=0.3 \
    BFS_STEPS=60 BFS_TIMEOUT=400 bash scripts/run_bfs_full_startup.sh \
    build/direct/cfdx_bfs_sst_ab direct
```

Après fusion, deux essais successifs de dix itérations sur le maillage
à 20 540 cellules ont donné 28,928 s avec `fast` et 15,448 s avec
`direct` (respectivement 15,692 et 3,475 s pour la pression). Chaque
essai passe les dix contrôles aux faces. L’écart maximal entre les deux
historiques de quantité de mouvement après SST est inférieur à 5 × 10⁻¹².
Le binaire chronométré correspond à 938ee34, avant les modifications
du diagnostic post-convergence et de la construction du maillage réduit.
Ces deux chemins sont inactifs dans les essais chronométrés.
Un démarrage C++17 sans UMFPACK a aussi été vérifié sur le pilote corrigé.

Les deux essais UMFPACK de 60 itérations après fusion ont tourné en parallèle.
Les 120 contrôles de pression passent. Pour chacun des réglages, les historiques
de quantité de mouvement, k, ω et variation relative de viscosité turbulente
sont identiques avant et après fusion à la précision des journaux.

| Moyenne des étapes 51 à 60 | αU = 0,2 et αp = 0,15 | αU = 0,5 et αp = 0,3 |
|---|---:|---:|
| Quantité de mouvement après SST | 0,710 | 0,323 |
| Résidu k | 1,383 × 10⁻⁴ | 5,238 × 10⁻⁵ |
| Résidu ω | 3,725 | 1,054 |
| Variation relative de viscosité turbulente | 0,114 | 0,098 |

Le résidu de k augmente encore en fin de fenêtre dans les deux essais.
Aucun ne converge et le recollement reste indéterminé. Les coefficients
augmentés restent expérimentaux.

## Entrée expérimentale et convergence du cas CMP32

La référence de recollement vaut **6,26 ± 0,10 h** pour le toit horizontal
(tableau 1). C’est une mesure expérimentale. Le profil d’entrée et les
paramètres du solveur sont déterminés indépendamment de cette longueur.

### Données

- Driver et Seegmiller (1985), *Features of a Reattaching Turbulent Shear
  Layer in Divergent Channel Flow*, AIAA Journal 23, 163–171.
- Driver, Seegmiller et Marvin (1987), *Time-Dependent Behavior of a
  Reattaching Shear Layer*, AIAA Journal 25, 914–919.
- [AGARD CMP32, données originales](https://torroja.dmt.upm.es/turbdata/agard/chapter8/CMP32/cmp32d01.dat)
  (SHA-256 `9166f0faf7f31ac88af890bfa137f20f8843f123eff94f5883ec8ff64e16a90e`).

Le lanceur accepte trois géométries ou entrées, avec les mêmes contrôles
de pression et de convergence finale.

| BFS_CASE | Re_h | Entrée |
|---|---:|---|
| full (défaut) | 35 983 | Tutoriel à six blocs, uniforme à −130 h |
| cmp32 | 37 500 | Profil symétrique ajusté aux deux épaisseurs intégrales à −4 h |
| cmp32-pitot | 37 500 | Profils distincts mesurés sur chaque paroi à −4 h |

Les variantes CMP32 utilisent le canal droit 8 h puis 9 h, une sortie à
20 h et une seule couche en envergure. Les valeurs par défaut de
`BFS_LEVEL=18` et `BFS_REFINE=2` donnent 18 468 cellules avec une première
épaisseur de 0,001 h aux parois horizontales. La variante symétrique ajuste
sur les faces le déplacement (2,7 mm) et la quantité de mouvement (1,9 mm)
pour une couche limite de 19 mm, selon TH-03.json.

La variante Pitot interpole linéairement les mesures adimensionnées U/Ue du
tableau 4a à Z=0, angle nul. La distance à chaque paroi est en mm. Les zéros
de remplissage et le doublon à 29,85 mm sont supprimés. On impose U=0 à la
paroi et on prolonge la dernière valeur U/Ue=1 jusqu’au centre. On normalise
les deux formes avec Ue/Uref=1, comme à la station laser R.ST0 numéro 1.
Les vitesses de bord dimensionnelles des deux relevés Pitot sont distinctes.
Le profil transverse est nul. Les entrées k et ω restent celles du tutoriel
adimensionné, avec k/Uref² = 0,00109/44,2² et νt/ν = 0,009. Elles ne sont
pas déduites des contraintes de Reynolds mesurées.

Sur les 17 mesures laser U/Ur à x/h = −4, réservées au contrôle, la racine
de l’erreur quadratique moyenne du profil continu passe de 0,02693
(ancienne loi en puissance du canal réduit) à 0,01035. Après interpolation
des vitesses des centres de faces du niveau 18 vers ces mêmes points,
l’erreur passe de 0,02695 à 0,00977. Ces valeurs caractérisent la condition
d’entrée. L’évaluation en aval exige encore une solution convergée,
l’examen du cisaillement, des pressions et des profils, et une étude de
sensibilité au maillage et à la position de sortie.

### Reproduction

```bash
BFS_CASE=cmp32-pitot BFS_LEVEL=8 BFS_ALPHA_U=0.5 BFS_ALPHA_P=0.3 \
    BFS_STEPS=60 BFS_TIMEOUT=450 BFS_OUT=build/pitot-reference \
    bash scripts/run_bfs_full_startup.sh build/direct/cfdx_bfs_sst_ab direct
BFS_CASE=cmp32-pitot BFS_LEVEL=8 BFS_ALPHA_U=0.5 BFS_ALPHA_P=0.3 \
    BFS_STEPS=60 BFS_TIMEOUT=450 BFS_OUT=build/pitot-essai \
    BFS_SST_INNER=1 BFS_PICARD=0.85 \
    bash scripts/run_bfs_full_startup.sh build/direct/cfdx_bfs_sst_ab direct
```

Le mode direct maintient deux itérations SST pendant les vingt premières
étapes. `BFS_SST_INNER` règle le budget provisoire suivant (défaut 2).
`BFS_PICARD` règle l’amortissement SST dès le début (défaut 0,5).
La certification finale reste obligatoire. Le code de sortie 4 signale
une absence de convergence, même si les contrôles de pression passent.

### Résultats de la campagne

À αU = 0,75 et αp = 0,3 sur 20 540 cellules, le résidu de quantité de
mouvement après SST remonte à 4,90 (une itération, Picard 0,95) et 2,30
(deux itérations, Picard 0,5) à l’étape 100. Les 200 contrôles de pression
passent. Cette relaxation de vitesse est écartée pour les essais suivants.

À αU = 0,5 et αp = 0,3 sur la même grille, les 60 étapes des deux variantes
passent les contrôles de pression. Moyennes sur les étapes 51 à 60
après ajustement simultané du budget provisoire et de Picard.

| Mesure | Deux itérations, Picard 0,5 | Une itération, Picard 0,85 |
|---|---:|---:|
| Quantité de mouvement après SST | 0,32312 | 0,32199 |
| Résidu k | 5,238 × 10⁻⁵ | 2,866 × 10⁻⁵ |
| Résidu ω | 1,054 | 0,713 |
| Variation relative de νt | 0,0978 | 0,0895 |
| Durée murale (s) | 165,34 | 186,34 |

Ces deux essais simultanés sur CPU partagé ne permettent pas de conclure
à une accélération sur 20 540 cellules. Le résidu de quantité de mouvement
évolue peu entre les deux variantes. Le profil Pitot et la reconstruction
intégrale ont également chacun terminé cinq étapes à Re_h = 37 500 sur
18 468 cellules. Aucune longueur de recollement n’est publiée à ce stade.

Sur le canal CMP32 à profil Pitot de 3 648 cellules, deux essais successifs
de 60 étapes donnent 17,042 s puis 14,354 s (−15,8 %). Le temps SST passe
de 6,808 à 4,437 s. Les 120 contrôles de pression passent. Sur les dix
dernières étapes, les résidus moyens de k et ω passent respectivement de
6,61 × 10⁻⁶ à 3,45 × 10⁻⁶ et de 0,0302 à 0,0178. Le résidu moyen de
quantité de mouvement reste à 0,190. Une seule paire de mesures est
disponible. Le gain concerne le coût des étapes, la convergence complète
reste à démontrer. Les réglages par défaut sont conservés.

## Stabilité au-delà de 60 itérations et diagnostic des profils en aval

Le lanceur accepte `BFS_LIMITER=tvd` (Minmod, défaut), `vanleer` ou
`vanalbada` pour la convection de la quantité de mouvement. Les trois
utilisent les reconstructions TVD du solveur. Les contrôles de convergence
et le modèle SST sont communs. Les options de mémoire de défaut et de
sécante TVD, incompatibles avec SST, restent désactivées.

Pour le cas `cmp32-pitot`, le lanceur demande un instantané des vitesses
aux centres des cellules en aval. Exemple pour le maillage de 3 648 cellules
à Re_h = 37 500, avec une seule itération SST provisoire après démarrage.

```bash
out=build/cmp32-minmod
status=0
BFS_CASE=cmp32-pitot BFS_LEVEL=8 BFS_ALPHA_U=0.5 BFS_ALPHA_P=0.3 \
    BFS_STEPS=400 BFS_TIMEOUT=550 BFS_OUT="$out" BFS_LIMITER=tvd \
    BFS_SST_INNER=1 BFS_PICARD=0.5 \
    bash scripts/run_bfs_full_startup.sh build/direct/cfdx_bfs_sst_ab direct || status=$?
if [ "$status" = 0 ] || [ "$status" = 4 ]; then
    python3 scripts/compare_bfs_cmp32.py "$out/profile.csv"
fi
```

Le code 4 reste un échec de convergence. Le diagnostic utilise les champs
au dernier état et conserve le statut du calcul. Il ne valide ni le modèle
ni le recollement. Utiliser des répertoires distincts pour les essais.

### Mesures indépendantes en aval

`benchmarks/cmp32_ldv.csv` reprend les colonnes Y/H, U/Ur et V/Ur du
fichier AGARD cité plus haut (Driver et Seegmiller 1985, Driver, Seegmiller
et Marvin 1987). Les quatre stations R.ST0, paroi parallèle, x/h = 1, 4,
6 et 10 correspondent aux essais 53, 48, 45 et 41. Chaque station fournit
28 points. Les 112 mesures sont réservées au diagnostic et n’interviennent
ni dans les conditions aux limites ni dans les tests de convergence.
Le script interpole les deux composantes sur le maillage cartésien par
interpolation bilinéaire sans extrapolation. Il calcule la racine de la
moyenne des carrés des écarts, pour chaque composante en unités de Uref.
La moyenne globale donne le même poids à chaque mesure. Les données laser
sont déjà normalisées par Ur. Aucun facteur de vitesse de bord local n’est
appliqué.

### Instabilité observée sur les essais prolongés

Avec αU = 0,5, une seule itération SST provisoire et deux au démarrage,
les essais présentent une forte remontée des résidus. Pour dater cette
remontée, on relève le premier dépassement de 0,25 de la variation relative
de νt et le premier retour au-dessus de 1 du résidu de quantité de mouvement
après l’étape 150. Ces repères descriptifs ne changent aucun seuil du solveur.

| Limiteur | αp | Picard | Variation de νt > 0,25 | Résidu > 1 après 150 |
|---|---:|---:|---:|---:|
| Minmod | 0,30 | 0,85 | 216 | 222 |
| Minmod | 0,60 | 0,85 | 225 | 231 |
| van Albada | 0,30 | 0,85 | 218 | 223 |
| van Leer | 0,30 | 0,85 | 221 | 226 |
| Minmod | 0,30 | 0,50 | 281 | 286 |

La hausse de variation de viscosité turbulente précède le pic dans chaque
essai. Cette chronologie motive l’examen du couplage SST et vitesse. Elle
ne suffit pas à établir une cause. Comparer les résidus à 60 étapes ne
permettait pas de détecter cette instabilité. Les deux premiers essais
ont terminé les 400 étapes du solveur avec convergence fausse. Leur
lanceur, modifié pendant le calcul, a échoué ensuite à l’enregistrement
du statut. Les journaux du solveur contiennent les historiques complets.

En réduisant conjointement αU à 0,25 et αp à 0,15 avec Minmod et Picard
0,50, les mêmes repères sont atteints aux étapes 284 et 285. Le résidu
moyen de ω sur les vingt dernières étapes atteint 57,09. Ce réglage est
écarté. Les 2 800 contrôles de pression aux faces des huit essais passent
à 10⁻¹⁰. Aucun essai ne converge. Les temps ne sont pas directement
comparables car plusieurs calculs ont partagé les processeurs.

### Erreur sur les 112 points laser en cours de calcul

Avec αU = 0,5 et αp = 0,3, pour les instantanés à l’étape 300, les erreurs
quadratiques moyennes exprimées en fraction de Uref sont les suivantes.

| Limiteur | Picard | RMSE de U | RMSE de V |
|---|---:|---:|---:|
| Minmod | 0,85 | 0,2482 | 0,3156 |
| van Albada | 0,85 | 0,3890 | 0,1442 |
| van Leer | 0,85 | 0,3094 | 0,2999 |
| Minmod | 0,50 | 0,1182 | 0,1390 |

À l’étape 400, Minmod et Picard 0,50 donnent 0,2045 et 0,1392.
La dégradation de U entre les deux instantanés exclut de choisir
l’étape 300 comme solution stationnaire. Les réglages par défaut restent
inchangés. La comparaison de la longueur de recollement demeure ouverte.
