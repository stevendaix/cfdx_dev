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
