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
