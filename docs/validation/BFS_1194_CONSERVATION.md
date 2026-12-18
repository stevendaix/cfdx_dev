# BFS #1194 — conservation et convergence du cas réduit

17 décembre 2026 · Validation physique TH03 en attente.

## Reproduction locale

Construire en Release avec HDF5, tests activés et MPI désactivé.
Compiler les cibles `cfdx_production_solver` et `test_bfs_qualification`.
Utiliser un dossier de sortie neuf pour chaque campagne.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python scripts/run_cfdx_coupled_campaign.py --build build --only bfs \
  --out results/ab12 --iterations 12 \
  --bfs-variants simple simple_v18_jacobian simple_v19_full_flux
python scripts/run_cfdx_coupled_campaign.py --build build --only bfs \
  --out results/full --iterations 1500 --bfs-variants simple_v19_full_flux
```

Le retour non nul du premier appel est attendu sur cette révision. Conserver
les sorties de chaque variante. Le second appel doit vérifier les traces V18/V19,
le certificat V8, la conservation locale et globale et le test rapide.
Le fichier `coupled_matrix_campaign.json` distingue ces contrôles.
La campagne utilise le binaire C++ de 6a932cb7, inchangé par les correctifs Python.
Les mesures de temps de travaux concurrents sont exclues.

## Effet de la correction de flux

Sur 192 cellules et 798 faces, comparer V18 seul et V18 + V19.
La jacobienne creuse de pression est la même option dans les deux cas.
V19 applique la correction entière au flux de face et conserve la relaxation
de pression physique. La relaxation de quantité de mouvement reste à 0,7,
celle de pression à 0,3. Les paramètres SST et les seuils restent identiques.
Les flux internes interviennent avec des signes opposés chez les deux voisins.
Le défaut relatif local divise la valeur absolue du bilan signé par la somme
des valeurs absolues des flux de la cellule. Le seuil TH03 vaut 1e-4.

| Configuration | Pas | Défaut global | Pire défaut local | k | ω |
| --- | ---: | ---: | ---: | ---: | ---: |
| SIMPLE | 12 | 1,554e-3 | 2,427e-1 | 0,2088 | 0,3136 |
| SIMPLEC | 12 | 3,967e-2 | 4,151e-1 | 0,06175 | 0,1284 |
| SIMPLE V18 | 12 | 1,554e-3 | 2,427e-1 | 0,2088 | 0,3136 |
| SIMPLE V19 | 12 | 3,911e-15 | 6,138e-14 | 0,05976 | 0,09268 |
| SIMPLE V19 | 40 | 6,069e-15 | 1,274e-14 | 2,847e-4 | 3,887e-4 |
| SIMPLE V19 | 104 | 0 | 2,726e-15 | 1,422e-8 | 1,279e-8 |

À 40 pas, le résidu maximal actif de quantité de mouvement vaut encore 0,01024.
À 104 pas il atteint 9,374e-7, la continuité 4,574e-17 et les critères V8
sont simultanément satisfaits. La sortie du processus vaut zéro.

Le balayage réduit des douze sélections historiques couvre aussi BlockLocal,
LSC, BFBT, les Schur SIMPLE et SIMPLEC avec AMG, BlockLocal MGR et Braess–Sarazin.
Ces sept sélections atteignent 12 pas avec un maximum local proche de 1,084 %.
Les trois PCD (auto, PCD, AMG) échouent au premier système couplé après
2 000 itérations, au résidu relatif 5,982e-3. Aucun classement de rapidité
ni conclusion de convergence à grand budget pour ces sept sélections.

## Limites de transfert

Les archives GitHub 17017802646 et 17024154073 de 6a932cb7 montrent
192 cellules trop allongées sur le maillage natif et 3 067 déterminants
sous 0,001 sur le regradé. Vérifier les deux contrôles de maillage avant
toute qualification. Sur le regradé, à la première prédiction avant SST,
la continuité normalisée passe de 0,0398172 à 2,551e-13 avec V18 + V19.
Les essais à huit balayages SST ont atteint la limite locale de 100 s
sans état final certifié. Ce résultat intermédiaire ne permet aucune
conclusion sur le recollement, les profils expérimentaux ou le temps à solution.

Prochaine expérience sur le même champ initial : isoler le premier
système scalaire SST coûteux, capturer matrice, second membre et résidu vrai
avant et après le recours à GMRES. Comparer les termes de transport à état
identique avant de modifier le solveur. Garder V19 expérimental.

## Rejeu

Avec puis sans la trace V43, les deux calculs réduits rendent les quatre
fichiers ci-dessous identiques octet pour octet. Le résumé suivant provient
du calcul avec trace. Les empreintes servent à identifier ce rejeu local.

```json
{
  "case": "bfs_simple_v19_full_flux",
  "execution": "EXIT_ZERO",
  "exit_code": 0,
  "binary_sha256": "9659b8cc0009fec9eb14583df93c4ae831050ca593358192e0bc7aa1259bfc4f",
  "pressure_flux_runtime_trace": {
    "sparse_jacobian": true,
    "full_face_step": true,
    "verified": true
  },
  "bfs_mass_gate": {
    "passed": true,
    "limit": 0.0001,
    "global_relative": 0.0,
    "worst_relative": {
      "cell": 0,
      "net_kg_s": 1.4094628242311558e-18,
      "sum_abs_kg_s": 0.0005171041898082916,
      "relative": 2.7256844017328353e-15
    },
    "worst_absolute": {
      "cell": 36,
      "net_kg_s": -1.734723475976807e-18,
      "sum_abs_kg_s": 0.018564303397052433,
      "relative": 9.344403821003268e-17
    }
  },
  "bfs_v8_gate": {
    "format": "CFDX-BFS-SCHUR-EVIDENCE/v1",
    "requested_algorithm": "simple",
    "requested_schur": null,
    "requested_preconditioner": null,
    "case_sha256": "ef98cc1c7e1752fe31c49703d333a4faff279d3945e13953313513f4dc0a8792",
    "execution_proven": true,
    "nonlinear_v8_proven": true,
    "physical_validation": "NOT_EVALUATED_NO_EXPERIMENTAL_COMPARISON",
    "measured_reattachment_x_over_h": null,
    "cf_comparison": "NOT_EVALUATED",
    "mean_velocity_comparison": "NOT_EVALUATED",
    "reynolds_stress_comparison": "NOT_EVALUATED",
    "case_mesh_identity": {
      "topology_hash": "5a50d11449d57f20",
      "geometry_hash": "b3809776c3f13ef2",
      "n_cells": 192,
      "n_faces": 798
    },
    "last_recorded_iteration": 104,
    "actual_preconditioner": null,
    "actual_schur": null,
    "v8": {
      "evaluated": true,
      "algorithm": "simple",
      "schur": null,
      "momentum_global_relative": 5.415717861199643e-08,
      "momentum_max_active_component_relative": 9.373573294750023e-07,
      "momentum_component_relative": [
        1.7241744756760997e-08,
        9.373573294750023e-07,
        2.5820215613444412e-17
      ],
      "continuity": 4.5736314653412774e-17,
      "k": 1.4215868184091248e-08,
      "omega": 1.2793117729586204e-08,
      "eddy_viscosity_closure": 0,
      "merit": 9.373573294750023e-07,
      "sst": true,
      "sst_transport_committed": true,
      "bounded": true,
      "all_finite": true,
      "converged": true
    },
    "checks": [
      "case_sha256_mesh_and_numerics_verified",
      "execution_process_consistent",
      "convergence_history_converged"
    ],
    "defects": []
  },
  "last_v8": {
    "evaluated": true,
    "algorithm": "simple",
    "schur": null,
    "momentum_global_relative": 5.415717861199643e-08,
    "momentum_max_active_component_relative": 9.373573294750023e-07,
    "momentum_component_relative": [
      1.7241744756760997e-08,
      9.373573294750023e-07,
      2.5820215613444412e-17
    ],
    "continuity": 4.5736314653412774e-17,
    "k": 1.4215868184091248e-08,
    "omega": 1.2793117729586204e-08,
    "eddy_viscosity_closure": 0,
    "merit": 9.373573294750023e-07,
    "sst": true,
    "sst_transport_committed": true,
    "bounded": true,
    "all_finite": true,
    "converged": true
  },
  "iterations": 104,
  "physical_qualification": "NOT_QUALIFIED",
  "reproduced_sha256": {
    "convergence.json": "2a5176d5b94bbbb6c06594c009fe58f965431fda65de1f001bbdd1ffc4056bc0",
    "benchmark_observables/cell_fields.csv": "d75eaf9b319316584760ed89c96ce0d48e244d5f86ee58e4f3680f14e292439f",
    "benchmark_observables/face_fluxes.csv": "4a46693d211bb343b0158ea4a292934d09a449278f3a18892f465ac329a07f98",
    "restart.dat": "b53ee66c63233ffef509373e84923274ed8feb5478f4de33f3255612118a6637"
  }
}
```
