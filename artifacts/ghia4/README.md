# Résultat exploratoire — cavité Ghia 4×4, Re=100

## Cas et capture

Le maillage hexaédrique structuré 4×4×1 est créé par `test_ghia_cavity.cpp`, avec couvercle supérieur à vitesse unité, parois fixes, viscosité cinématique `1/Re` et pression à gradient nul. Le chemin COUPLED réel a convergé en 26 itérations. Les résidus rapportés en fin de solveur sont `momentum_equation_residual=4.15895e-11` et `continuity_linf=6.22326e-11`; les critères du solveur sont inchangés. Ce test vérifie la convergence algébrique sur ce cas grossier, pas l’erreur de profil Ghia ni la précision physique.

La capture a été prise après la réduction de jauge, au point pré-Krylov. La matrice monolithique 64×64 est découpée par la convention vérifiée `[u_x(16), u_y(16), u_z(16), p(16)]` en `Auu` (48×48), `G` (48×16), `D` (16×48), `C` (16×16); `f,g` viennent du même RHS capturé. Le prototype expérimental utilise `H=G`, `W=I`, avec le choix d’échelle explicité dans les métadonnées de l’entrée JSON. Le solveur CFDX n’exécute pas cette transformation.

## Mesures FGMRES à droite

Tolérance relative `1e-10`, dimension dense 64, maximum 200 itérations, redémarrage 30. Les conditionnements 2 sont ceux des matrices complètes `K` et `K_gamma`; le résidu est recalculé sur le système d’origine.

| Configuration | Itérations | Statut | Résidu relatif du système original | Cond. 2 |
|---|---:|---|---:|---:|
| Baseline | 42 | convergé | 8.82e-11 | 324.95 |
| γ=0.01 | 43 | convergé | 7.16e-11 | 324.99 |
| γ=0.025 | 43 | convergé | 9.90e-11 | 325.05 |
| γ=0.05 | 44 | convergé | 9.76e-11 | 325.18 |
| γ=0.1 | 47 | convergé | 7.17e-11 | 325.46 |
| γ=0.5 | 66 | convergé | 8.46e-11 | 329.77 |
| γ=1 | 200 | plafond atteint | 3.14e-10 | 340.05 |
| γ=5 | 200 | plafond atteint | 2.65e-1 | 554.27 |

**Conclusion:** aucun gain d’itérations n’est observé dans cette première configuration; tous les cas convergés augmentent le nombre d’itérations, et les grands γ dégradent fortement convergence et conditionnement. Il s’agit d’un test de faisabilité d’export et de l’algorithme prototype, pas d’une qualification d’un modèle CFD ni d’une preuve d’amélioration.

## Reproduction

Depuis la racine du dépôt, après compilation :

```sh
CFDX_CAPTURE_COUPLED_PREFIX=artifacts/ghia4/coupled build-al/test_ghia_cavity --al-export
python3 scripts/export_coupled_capture_to_al_json.py artifacts/ghia4/coupled \
  --nx 4 --ny 4 --reynolds 100 \
  --gamma 0.01 0.025 0.05 0.1 0.5 1 5 \
  -o artifacts/ghia4/al_input_all_gamma.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/prototype_augmented_lagrangian_coupling.py \
  artifacts/ghia4/al_input_all_gamma.json --max-unknowns 64 \
  --tolerance 1e-10 --max-iterations 200 --restart 30 \
  -o artifacts/ghia4/al_report_all_gamma.json
```

Le prototype retourne le code 2 parce qu’au moins un γ atteint le plafond; le rapport JSON est toutefois écrit et conserve chaque résultat.

Le rapport inclut maintenant les historiques de résidus du système transformé et du système original, l’environnement numérique et le SHA-256 de l’entrée. Le chronométrage se limite au préconditionneur + FGMRES; l’essai 4×4 est trop petit pour tirer une conclusion de performance.
