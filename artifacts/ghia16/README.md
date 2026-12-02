# Résultat exploratoire — cavité Ghia 16×16, Re=100

## Résolution CFDX et capture

Le mode dédié `--al-export-16` exécute le solveur COUPLED réel sur la cavité entraînée Re=100, grille 16×16×1, mêmes conditions aux limites, Reynolds, tolérances et critères physiques que le cas 4×4. Il ne modifie pas le solveur de production et échoue si le préfixe de capture manque.

La simulation a convergé en **21 itérations**. Résidu quantité de mouvement `2.83918e-11`, continuité `4.48963e-11`; le résidu linéaire vrai était environ `9.78e-11` pour la cible `1e-10`. Les seuils n’ont pas été relâchés. Cette vérification confirme la convergence du solveur pour ce cas; elle ne constitue pas une étude d’erreur de discrétisation ou de précision Ghia.

La matrice capturée après jauge contient **1 024 inconnues** : 768 vitesse et 256 pression, ordre `[u_x(256), u_y(256), u_z(256), p(256)]`. L’entrée du prototype retient `H=G`, `W=I`, et le RHS capturé. Pour rester dans les limites de la version dense, le prototype a été autorisé à `--max-unknowns 768`.

## Résultats prototype

Paramètres communs : FGMRES à droite, tolérance relative `1e-10`, redémarrage 30, plafond 200 itérations. Le résidu indiqué ci-dessous est recalculé dans le système monolithique CFDX original après chaque solve. Les conditionnements 2 sont calculés par SVD dense sur la matrice transformée.

| Configuration | Itérations | Statut | Résidu relatif original | Différence relative à la référence directe | Cond. 2 |
|---|---:|---|---:|---:|---:|
| Baseline | 147 | convergé | 9.10e-11 | 4.44e-10 | 798.521 |
| γ=0.01 | 147 | convergé | 9.15e-11 | 4.47e-10 | 798.521 |
| γ=0.1 | 147 | convergé | 9.74e-11 | 4.77e-10 | 798.521 |
| γ=0.5 | 147 | convergé | 9.92e-11 | 5.11e-10 | 798.521 |

Les opérateurs augmentés diffèrent bien de l’original (norme relative de perturbation de `K`: `5.75e-4`, `5.75e-3` et `2.88e-2` pour γ=0.01, 0.1, 0.5). Malgré cette différence, le conditionnement est inchangé à la précision imprimée pour ces essais; les contrôles C-aware de l’identité de ligne passent (`row_operator_relative_error=0`, RHS à `5.9e-17`).

## Comparaison 4×4 → 16×16

Sur le système 4×4 de l’expérience précédente, baseline : 42 itérations; γ=0.01 : 43; γ=0.1 : 47; γ=0.5 : 66. À 16×16, les quatre configurations terminent en 147 itérations. On observe donc un effet dépendant de la taille : la détérioration en nombre d’itérations constatée à 4×4 disparaît pour ces gammas à 16×16, mais **aucun gain par rapport à la baseline n’apparaît**. Ce constat est limité à ce cas, ce choix d’échelle de γ, ce préconditionneur de recherche et cette implémentation dense; il ne soutient aucune promotion en production.

## Reproduction

```sh
CFDX_CAPTURE_COUPLED_PREFIX=artifacts/ghia16/coupled \
  build-al/test_ghia_cavity --al-export-16
python3 scripts/export_coupled_capture_to_al_json.py \
  artifacts/ghia16/coupled --nx 16 --ny 16 --reynolds 100 \
  --gamma 0.01 0.1 0.5 -o artifacts/ghia16/al_input.json
python3 scripts/prototype_augmented_lagrangian_coupling.py \
  artifacts/ghia16/al_input.json --max-unknowns 768 \
  --tolerance 1e-10 --max-iterations 200 --restart 30 \
  -o artifacts/ghia16/al_report.json
```
