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
| γ=0.001 | 147 | convergé | 9.11e-11 | 4.44e-10 | 798.521 |
| γ=0.01 | 147 | convergé | 9.15e-11 | 4.47e-10 | 798.521 |
| γ=0.1 | 147 | convergé | 9.74e-11 | 4.77e-10 | 798.521 |
| γ=0.5 | 147 | convergé | 9.92e-11 | 5.11e-10 | 798.521 |
| γ=1 | 151 | convergé | 9.74e-11 | 3.81e-10 | 798.521 |

Les opérateurs augmentés diffèrent bien de l’original (norme relative de perturbation de `K`: `5.75e-4`, `5.75e-3` et `2.88e-2` pour γ=0.01, 0.1, 0.5). Malgré cette différence, le conditionnement reste `798.521` à six chiffres pour tous les cas testés; les contrôles C-aware de l’identité de ligne passent (`row_operator_relative_error=0`, RHS à l’arrondi machine). Le rapport enrichi conserve les résidus transformé et original à chaque itération, le temps du préconditionnement + FGMRES, les versions, les options de threads et le SHA-256 de l’entrée.

### Répétabilité et diagnostic des résidus

Trois exécutions indépendantes du protocole avec `OPENBLAS_NUM_THREADS=1` et `OMP_NUM_THREADS=1` donnent exactement les mêmes nombres d’itérations pour chaque configuration : 147 pour la baseline et γ≤0.5, 151 pour γ=1. Les médianes observées du temps préconditionnement + FGMRES sont de 0.468 s (baseline), 0.530–0.534 s (γ≤0.5) et 0.539 s (γ=1). Ces temps proviennent d’un sandbox et ne sont pas une qualification de performance; ils excluent l’assemblage et les calculs SVD de conditionnement. Le résumé des répétitions n’est pas suivi dans l’arbre courant et peut être régénéré. Le [résumé des répétitions archivé](https://github.com/stevendaix/cfdx_dev/blob/fbe59ca7dc644caddc1589b456a90518916a7655/artifacts/ghia16/al_repeat_summary.json) conserve les mesures historiques.

Les historiques montrent que les résidus relatifs du système original et du système transformé restent très proches tout au long de FGMRES (par exemple, à l’itération 10 : 0.083053 baseline contre 0.083056 pour γ=0.01 et 0.086473 pour γ=1). Avec cette transformation et ce préconditionneur, l’augmentation n’améliore donc pas la trajectoire de convergence observée; pour γ=1 elle la ralentit légèrement en nombre d’itérations.

## Comparaison 4×4 → 16×16

Le balayage 4×4 documenté dans [`artifacts/ghia4/README.md`](../ghia4/README.md) montre 42 itérations baseline, 43–66 pour les cas convergés γ≤0.5, puis l’atteinte du plafond à γ=1 et 5. À 16×16, γ de 0.001 à 0.5 donne 147 itérations et γ=1 en donne 151. **Aucun gain par rapport à la baseline n’apparaît.** Les grands γ sont instables ou inefficaces dans cette configuration. Ces observations restent propres à ces captures, à ce préconditionneur de recherche et à l’implémentation dense; elles ne soutiennent aucune promotion en production.

## Reproduction

```sh
CFDX_CAPTURE_COUPLED_PREFIX=artifacts/ghia16/coupled \
  build-al/test_ghia_cavity --al-export-16
python3 scripts/export_coupled_capture_to_al_json.py \
  artifacts/ghia16/coupled --nx 16 --ny 16 --reynolds 100 \
  --gamma 0.001 0.01 0.1 0.5 1.0 -o artifacts/ghia16/al_input.json
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 scripts/prototype_augmented_lagrangian_coupling.py \
  artifacts/ghia16/al_input.json --max-unknowns 768 \
  --tolerance 1e-10 --max-iterations 200 --restart 30 \
  -o artifacts/ghia16/al_report.json
```

Le rapport conserve l’empreinte de l’entrée, l’environnement et les historiques de résidus. La version reste dense : une grille 32×32 produirait 3 072 inconnues vitesse et 1 024 pressions (4 096 au total). Le prototype actuel et son préconditionneur ne sont pas conçus pour cette taille; le passage à 32×32 est donc reporté jusqu’à l’implémentation creuse, afin d’éviter une campagne dense coûteuse et non représentative.

Les preuves générées supprimées du répertoire courant restent consultables dans le [commit source archivé](https://github.com/stevendaix/cfdx_dev/tree/fbe59ca7dc644caddc1589b456a90518916a7655/artifacts/ghia16). Les liens externes ci-dessus pointent vers ces données exactes, pas vers des résultats recalculés.
