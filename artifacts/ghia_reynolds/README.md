# Étude FGMRES et préconditionneurs — cavité entraînée CFDX, 16×16

## Résumé exécutif

Cette étude compare quatre **préconditionneurs expérimentaux du prototype dense post-capture** sur les systèmes blocs COUPLED exportés par CFDX à Re=100, 400 et 1000. À chaque Reynolds, le même système capturé est résolu avec le FGMRES baseline et avec la transformation de ligne augmented-Lagrangian `γ=0,1`. La tolérance FGMRES est fixée à `1e-10`, le redémarrage à 30 et le plafond à 200 itérations; ces critères n’ont pas été relâchés.

Résultats centraux :

- Re=100 : `block-lower` converge en 103 itérations, contre 147 pour `block-jacobi`; identité et Jacobi vitesse seul ne convergent pas dans 200 itérations.
- Re=400 : `block-lower` est la seule variante qui atteint la tolérance, en 160 itérations au baseline et 161 avec augmentation. `block-jacobi` s’arrête au plafond avec un résidu original relatif de `4,30e-10` au baseline.
- Re=1000 : aucune variante n’atteint la tolérance en 200 itérations. `block-lower` est néanmoins le meilleur des quatre pour le résidu original final (`3,13e-10` baseline), contre `6,85e-8` pour `block-jacobi`.
- Avec ces paramètres précis, l’augmentation `γ=0,1` ne produit pas d’amélioration régulière par rapport au système baseline.

Ce sont des mesures d’un **solveur FGMRES expérimental dense** appliqué aux matrices CFDX capturées. Elles ne décrivent pas les performances du FGMRES ni les préconditionneurs du solveur de production. Les itérations non linéaires COUPLED de CFDX, les résolutions linéaires post-capture et la validation physique sont des résultats distincts.

## Système capturé et solveur CFDX

Chaque capture provient du cas de cavité entraînée CFDX 16×16, soit 768 inconnues vitesse (trois composantes centrées par cellule), 256 pressions et 1024 inconnues au total, avec le jaugeage de pression déjà présent dans la matrice et le second membre. Le convertisseur conserve les blocs exportés. Le prototype choisit explicitement `W=I` et `H=G` pour l’étude; ces choix de recherche ne sont pas présentés comme une identité ou propriété générale du solveur CFDX.

| Reynolds | Itérations COUPLED CFDX | Résidu momentum véritable | Résidu continuité L∞ | Résultat d’export |
|---:|---:|---:|---:|---|
| 100 | 21 | `2,83918e-11` | `4,48963e-11` | converge, critères inchangés |
| 400 | 32 | `1,25425e-11` | `3,92451e-11` | converge, critères inchangés |
| 1000 | 47 | `2,31379e-11` | `4,00096e-11` | converge, critères inchangés |

Ces comptes sont les itérations externes du solveur CFDX durant l’exportation. Ils ne sont **pas** les itérations FGMRES décrites ensuite. Les résidus COUPLED attestent le franchissement des critères de convergence configurés dans le harness; ils ne constituent pas une validation de profil par rapport aux données de Ghia.

## Protocole FGMRES

Pour chacun des trois systèmes capturés, le prototype a exécuté quatre actions préconditionneuses en baseline, puis les mêmes quatre sur le système de ligne augmenté pour `γ=0,1` :

- `identity` : aucun préconditionnement;
- `velocity-jacobi` : Jacobi diagonal sur le bloc momentum, identité sur la pression;
- `block-jacobi` : Jacobi momentum et résolution indépendante de l’approximation dense du Schur;
- `block-lower` : mêmes approximations momentum/Schur, avec la correction de couplage triangulaire pression `r_p − D z_u`.

Le FGMRES est à préconditionnement à droite. Sa tolérance relative est `1e-10`, son redémarrage `30` et son plafond `200` itérations, identiques à toutes les variantes et tous les Reynolds. Le statut `converged` correspond au critère interne FGMRES sur le système effectivement résolu; dans le cas augmenté, le résidu relatif du système original est aussi recalculé et rapporté. Les valeurs ci-dessous sont le **maximum du résidu original relatif** parmi trois répétitions indépendantes avec même entrée et mêmes paramètres. Le nombre d’itérations était identique dans les trois répétitions pour chaque ligne. `C` signifie convergence; `plafond` signifie que 200 itérations ont été consommées sans atteindre la tolérance.

| Re | Préconditionneur | Baseline : itérations / résidu original relatif max / statut | Augmenté γ=0,1 : itérations / résidu original relatif max / statut | Temps médian base / augmenté (s) |
|---:|---|---:|---:|---:|
| 100 | identity | 200 / `1,200e-3` / plafond | 200 / `1,221e-3` / plafond | 0,297 / 0,333 |
| 100 | velocity-jacobi | 200 / `2,518e-3` / plafond | 200 / `2,574e-3` / plafond | 0,302 / 0,326 |
| 100 | block-jacobi | 147 / `9,101e-11` / C | 147 / `9,742e-11` / C | 0,434 / 0,498 |
| 100 | block-lower | 103 / `8,805e-11` / C | 103 / `9,071e-11` / C | 0,328 / 0,347 |
| 400 | identity | 200 / `1,934e-2` / plafond | 200 / `1,938e-2` / plafond | 0,300 / 0,321 |
| 400 | velocity-jacobi | 200 / `1,735e-2` / plafond | 200 / `1,829e-2` / plafond | 0,304 / 0,355 |
| 400 | block-jacobi | 200 / `4,301e-10` / plafond | 200 / `6,014e-10` / plafond | 0,599 / 0,687 |
| 400 | block-lower | 160 / `9,888e-11` / C | 161 / `9,724e-11` / C | 0,566 / 0,570 |
| 1000 | identity | 200 / `3,196e-2` / plafond | 200 / `3,197e-2` / plafond | 0,303 / 0,339 |
| 1000 | velocity-jacobi | 200 / `3,304e-2` / plafond | 200 / `3,653e-2` / plafond | 0,303 / 0,346 |
| 1000 | block-jacobi | 200 / `6,850e-8` / plafond | 200 / `8,470e-8` / plafond | 0,610 / 0,696 |
| 1000 | block-lower | 200 / `3,129e-10` / plafond | 200 / `4,008e-10` / plafond | 0,648 / 0,649 |

Les temps sont des médianes de trois répétitions, sur ce sandbox et dans cet environnement à un thread BLAS/OpenMP. Ils excluent l’assemblage matriciel et le calcul SVD des conditions; ce ne sont ni un benchmark matériel contrôlé ni une estimation de production. Les temps et résidus de chaque exécution, y compris les historiques complets et les cas au plafond, restent dans les rapports JSON associés.

## Conditionnement et interprétation

La condition 2 de la matrice de référence capturée (système non augmenté) croît de `798,5` à Re=100, à `5 390,9` à Re=400, puis `23 651,8` à Re=1000. Dans cette expérience, la meilleure action mesurée est `block-lower`: la correction triangulaire pression améliore nettement la convergence par rapport à `block-jacobi` à Re=100 et permet seule de franchir la tolérance à Re=400. À Re=1000, elle réduit le résidu original mais manque encore le seuil; le statut est donc un échec au plafond, pas une convergence.

L’augmentation à `γ=0,1` maintient la solution exacte algébrique si la transformation est appliquée au résidu et au second membre comme dans le prototype, mais elle ne donne ici aucun gain d’itérations cohérent. Ses résidus finaux originaux sont souvent légèrement plus élevés. Cela ne permet pas de conclure sur d’autres valeurs de `γ`, d’autres maillages ou d’autres opérateurs.

## Reproductibilité et artefacts

Les entrées JSON denses intermédiaires (`cfdx_al_re*.json`, de plusieurs Mo pour une capture 16×16) sont temporaires et peuvent être régénérées à partir des fichiers Matrix-Market capturés avec le convertisseur du dépôt. Elles ne sont pas recopiées dans Git. Chaque rapport contient l’empreinte SHA-256 de l’entrée JSON convertie, les métadonnées, les options de solveur, les historiques des résidus et les temps. Les empreintes Matrix-Market archivées sont indiquées ici :

| Re | SHA-256 de `coupled_A.mtx` | SHA-256 de `coupled_b.mtx` | SHA-256 de `coupled_x0.mtx` |
|---:|---|---|---|
| 100 | `a769454fff55089e9330826cfa32877cadeb5961de785d3b949f6a8250e2fbfc` | `d3aa39dc6b4f8033d2ea66a9fd99e32fd1bcad7cc6afb505265c2870f21cd1ad` | `daa11c3e7c1a40009ba4c339137e149451957b2a5aed71785d31585c2d1f4fcc` |
| 400 | `3bb2fb17c410e62821114ca2dac846dffb7dce2972dc21e9d5b37e156ebdc658` | `65c3f2c0e509ad048fa7e566de8c098a051ed42afe4ab8e5bb8d32a06e44022f` | `4e05afbae38cde8c09f50ac8a6496177ede877d72da3af1b2d6a76da19e69c70` |
| 1000 | `84eb2dc1998303480b4dd970c5b42819fa309bf4d916f052fecf8b72f9fb1b18` | `ff8f8dc9e0e311a345575627cac06bf76e8d0dcf21a492fdde75bf034fac9dd3` | `7141002cb742352ece259ecafd72bffc87e423b8cad7008f9836a06ee6fb2697` |

Les empreintes des entrées JSON de comparaison figurent aussi dans [`repeat_summary.json`](https://github.com/stevendaix/cfdx_dev/blob/fbe59ca7dc644caddc1589b456a90518916a7655/artifacts/ghia_reynolds/repeat_summary.json) et les rapports. Les captures Re=400 et Re=1000 peuvent être régénérées dans les sous-dossiers correspondants (données non suivies dans l’arbre courant) et sont archivées au commit indiqué ci-dessous; Re=100 réutilise [`artifacts/ghia16`](../ghia16/). Les fichiers `cavity_export.log` volumineux ont été omis/nettoyés après conservation des métriques pertinentes ci-dessus; ils ne sont pas nécessaires pour régénérer les entrées linéaires depuis les captures Matrix-Market.

Commandes de reproduction depuis la racine du dépôt :

```bash
cmake --build build-al --target test_ghia_cavity -j2
for re in 100 400 1000; do
  prefix="artifacts/ghia_reynolds/re${re}/coupled"
  mkdir -p "artifacts/ghia_reynolds/re${re}"
  if [ "$re" = 100 ]; then prefix="artifacts/ghia16/coupled"; fi
  CFDX_CAPTURE_COUPLED_PREFIX="$prefix" ./build-al/test_ghia_cavity --al-export-re "$re" \
    > "/tmp/ghia_re${re}_export.log" 2>&1
  python3 scripts/export_coupled_capture_to_al_json.py "$prefix" \
    --nx 16 --ny 16 --reynolds "$re" --gamma 0.1 \
    --output "/tmp/cfdx_al_re${re}.json"
done
```

Puis, pour exécuter les trois comparaisons avec la même configuration :

```bash
set +e
for re in 100 400 1000; do
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python3 scripts/prototype_augmented_lagrangian_coupling.py \
    "/tmp/cfdx_al_re${re}.json" \
    --tolerance 1e-10 --max-iterations 200 --restart 30 \
    --preconditioner identity velocity-jacobi block-jacobi block-lower \
    --output "artifacts/ghia_reynolds/re${re}_fgmres_report.json"
  rc=$?
  if [ "$rc" -ne 0 ] && [ "$rc" -ne 2 ]; then exit "$rc"; fi
done
set -e
```

Le prototype peut renvoyer le code `2` lorsque certaines variantes atteignent le plafond; il écrit tout de même le rapport et les résidus finaux. Il faut conserver ces cas négatifs dans l’analyse, pas modifier la tolérance. Les nombres récapitulatifs de la campagne à trois répétitions sont dans [`repeat_summary.json`](https://github.com/stevendaix/cfdx_dev/blob/fbe59ca7dc644caddc1589b456a90518916a7655/artifacts/ghia_reynolds/repeat_summary.json).

## Artefacts de données

Fichiers générés, non suivis dans l’arbre Git courant (voir `.gitignore`), régénérables par les commandes ci-dessus. Les liens versionnés ci-dessous conservent les preuves historiques et non des résultats recalculés.

- [Rapport détaillé FGMRES Re=100](https://github.com/stevendaix/cfdx_dev/blob/fbe59ca7dc644caddc1589b456a90518916a7655/artifacts/ghia_reynolds/re100_fgmres_report.json)
- [Rapport détaillé FGMRES Re=400](https://github.com/stevendaix/cfdx_dev/blob/fbe59ca7dc644caddc1589b456a90518916a7655/artifacts/ghia_reynolds/re400_fgmres_report.json)
- [Rapport détaillé FGMRES Re=1000](https://github.com/stevendaix/cfdx_dev/blob/fbe59ca7dc644caddc1589b456a90518916a7655/artifacts/ghia_reynolds/re1000_fgmres_report.json)
- [Résumé des trois répétitions par cas](https://github.com/stevendaix/cfdx_dev/blob/fbe59ca7dc644caddc1589b456a90518916a7655/artifacts/ghia_reynolds/repeat_summary.json)
- Captures Matrix-Market : [`Re=400`](https://github.com/stevendaix/cfdx_dev/tree/fbe59ca7dc644caddc1589b456a90518916a7655/artifacts/ghia_reynolds/re400/) et [`Re=1000`](https://github.com/stevendaix/cfdx_dev/tree/fbe59ca7dc644caddc1589b456a90518916a7655/artifacts/ghia_reynolds/re1000/); capture Re=100 : [`ghia16`](../ghia16/).
- Documentation du [prototype numérique et de ses limites](../../docs/tools/augmented_lagrangian_coupling_prototype.md).

## Limites et maturité des preuves

Cette campagne est exploratoire. Elle établit des mesures reproductibles sur des matrices capturées à trois Reynolds pour le prototype précis, mais ne valide ni la précision du champ CFD (aucune comparaison de profil Ghia n’est incluse), ni la stabilité/consistance de discrétisation, ni la mise à l’échelle creuse ou parallèle. Le système dense de 1024 inconnues requiert une allocation mémoire de recherche et ne préjuge pas du comportement sur 32×32. Les quatre préconditionneurs de cette étude sont des implémentations de prototype, pas des options validées ou qualifiées du solveur CFDX de production. Aucune modification du solveur de production, aucun changement des critères physiques de convergence et aucune fusion de PR ne sont inclus dans cette étude.

Les preuves générées supprimées du répertoire courant restent consultables dans le [commit source archivé](https://github.com/stevendaix/cfdx_dev/tree/fbe59ca7dc644caddc1589b456a90518916a7655/artifacts/ghia_reynolds). Les liens externes ci-dessus pointent vers ces données exactes, pas vers des résultats recalculés.
