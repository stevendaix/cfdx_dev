# Expérience augmented-Lagrangian sur la cavité entraînée

Cette procédure exporte puis évalue hors du solveur le prototype Python de couplage pression–vitesse sur un système effectivement assemblé par CFDX. L’export est diagnostique et opt-in; il ne transforme pas les lignes, ne change ni le préconditionneur ni la tolérance, et ne participe pas au solveur de production.

## Capturer un système CFDX réel

Construire `test_ghia_cavity`, puis exécuter le mode `--al-export` avec un préfixe de sortie explicite :

```sh
CFDX_CAPTURE_COUPLED_PREFIX=artifacts/ghia4/coupled \
  ./build/test_ghia_cavity --al-export
```

Le cas est une cavité carrée à couvercle mobile de Re=100, maillage cell-centered 4×4. Il appelle le même solveur COUPLED et conserve les critères de convergence déjà définis; l’option ne les relâche pas. La matrice, le RHS et l’initial guess sont exportés au point pré-Krylov après élimination de la jauge pression. L’ordre est exactement `[u_x(0:nc), u_y(0:nc), u_z(0:nc), p(0:nc)]`; le système capturé comprend la ligne/colonne de jauge effectivement utilisée par CFDX.

Le préfixe produit les fichiers `*_A.mtx`, `*_b.mtx` et `*_x0.mtx`. Pour un maillage uniforme de 4×4, la matrice a 64 inconnues : 48 vitesses et 16 pressions. La limite dense du prototype reste donc respectée.

## Convertir et lancer l’essai numérique

```sh
python3 scripts/export_coupled_capture_to_al_json.py \
  artifacts/ghia4/coupled --nx 4 --ny 4 --reynolds 100 \
  --gamma 0.1 0.5 1 5 -o artifacts/ghia4/al_input.json

python3 scripts/prototype_augmented_lagrangian_coupling.py \
  artifacts/ghia4/al_input.json --max-unknowns 64 \
  --tolerance 1e-10 --max-iterations 200 --restart 30 \
  -o artifacts/ghia4/al_report.json
```

Le convertisseur découpe la matrice sans réassemblage en `A=Auu`, `G`, `D`, `C`, et sépare le RHS en `f,g`. Pour rendre l’expérience reproductible, il fixe explicitement `H=G` (levée discrète du gradient de pression) et `W=I` (métrique pression expérimentale sans dimension). Ce choix ne constitue pas une recommandation universelle : l’échelle de gamma dépend de cette métrique.

## Lecture des résultats

Le prototype compare le système de base au système transformé par l’opération de ligne C-aware, recalcule le résidu sur le système original et compare à une référence dense. Consigner les itérations, les résidus d’origine et les conditionnements; ne pas annoncer de gain si les mesures ne montrent pas d’amélioration. La matrice est issue d’un cas CFDX réel, mais le maillage grossier, le solveur dense, le préconditionneur de recherche et la courte campagne ne qualifient ni la précision physique ni les performances d’un solveur CFD général. Aucun code augmented-Lagrangian n’est appelé par le solveur de production.

## Répéter en 16×16

Le mode `--al-export-16` applique le même cas Re=100 à la grille 16×16, sans modifier les tolérances. Sa capture contient 1 024 inconnues (768 vitesses, 256 pressions), sous la limite de 6 000 de la capture; le prototype dense s’exécute alors avec `--max-unknowns 768`. Commandes et résultats mesurés sont documentés dans [`artifacts/ghia16/README.md`](../../artifacts/ghia16/README.md). Cet essai converge, mais n’a pas donné de réduction d’itérations par rapport à sa baseline dense.
