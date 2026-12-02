# Diagnostic matriciel du Schur augmenté C-aware

`scripts/diagnose_augmented_schur.py` est un outil de recherche hors solveur qui vérifie, sur de petits opérateurs denses exportés, la cohérence de l’identité de mise à jour

\[
S=C-DA^{-1}G,\qquad
A_\gamma=A+\gamma H W^{-1}D,\qquad
T=\gamma^{-1}W+DA^{-1}H,
\]
\[
S_\gamma=C-DA_\gamma^{-1}G
\quad\text{et compare}\quad
S_\gamma\;\text{à}\;S+(DA^{-1}H)T^{-1}(DA^{-1}G).
\]

Le bloc `H` est une entrée indépendante : l’outil **ne suppose pas** `H = Dᵀ` ni `G = -Dᵀ`. Il n’inverse jamais le Schur de base `S`; un `S` singulier reste donc diagnosticable tant que les opérateurs requis pour l’identité sont résolubles.

## Exécution

```bash
python3 scripts/diagnose_augmented_schur.py \
  docs/examples/augmented_schur_small_matrix.json \
  --output /tmp/augmented_schur_report.json
```

L’entrée d’exemple est synthétique; elle ne provient pas d’une simulation CFD. Les champs `A`, `D`, `G`, `H`, `W`, `C` sont des tableaux JSON row-major de nombres finis et `gamma` peut être un scalaire ou une liste. Les dimensions requises sont `A: n_u×n_u`, `D: n_p×n_u`, `G,H: n_u×n_p`, `W,C: n_p×n_p`. `H` doit toujours être fourni explicitement.

Le rapport inclut les rangs numériques et nombres de condition 2 estimés par SVD, les matrices de Schur directes et prédites, leur écart relatif de Frobenius, et le résidu de la meilleure factorisation aux moindres carrés `C ≈ L G`. Un résidu élevé signale seulement que le `C` fourni n’est pas représenté par `L G` dans cette représentation; cela peut notamment arriver lorsqu’un terme de frontière ou un ancrage demeure hors de ce facteur.

**Important :** ce script vérifie la formule de Schur en modifiant le bloc
momentum `A` tout en gardant `G` et `C` fixés. Pour `C ≠ 0`, cela ne constitue
pas à lui seul une transformation équivalente du système bloc complet. Le
prototype de résolution [augmented-Lagrangian pression-vitesse](augmented_lagrangian_coupling_prototype.md)
applique plutôt l’opération de ligne à `A`, `G` et au second membre, puis
vérifie le résidu par rapport au système original.

## Portée et limites

- C’est un oracle matriciel dense, borné à 64 inconnues par bloc par défaut (`--max-unknowns` peut changer la limite explicitement). Il n’est pas conçu pour des matrices creuses de production.
- La tolérance par défaut (`1e-10`) contrôle uniquement l’accord algébrique en double précision entre deux évaluations matricielles; elle n’est ni une tolérance CFD ni un seuil de qualification.
- `A`, `W`, `T` et chaque `A_gamma` doivent être de rang plein pour comparer la formule. Le Schur initial `S` n’a pas à l’être.
- Le succès du diagnostic ne prouve ni la bonne extraction des opérateurs depuis le solveur, ni la validité d’un modèle de turbulence, ni stabilité, convergence, conservation physique ou précision d’une simulation.
- Il n’est pas intégré au solveur de production. Un adaptateur d’export exact-head et des tests de conformance indépendants sont nécessaires avant de l’appliquer à des opérateurs assemblés de CFDX.

Le statut de sortie `algebraic_identity_consistent` signifie uniquement que l’écart matriciel calculé est sous la tolérance algébrique demandée. Les résultats doivent être conservés comme diagnostic exploratoire, pas comme preuve de qualification.
