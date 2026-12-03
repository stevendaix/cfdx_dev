# Prototype numérique augmented-Lagrangian pression-vitesse

Ce prototype de recherche résout des systèmes blocs denses de petite taille

\[
\begin{bmatrix} A&G\\D&C\end{bmatrix}
\begin{bmatrix}u\\p\end{bmatrix}
=
\begin{bmatrix}f\\g\end{bmatrix}.
\]

Il expérimente une transformation augmented-Lagrangian de la ligne quantité
de mouvement :

\[
r_m \leftarrow r_m + \gamma H W^{-1} r_c.
\]

L’opération est appliquée **au résidu complet et au second membre**, pas
seulement au bloc `A`. Le système transformé est donc

\[
A_\gamma=A+\gamma H W^{-1}D,\qquad
G_\gamma=G+\gamma H W^{-1}C,\qquad
f_\gamma=f+\gamma H W^{-1}g,
\]
avec `D` et `C` inchangés dans la ligne de continuité. Cette mise à jour de
`G` et `f` est essentielle lorsque `C` n’est pas nul; l’opération de ligne
triangulaire est inversible et préserve la solution exacte du système bloc
initial. `H` est fourni explicitement, sans supposer `H=Dᵀ` ni `G=-Dᵀ`.

Pour la dérivation de l’opération de ligne générale, le cas saddle-point
classique, l’identité de Schur C-aware et les hypothèses exactes des résultats
de Woodbury, voir le [développement théorique détaillé](../theory/augmented_lagrangian_pressure_velocity.md).

## Itération et comparaison

Le script `scripts/prototype_augmented_lagrangian_coupling.py` compare une
résolution de référence non augmentée à des résolutions augmentées pour
chaque `gamma`. Les deux systèmes sont traités par un FGMRES à droite. Le
préconditionneur par défaut est block-Jacobi; `--preconditioner` permet une
ablation parmi quatre variantes expérimentales :

\[
\widetilde S_J=C-D\,\mathrm{diag}(A_\gamma)^{-1}G_\gamma
\]
(et la même construction avec `A,G` pour le baseline).

| Nom CLI | Action droite appliquée |
|---|---|
| `identity` | aucune précondition |
| `velocity-jacobi` | inverse diagonale momentum; identité sur pression |
| `block-jacobi` | inverse diagonale momentum et résolution Schur indépendante |
| `block-lower` | même diagonale/Schur, avec correction triangulaire pression `r_p-Dz_u` |

Ces variantes servent à mesurer l’effet de la composante de couplage dans le
prototype dense. Elles ne correspondent pas à une qualification ni à une
comparaison des préconditionneurs du solveur CFDX de production. Les rapports
exposent les itérations, les résidus du système d’origine et transformé, les
conditions 2 et l’écart à une solution dense de référence.

Le rapport JSON conserve aussi les résidus transformé et original à chaque
itération, le temps passé à construire le préconditionneur et à exécuter FGMRES,
les versions Python/NumPy, les variables de threads BLAS/OpenMP et le SHA-256
de l’entrée. Le chronométrage exclut l’assemblage matriciel et la SVD utilisée
pour la condition 2; il ne constitue pas un benchmark de production.

Exécution reproductible :

```bash
python3 scripts/prototype_augmented_lagrangian_coupling.py \
  docs/examples/augmented_lagrangian_prototype.json \
  --preconditioner identity velocity-jacobi block-jacobi block-lower \
  --output /tmp/al-prototype-report.json
```

## Portée et limites

- Il s’agit d’un solveur **dense expérimental** borné à 64 inconnues par bloc
  par défaut; il n’est ni creux, ni parallèle, ni destiné au solveur de
  production.
- La campagne 16×16 dépasse explicitement cette limite pour diagnostiquer 768
  inconnues vitesse et 256 pressions. Ne pas extrapoler à 32×32 : le système
  compterait 4096 inconnues et exige une implémentation creuse, un préconditionneur
  Schur scalable et un protocole de comparaison adaptés.
- Dans la campagne 16×16 Re=100/400/1000, `block-lower` réduit les itérations
  FGMRES par rapport à `block-jacobi` à Re=100 et est le seul à satisfaire la
  tolérance à Re=400; aucune variante ne l’atteint à Re=1000 sous le plafond de
  200 itérations. L’augmentation γ=0,1 n’apporte pas de gain cohérent. Les
  détails, résidus et limites figurent dans le
  [rapport multi-Reynolds](../../artifacts/ghia_reynolds/README.md). Ces
  répétitions ne qualifient ni la précision physique ni les performances du
  solveur de production.
- La matrice complète initiale doit être inversible. Un cas de pression
  singulière doit d’abord être correctement jauge-fixé ou traité avec une
  méthode spécifique; le prototype échoue explicitement plutôt que d’imposer
  implicitement une pseudo-inverse.
- Le FGMRES et le préconditionneur Jacobi/Schur ne revendiquent aucune
  amélioration d’itérations. Le résultat doit être mesuré sur des cas
  représentatifs; l’augmentation peut aussi détériorer le conditionnement.
- Les contrôles de résidu et d’écart à la référence valident uniquement
  l’algèbre du petit système fourni. Ils ne vérifient pas l’extraction des
  matrices du solveur, la discrétisation, la fermeture de turbulence, les
  conditions aux limites physiques, la stabilité ni la précision du modèle.
- Le passage à un opérateur creux réel, l’export exact-head et les campagnes
  de qualification restent des étapes distinctes. Aucune modification au
  solveur CFD de production n’est faite.
