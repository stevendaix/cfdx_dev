# Théorie du couplage pression–vitesse augmented-Lagrangian

## 1. Système et conventions

On distingue `U`, l’espace des inconnues vitesse, `V`, celui des résidus momentum, et `P`, celui des pressions/résidus de continuité. Le système linéarisé est

\[
K\begin{bmatrix}u\\p\end{bmatrix}=\begin{bmatrix}f\\g\end{bmatrix},\qquad
K=\begin{bmatrix}A&G\\D&C\end{bmatrix},
\]

c’est-à-dire `Au+Gp=f`, `Du+Cp=g`. Les opérateurs ont les types `A: U→V`, `G: P→V`, `D: U→P`, `C: P→P`. On ne suppose ni `G=D*`, ni `C=0`, ni symétrie des blocs. Le bloc `C` peut contenir le couplage pression explicite résultant de la discrétisation, de frontières ou d’une jauge.

Choisissons `H: P→V`, `W: P→P` inversible et `γ∈ℝ`; posons `M=γ H W⁻¹`. Le prototype étudié choisit `H=G`, `W=I`, mais ces choix ne sont pas universels.

## 2. Équivalence exacte C-aware

Ajouter `M` fois la ligne de continuité à la ligne momentum — et appliquer la même opération au second membre — donne

\[
\begin{aligned}
(A+\gamma H W^{-1}D)u+(G+\gamma H W^{-1}C)p&=f+\gamma H W^{-1}g,\\
Du+Cp&=g.
\end{aligned}
\]

La multiplication à gauche s’écrit

\[
E K=K_\gamma,\qquad
E=\begin{bmatrix}I_V&M\\0&I_P\end{bmatrix},\qquad
E^{-1}=\begin{bmatrix}I_V&-M\\0&I_P\end{bmatrix}.
\]

`E` est inversible pour tout `M`. Une fois `M` défini, aucune hypothèse d’inversibilité sur `K`, `A` ou le complément de Schur n’est requise pour l’équivalence des ensembles de solutions. L’inversibilité de `W` ne sert ici qu’à construire `M=γHW⁻¹`; sa symétrie ou sa positivité n’est pas requise pour l’opération de ligne.

Le théorème Lean [`momentum_row_add_equiv`](../../formal/lean/CFDX/LinearAlgebra/SchurAugmentation.lean) prouve cette équivalence pour tout `C` et tout opérateur `M`. C’est une identité d’algèbre linéaire, pas la preuve que les hypothèses structurelles d’un modèle CFD particulier sont satisfaites.

Les termes `γHW⁻¹C` et `γHW⁻¹g` ne sont pas facultatifs quand `C` ou `g` sont non nuls : les omettre ne correspondrait plus à `EK` et ne préserverait généralement pas la solution exacte. De même, l’équivalence ne préserve pas la norme du résidu : `rγ=Er`. Les taux d’itération peuvent donc changer sous l’effet de la norme d’arrêt, des arrondis et du préconditionneur, même si la solution exacte ne change pas.

## 3. Relation au grad-div classique

Dans le saddle-point idéal

\[
\begin{bmatrix}A&B^*\\B&0\end{bmatrix}\begin{bmatrix}u\\p\end{bmatrix}=\begin{bmatrix}f\\g\end{bmatrix},
\]

prendre `G=B*`, `D=B`, `C=0`, `H=B*` donne

\[
A_\gamma=A+\gamma B^*W^{-1}B,\quad G_\gamma=G,\quad f_\gamma=f+\gamma B^*W^{-1}g.
\]

Pour `g=0`, le second membre momentum est inchangé. Si `A` est symétrique définie positive, `W` symétrique définie positive et `γ>0`, le terme ajouté est semi-défini positif. Cela peut renforcer l’énergie des modes détectés par `B`, mais ne prouve pas à lui seul une accélération Krylov : celle-ci dépend aussi du spectre, du noyau de `B`, de la jauge et du préconditionneur.

La capture CFDX étudiée ne relève pas automatiquement de ce cas idéal : le bloc `C` est non nul et aucune identité `G=D*` n’est postulée. Le modèle évalué est donc la transformation C-aware complète.

## 4. Schur général et Woodbury conditionnel

Si `A` est inversible, le complément de Schur pression, avec la convention ci-dessus, est

\[
S_C=C-D A^{-1}G.
\]

Pour `γ≠0`, définissons

\[
T=\gamma^{-1}W+D A^{-1}H.
\]

Si `A`, `W` et `T` sont inversibles, Woodbury donne

\[
A_\gamma^{-1}=A^{-1}-A^{-1}H T^{-1}D A^{-1}.
\]

En posant `R=D A⁻¹H` et `X=D A⁻¹G`, le Schur augmenté s’écrit

\[
S_{C,\gamma}=C-D A_\gamma^{-1}G=S_C+R T^{-1}X.
\]

Cette identité autorise `C` arbitraire et ne nécessite pas l’inversibilité de `S_C` pour être formulée. En revanche, l’interprétation de Woodbury comme inverse de `Aγ` requiert les lois d’inversibilité indiquées. Dans Lean, `woodbury_augmented_momentum_inverse` encode des inverses bilatéraux explicites pour `A`, `W` et `T`, et `general_c_aware_schur_update` en dérive l’identité du Schur. Ces théorèmes conditionnels ne certifient pas ces hypothèses pour un opérateur CFDX donné.

### Formule réciproque du Schur dans le seul cas idéal

Avec `C=0`, `H=G=B*`, posons le Schur positif `Σ=B A⁻¹B*`. Alors `T=γ⁻¹W+Σ` et

\[
\Sigma_\gamma=B A_\gamma^{-1}B^*=\Sigma-\Sigma T^{-1}\Sigma=\Sigma T^{-1}\gamma^{-1}W.
\]

Si `Σ`, `W` et `T` sont inversibles, alors

\[
\Sigma_\gamma^{-1}=\Sigma^{-1}+\gamma W^{-1}.
\]

Pour une pression définie à une constante près, `Σ` est généralement singulier avant restriction au sous-espace de pression de moyenne nulle ou application d’une jauge cohérente. Il faut traiter cette nullité avant d’utiliser la formule d’inverse. Cette identité ne s’étend pas automatiquement à `C≠0`, `G,D` non adjoints ou opérateurs singuliers.

## 5. Distinction entre théorie, preuve et expérience CFDX

Les théorèmes `pressure_block_row_elimination_equiv` et `pressure_block_row_elimination_with_boundary_equiv` déjà présents formalisent une autre opération : une élimination de la ligne de continuité, avec factorisations `C=L∘G` ou `C=L∘G+B`. Ils ne sont pas la justification de l’augmentation momentum ci-dessus; celle-ci est maintenant couverte par `momentum_row_add_equiv` sans factoriser `C`.

La preuve de l’équivalence de ligne est exacte. Les formules de Woodbury/Schur sont exactes sous leurs hypothèses explicites. Le prototype dense, lui, vérifie numériquement les systèmes exportés : sur 4×4, 42 itérations baseline contre 43, 47 et 66 pour `γ=0.01,0.1,0.5`; sur 16×16, les quatre configurations convergent en 147 itérations. Les résultats détaillés sont dans [`l’expérience 4×4`](../../artifacts/ghia4/README.md) et [`l’expérience 16×16`](../../artifacts/ghia16/README.md). Cela ne montre aucun gain d’itérations.

Dans le cas 16×16, le système complet `K` est résoluble par la référence dense et `W=I`; cela ne certifie pas, à lui seul, l’inversibilité séparée de `A` et de `T`, ni la symétrie/positivité de blocs discrets. Ces essais ne qualifient ni un solveur creux, ni une robustesse en Reynolds, ni la précision physique.

## 6. Conditions à établir avant une intégration de modèle

Les questions encore ouvertes comprennent : le choix d’espaces jaugés compatibles avec le noyau pression; l’analyse de `C` et d’une éventuelle adjointité pondérée entre `G,D`; le choix d’une métrique `W` géométriquement motivée et sa positivité sur l’espace jaugé; la vérification des hypothèses pertinentes d’inversibilité; la conception d’un Schur creux robuste; enfin des campagnes en Reynolds et en raffinement de maillage avec résidus originaux et critères physiques inchangés.

**Statut :** développement théorique et équivalence formalisée. Aucune intégration du modèle augmented-Lagrangian au solveur de production, aucune garantie universelle de convergence et aucune qualification physique ne sont revendiquées.
