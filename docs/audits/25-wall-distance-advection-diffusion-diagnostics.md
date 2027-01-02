# FICHE MÉTHODE 25 — Diagnostic de convergence advection-diffusion du wall-distance

**En-tête d'évidence**
- Scope : opérateur advection-diffusion de distance aux parois, ses conditions aux limites, son critère de convergence et son instrumentation diagnostique opt-in.
- Statut : DRAFT — instrumentation en attente de validation exacte sur CI ; aucune qualification géométrique ou production n'est revendiquée.
- Issue / PR liées : issue #946 ; PR #1231.
- HEAD de référence du défaut : run 46180393013, HEAD `6019d84fb30a20145c11475759fdc4ad31f21b6d`, job 141089321316.
- Registre autoritaire : `docs/validation/CFDX_QUALIFICATION_REGISTRY.json` et `docs/validation/NUMERICAL_METHOD_REQUIREMENTS_AUDIT.json`.

## 1. Références sources

1. P. G. Tucker, C. L. Rumsey, R. E. Bartels, R. T. Biedron, “Transport Equation Based Wall Distance Computations Aimed at Flows With Time-Dependent Geometry”, NASA/TM-2003-212680, December 2003. Rapport NASA NTRS 20040034184.
2. P. G. Tucker, “Differential equation-based wall distance computation for DES and RANS”, *Journal of Computational Physics*, 190(1), 229–248 (2003). DOI: 10.1016/S0021-9991(03)00272-9.
3. J. L. Xu, C. Yan, J. J. Fan, “Computations of wall distances by solving a transport equation”, *Applied Mathematics and Mechanics*, 32(2), 141–150 (2011). DOI: 10.1007/s10483-011-1401-8.
4. OpenFOAM, `Foam::patchDistMethods::advectionDiffusion`, documentation de la méthode d'advection-diffusion avec lissage diffusif et initialisation prédictive.

## 2. Formulation continue

La forme de transport documentée pour la propagation de distance est :

`U · ∇d = 1 + Γ ∇²d`

où `d` est le champ de distance, `U` une direction de propagation reconstruite depuis le gradient upwind courant et `Γ` un coefficient diffusif de dimension longueur. Lorsque le gradient reconstruit est non nul, la direction est normalisée ; lorsque sa norme est sous le seuil numérique, la vitesse est nulle.

Cette équation régularisée n'est pas identique à l'équation eikonale `|∇d|=1`. Une convergence vers la solution de l'équation régularisée ne démontre donc pas, à elle seule, la précision géométrique du champ de distance. La comparaison à l'oracle BVH/analytique reste une vérification indépendante.

## 3. Discrétisation Volume Fini

> Terminologie historique imposée par le validateur de fiches : dans cette fiche, elle désigne uniquement le stencil discret face-based effectivement codé. Aucune revendication de cohérence générale en volumes finis n'est formulée.

La mise à jour et le résidu utilisent une advection upwind au premier ordre. Pour chaque axe cartésien `a`, la contribution advective est :

- si `U_a > 0` : `|U_a| (d_P - d_{P-a}) / delta_a^-` ;
- si `U_a < 0` : `|U_a| (d_P - d_{P+a}) / delta_a^+` ;
- si `U_a = 0` : contribution nulle.

Lorsque les deux voisins cartésiens existent, le terme diffusif de production ajoute les deux contributions de face `Γ (d_P-d_Q)/(h_a delta_{P,Q})`. Pour un voisin fluide, `delta=h_a`. Pour un voisin solide, `delta` est l'offset de face coupée fourni par `WallDistanceCutFaceOffsetCache`.

Le coefficient `Γ/(h_a delta)` définit le stencil discret face-based actuellement testé. Cette fiche ne le qualifie pas de stencil FV général ni de formule standard de différences finies non uniformes : elle décrit le contrat discret effectivement implémenté et testé. Sa différence avec une autre formule ne constitue pas, isolément, une preuve d'erreur. Le remplacer par Shortley–Weller ou par un autre opérateur nécessiterait de redéfinir le modèle discret, de modifier les tests de référence et de refaire une étude de précision.

L'itération calcule une ligne locale `diag*d_P = rhs` à partir de la vitesse courante, puis met à jour `d_P`. Le parcours alterne le sens avant/arrière. La direction `U` dépend du champ courant : le problème global est donc non linéaire même si la ligne locale gelée est résolue algébriquement.

Le résidu doit représenter le même opérateur upwind et diffusif que la mise à jour. Le test `tests/unit/test_wall_distance_advection_residual.cpp` vérifie les cas manufacturés stationnaires, le champ nul et une face fractionnaire coupée.

## 4. Traitement des frontières

- Nœuds solides : valeur de distance nulle ; ils ne sont pas des inconnues fluides actives.
- Graines murales : valeurs exactes BVH fixées pendant le transport et exclues du résidu PDE actif.
- Frontière externe de la grille : condition de Dirichlet géométrique imposée par `set_distance_outer_boundary`, fixée pendant les itérations et exclue du résidu actif.
- Faces fluide-fluide : distance `h_a`.
- Faces fluide-solide : offset géométrique `delta` obtenu par BVH/cache ; aucune substitution silencieuse par `h_a`.
- Axes sans les deux voisins cartésiens : le terme diffusif correspondant n'est pas ajouté par le stencil actuel.

Les diagnostics distinguent les lignes selon le nombre d'axes ayant au moins un voisin solide. Cette catégorie est topologique au stencil et ne doit pas être interprétée comme une classification physique exacte en faces, arêtes et coins pour des surfaces courbes ou obliques.

## 5. Pièges connus

- Le défaut observé sur le benchmark cube N=128 est une non-convergence explicite : 64 000/64 000 itérations, `residual_inf=1.02412278175`, 50 064 violations de monotonie, L2 relatif 3,21 %, arrêt `max_iter` (run 46180393013).
- L'erreur géométrique L2 de 3,21 % ne permet pas de déclarer l'EDP convergée ; inversement, un résidu PDE faible ne suffit pas à qualifier la distance géométrique.
- Le résidu global seul ne permet pas d'identifier si le maximum vient des lignes intérieures ou des régions coupées.
- La dépendance de `U` au champ `d` rend l'itération non linéaire ; une faible mise à jour locale ne remplace jamais le contrôle du résidu PDE.
- Ne pas augmenter arbitrairement le budget, modifier `Γ`, changer le facteur de relaxation ou élargir le seuil `1e-8` pour faire passer le benchmark.
- Ne pas remplacer le stencil `Γ/(h delta)` sur la seule base de sa différence avec un stencil non uniforme classique : l'opérateur choisi est explicitement testé.
- La monotonie mesurée par comparaison à l'oracle est un observable géométrique distinct du résidu algébrique.

## 6. Validation et instrumentation diagnostique

Le benchmark N=128 doit conserver le budget officiel de 64 000 itérations et le seuil strict `wall_distance_transport_residual_tolerance = 1e-8`. L'acceptation requiert simultanément un résidu PDE inférieur au seuil et un changement maximal inférieur à `1e-8*h`.

La variable d'environnement `CFDX_WALL_DISTANCE_ADVECTION_TRACE` active l'export d'un CSV annexe aux points de contrôle de résidu déjà existants. Sans cette variable, la classification détaillée et l'historique sont désactivés.

Chaque ligne du trace enregistre :
- numéro d'itération ;
- changement maximal et identifiant de la ligne correspondante ;
- résidu global ;
- maximum du résidu pour les classes 0, 1, 2 et 3 axes cartésiens coupés ;
- nombre de lignes actives dans chaque classe ;
- identifiant, indices `(i,j,k)`, coordonnées et distance à la paroi de la ligne portant le maximum global ;
- décomposition de la ligne maximale entre contribution advective, contribution diffusive et membre gauche total ;
- nombres de graines murales fixées, de nœuds de frontière externe fixés et de lignes PDE actives encore adjacentes à un nœud solide.

**Limite d'interprétation importante :** les classes 0/1/2/3 axes coupés portent uniquement sur les lignes PDE actives (les lignes fixes sont exclues du résidu). Les graines murales BVH sont fixées avant les itérations et peuvent donc absorber toutes les lignes directement adjacentes à un nœud solide. Un compte nul dans les classes coupées ne signifie pas que la géométrie n'a pas de faces coupées ; il signifie seulement qu'aucune ligne active contrôlée n'est directement voisine d'un nœud marqué solide. Les compteurs de graines et de lignes actives adjacentes rendent cette exclusion explicite.

Le trace doit permettre de déterminer si le résidu O(1) est dominé par les lignes proches de la frontière externe, par un défaut d'équilibre entre advection et diffusion, ou par une région coupée encore active ; il localise également les lignes persistantes et permet de comparer résidu et changement maximal. Il s'agit d'une instrumentation de diagnostic, pas d'un certificat de convergence.

Tests ciblés : `test_wall_distance_advection_residual`. Validation exacte attendue : Pre-commit, Release, DebugSanitizers, test unitaire, audit gate, documentation, puis campagne `validation-total` sur le HEAD exact avec récupération et analyse du CSV annexe.

## 7. Statut d'implémentation

- Fichier numérique : `src/cfdx/physics/wall_distance.h`.
- Benchmark : `apps/verification/wall_distance_controlled_benchmark.cpp`.
- Workflow : `.github/workflows/cfdx-validation.yml`, trace activée uniquement pour la matrice N=128 `advection_diffusion`.
- Test : `tests/unit/test_wall_distance_advection_residual.cpp`.
- PR d'instrumentation : #1231, Draft.
- Écart code ↔ fiche : à vérifier sur CI exacte. Le correctif n'est pas déclaré qualifié tant que la compilation, les tests et la campagne N=128 ne sont pas terminés.
- Décision actuelle : conserver l'opérateur, le coefficient de diffusivité, le budget et les seuils ; diagnostiquer spatialement et temporellement avant toute proposition de correction numérique.

## Experimental monotone Godunov regularized distance

The historical signed-normal transport can cancel opposite upwind slopes at medial ridges. The explicitly named `advection_diffusion_godunov` method solves a different, viscosity-consistent discrete Hamiltonian: H_G(d) + sum_f gamma*(d_P-d_f)/(h_f*delta_f) = 1, with H_G the norm of the maximum positive outward slope on each axis. With positive diffusion its local row is continuous and strictly increasing in d_P, and non-increasing in each neighbour. Bracketed Newton uses the diffusion-only upper bound and verifies the global PDE residual independently. Coefficient, boundary data, geometry and global residual threshold are retained. The historical method and default selection are unchanged. Compare 16/32/64/128, residual, monotonicity violations, distance error and time before considering replacement. No convergence or performance result is asserted prior to CI.

### Warm-started Newton and public residual integration

The scalar row Newton solver now uses the prior cell value inside the unchanged nonnegative bracket. The old diffusion-only upper bound remains available for an unseeded solve. The generic PDE residual dispatch recognizes the new method, including geometry-aware cut offsets; manufactured ridge and fractional-cut rows certify the same equation, and corrupt fixed data are rejected. The historical AD-specific breakdown is not populated for the alternative method. No new convergence or timing claim until exact-head regression and refinement results.

### Late-cycle sampling

The optional benchmark trace now measures every one of the final 24 budgeted sweeps and records the raw signed gradient, its norm and the normalized transport direction at the current worst residual row. Extra samples never participate in convergence acceptance; the original residual cadence and stopping gate remain unchanged. The unit test compares dense and ordinary tracing on the same initial state and checks ridge/cut gradient provenance. This is diagnostic only: a moving worst row is not a fixed spatial probe, and no global Jacobian or N128 repair is claimed.
