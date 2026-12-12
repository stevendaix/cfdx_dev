# FICHE MÉTHODE 10 — Benchmark A/B de l'action de Schur PCD (système couplé Ghia)

**En-tête d'évidence**
- Scope : mesure isolée, reproductible et peu coûteuse du coût et du comportement linéaire d'actions de Schur PCD alternatives sur les systèmes couplés pression-vitesse **réellement assemblés** par la qualification Ghia (cavité entraînée 32×32, Re=100). Benchmark de diagnostic : ni changement du préconditionneur de production, ni qualification physique.
- Statut : PROVISIONAL (2026-10-19) — collecte d'évidence benchmark uniquement ; n'autorise aucune modification de production (`pcd_schur.h`, défauts du solveur) sans décision explicite post-comparaison quantitative sans régression physique.
- Issues liées : #914 (audit Fp vs Kp), #390 (robustesse convergence) ; PR #966 ; consolidation #929 ; axe mesuré #965.
- Invariants : aucun budget, oracle, tolérance ou gate modifié ; `test_ghia_cavity_n8_pcd` reste l'unique juge du cas physique.

## 1. Objectif et références

Départager, sur les VRAIS systèmes couplés de la production, le **nombre d'applications de l'action de Schur** de leur **coût unitaire** (construction/setup vs application), comme demandé sur #914, sans nouvelle campagne longue.

- Kay, D., Loghin, D., and Wathen, A. J. (2002). « A preconditioner for the steady-state Navier–Stokes equations. » *SIAM Journal on Scientific Computing*, 24(1), 237–256. DOI : 10.1137/S1064827500384937. Référence de fond sur le préconditionnement pressure-convection-diffusion ; elle ne valide ni l'action CFDX particulière ni les résultats mesurés ici.
- Elman, H., Silvester, D., and Wathen, A. (2001). « Efficient preconditioning of the linearized Navier–Stokes equations. » *Journal of Computational and Applied Mathematics*, 128(1–2), 291–308. DOI : 10.1016/S0377-0427(00)00515-X. Source de l'action PCD classique $S^{-1} \approx M_p^{-1} F_p K_p^{-1}$ (à convention de signe près) : mesurée ici comme variante `pcd_full`, sans validation a priori — le benchmark mesure si cette composition converge les systèmes capturés.
- Elman, H. C. and Tuminaro, R. S. (2009). « Boundary conditions in approximate commutator preconditioners for the Navier–Stokes equations. » *Electronic Transactions on Numerical Analysis*, 35, 257–280. Les conditions aux limites des opérateurs auxiliaires ($M_p$, $K_p$, $F_p$) conditionnent l'efficacité du préconditionneur : le benchmark mesure les opérateurs **tels que la production les assemble** (ligne de jauge imposée par l'assembleur) et n'en change ni les CL ni l'assemblage.

## 2. Formulation continue

Système d'Oseen couplé (linéarisation de Navier–Stokes incompressible stationnaire) :

$$ \begin{bmatrix} F & B^T \\ B & 0 \end{bmatrix} \begin{bmatrix} u \\ p \end{bmatrix} = \begin{bmatrix} f \\ g \end{bmatrix} $$

Le complément de Schur en pression $S = -B\,F^{-1}B^T$ n'est jamais formé : le préconditionneur applique une approximation de $S^{-1}$. L'action historique de production utilise $-F_p^{-1}$ comme approximation directe (choix **PROVISIONAL**, distinct du commutateur PCD classique). Le PCD classique approxime plutôt $S^{-1}$ par $-M_p^{-1}F_pK_p^{-1}$, avec $K_p$ laplacien de pression, $F_p$ convection-diffusion de pression et $M_p$ masse de pression ; la composition et les conditions aux limites doivent être cohérentes avec la convention de signe de CFDX. Alternatives mesurées : $-\mathrm{diag}(RC)\,F_p^{-1}$ (mise à l'échelle par la diagonale Rhie–Chow), action diagonale $-\mathrm{diag}(RC)^{-1}$ (référence SIMPLE-diag), et substitution de l'opérateur alternatif $K_p$ (variante PROVISIONAL documentée), et l'action PCD **classique de la littérature** $-M_p^{-1}F_pK_p^{-1}$ (variante `pcd_full` : un solve imbriqué $K_p$ + un produit $F_p$ + l'inverse diagonal exact $M_p^{-1}$, $M_p$ étant diagonal par assemblage — structure vérifiée fail-closed au runtime), et l'étude de sensibilité à la tolérance imbriquée pour ILU0 et NativeAMG (tolérances 1e-2, 1e-3, 1e-4, 1e-6 et référence 1e-8 — quel compromis minimise le temps total sans casser la convergence externe ?)

## 3. Discrétisation Volume Fini

Maillage cartésien 32×32, volumes finis colocalisés, couplage Rhie–Chow. Le solveur de production assemble le système monolithique et le résout par FGMRES couplé, préconditionné par `CoupledBlockSchurAMGPreconditioner` (factorisation Full, approximation de vitesse par blocs, approximation de Schur PCD via `PcdSchurApproximation` : apply = un solve $F_p$ imbriqué puis multiplication par $-1$). Chaque itération Krylov couplée coûte donc un solve imbriqué $F_p$ (production : FGMRES(512)+ILU0, ~53–56 itérations, budget 200, tol 1e-8) — chaîne de coût établie par le diagnostic : 874,7 s vs budget ctest 720 s, contre 5,6 s / 497 itérations pour SIMPLE sur le même cas.

## 4. Traitement des frontières

Cavité de Ghia : lid Dirichlet $U=(1,0)$, parois sans glissement, pas de pression imposée. Jauge de pression : la ligne de la cellule de référence est imposée à l'identité dans la matrice couplée par l'assembleur (avant finalize), la colonne correspondante est éliminée du second membre, et la valeur de référence est injectée au RHS et à l'état initial. Si une pression est fixée (`has_fixed_pressure`), la jauge ne s'applique pas ; le benchmark distingue explicitement les deux cas et vérifie structurellement la convention du système capturé.

## 5. Pièges connus

- Une action plus rapide sur les étages capturés est une évidence sur le coût du solveur linéaire, pas sur la convergence non-linéaire ni la justesse physique.
- Une action non-baseline qui ne converge pas est enregistrée comme mesure échouée, jamais substituée ni traitée comme PASS.
- L'état initial de production n'est **pas nul** (x0 = [U_old ; p_old], composante de jauge = valeur de référence) : le rejeu doit utiliser le x0 capturé, sinon la comparaison n'est ni fidèle ni équitable.
- Le point de capture doit être l'appel Krylov exact (après traitement de jauge et setup du préconditionneur) : capturer en amont ne garantit la fidélité que par lecture de code, pas par construction.
- Une reconstruction indépendante des opérateurs PCD ne suffit pas : le rejeu utilise les opérateurs de production capturés ; la reconstruction n'est qu'une garde (cross-check ≤ 1e-12), jamais une source.
- Les conventions de jauge doivent être identiques dans la matrice, le second membre, l'état initial, le préconditionneur et l'action de Schur.
- L'action classique $-M_p^{-1}F_pK_p^{-1}$ (`pcd_full`) est composée avec les conventions de signe des opérateurs stockés de CFDX (apply() fournit la négation globale, comme pour $-F_p^{-1}$) ; son ordre, ses signes et son comportement de jauge ne sont pas affirmés a priori — une non-convergence de `pcd_full` est une mesure à interpréter (convention ou composition), pas un échec des gardes de validité.
- Aucun résultat de ce benchmark n'autorise une modification de l'action PCD de production : un suivi explicite, une qualification couplée complète et l'absence de régression d'oracle physique sont requis.
- Le workflow de mesure reste scopé aux branches benchmark + `workflow_dispatch` (aucun job ajouté à la CI standard) ; l'enregistrement CTest sous `CFDX_ENABLE_LONG_VALIDATION` et le hook additif d'assemblage ont été revus puis intégrés par décision du mainteneur (2026-10-19, PR #966) — le hook reste nul par défaut (zéro overhead) et aucune variante d'action n'est activée par défaut.
- La tolérance imbriquée des solves de production est un paramètre de production : toutes les variantes de la grille (1e-2, 1e-3, 1e-4, 1e-6, référence 1e-8) sont strictement des mesures ; aucune ne change le comportement par défaut.

## 6. Protocole de mesure

1. Capturer, au point exact d'appel Krylov (hook additif nul par défaut, zéro overhead), la matrice couplée, le second membre, l'état initial de production, la diagonale Rhie–Chow de Schur pression (épinglée et brute, copiée avant l'épinglage) et les opérateurs PCD de production (masse, laplacien, convection-diffusion), sur 5 itérations non-linéaires du VRAI solveur (config miroir exacte de `--pcd`, budget non-linéaire réduit à 5 car la capture est le seul objectif).
2. Rejouer les étages #2 et #5 à travers la baseline et les actions alternatives avec la même matrice, le même second membre, le même état initial et les mêmes contrôles Krylov externes (FGMRES restart min(4096, n), budget 5000, tol 1e-10, `KrylovControls` fixe). Pour l'axe de sensibilité, comparer ILU0 et NativeAMG aux tolérances imbriquées 1e-2, 1e-3, 1e-4, 1e-6 et 1e-8, en ne changeant que la tolérance interne.
3. Recalculer indépendamment le résidu vrai ||b − A x|| / ||b||. Rapporter séparément : itérations couplées, applications de l'action de Schur, itérations et temps des solves imbriqués, temps d'action vs temps non-action (produits matrice-vecteur et orthogonalisation Krylov), temps setup imbriqué vs setup Schur, temps total, et temps de reconstruction des opérateurs.
4. Gardes de validité : la baseline doit reproduire la convergence linéaire de production (résidu vrai ≤ 1e-10) sur chaque étage ; les variantes convergées doivent s'accorder sur la solution à 1e-6 relatif ; les opérateurs reconstruits doivent matcher les capturés à 1e-12 ; la ligne de jauge doit être structurellement l'identité (1 nnz, valeur 1.0) avec RHS et x0 cohérents ; le slot `laplacian_solve` de l'action single-inverse reçoit un callback qui throw (toute invocation du mauvais opérateur échoue bruyamment).
5. Séparer le verdict de **validité** (les gardes ci-dessus, évaluées après le bilan complet) du rapport de **performance** (mesures agrégées par variante, jamais gating).

## 7. Statut d'implémentation

- Sources : `src/cfdx/physics/steady_incompressible_solver.h` (hook `CoupledAssemblySnapshot` + `controls.coupled_assembly_callback`, additif, nul par défaut) ; `src/cfdx/core/linalg/pcd_schur.h` **NON MODIFIÉ**.
- Test : `tests/validation/test_pcd_schur_action_benchmark.cpp`, enregistré uniquement sous `CFDX_ENABLE_LONG_VALIDATION`, TIMEOUT ctest 1200 s.
- Workflow : `.github/workflows/pcd-action-benchmark-validation.yml` (scopé aux branches benchmark + `workflow_dispatch` ; intégré par décision du mainteneur 2026-10-19, aucune exécution sur les push master).
- Variantes mesurées : `fp_ilu0` (baseline production), `fp_amg` (axe #965), `kp_amg` (PROVISIONAL), `fp_rc_scaled`, `rc_diag` (référence SIMPLE-diag), `pcd_full` (action classique $-M_p^{-1}F_pK_p^{-1}$, Elman–Silvester–Wathen 2001), et la grille ILU0/NativeAMG aux tolérances imbriquées 1e-2, 1e-3, 1e-4, 1e-6 et 1e-8.
- Traçabilité : PR #966, #965, #914, #390 ; consolidation #929.
- Journal : 2026-10-19 — création (f2207d12/7c2465dd), restructurée au format des fiches méthode lors de la réponse à l'audit de la PR #966 ; ajout de la variante `pcd_full` (action PCD classique de la littérature) et des références Elman–Silvester–Wathen 2001 / Elman–Tuminaro 2009 en réponse à la revue bibliographique PCD ; ajout de l'axe de tolérance imbriquée (`fp_ilu0_loose`/`fp_amg_loose`, 1e-4) sur demande du mainteneur ; migration vers la branche `test/pcd-schur-action-tolerance-axis` (conflit add/add structurel sur la branche d'origine après le squash #966 : fichiers ajoutés des deux côtés avec contenus divergents, GitHub ne peut plus construire le merge ref ni déclencher la CI pull_request).


## 8. Étude de sensibilité à la tolérance imbriquée (PR de suivi)

La grille comprend 14 variantes au total : les six actions historiques non dédiées à la tolérance et, pour chacun des solveurs imbriqués ILU0 et NativeAMG, les niveaux 1e-2, 1e-3, 1e-4, 1e-6 et 1e-8. Les variantes historiques `fp_ilu0` et `fp_amg` représentent le niveau 1e-8 ; les variantes à 1e-4 conservent leurs noms historiques `fp_ilu0_loose` et `fp_amg_loose` pour préserver la compatibilité avec l'analyse des artifacts existants.

Les comparaisons gardent constants le système couplé capturé, son second membre et son état initial, le budget/restart externe, la tolérance externe 1e-10, les budgets imbriqués (200 pour FGMRES) et les gardes de validité. Pour chaque point, exploiter résidu vrai, convergence, itérations internes/externes, applications de Schur, temps imbriqué, temps hors action et temps total. Les variantes non convergées restent des résultats mesurés, pas des PASS implicites. Cette campagne Ghia seule ne qualifie pas un défaut de production.

### Contrat de stockage CSR des opérateurs PCD

Les opérateurs de pression et les blocs couplés doivent satisfaire `SparseMatrix::is_consistent()` avant le calcul de la signature du graphe ou l'accès aux tableaux CSR. Une matrice comportant des contributions non finalisées peut annoncer un nombre de coefficients non nul sans disposer des tableaux CSR correspondants. Le test `pcd_rejects_pending_csr_before_hashing_or_indexing` couvre le rejet à l'initialisation et lors des mises à jour, ainsi que la conservation de l'action précédente après rejet. Cette correction de sûreté ne change ni l'action Schur sur des matrices valides, ni les tolérances, ni la qualification physique BFS ; elle ne prétend pas résoudre la stagnation FGMRES.
