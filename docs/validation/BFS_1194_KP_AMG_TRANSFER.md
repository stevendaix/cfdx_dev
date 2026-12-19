# BFS #1194 — transfert des résultats AMG #1283/#1285 sur le Kp de production

18 décembre 2026. **Vérification algébrique et expérience de solveur
imbriqué**, pas une qualification physique du BFS.

## Motivation, opérateurs et contrat

Les travaux #1283 (ea1f5f69) et #1285 (e2ff5d54) accélèrent l'agrégation
lissée native par profil de force, Chebyshev, MIS-2 et réutilisation des
espaces de travail. Ils n'ont pas qualifié leur transfert au système PCD.
Tester sur les seuls cubes manufacturés ne suffit pas.

Pour la composition PCD expérimentale `-Mp^-1 Fp Kp^-1` (ainsi que la
composition inverse V39), Kp est le Laplacien auxiliaire de pression
discrétisé en volumes finis, avec les conditions de pression auxiliaires
et la jauge réellement choisies par le solveur. Sur le BFS équilibré de
20 540 cellules, le CSR du premier état contient 102 034 coefficients.
Il est symétrique (écart max nul dans les données exportées), diagonal
0,03076 à 2,12085; sommes par ligne de -3,33e-16 à 0,008457.
La conservation de l'opérateur physique et les critères de convergence
U/p/k/omega, la composition de Schur, Fp et ses contrôles ne sont pas
modifiés.

La première campagne de capture V38 fournit la matrice exacte mais des
vecteurs nuls. Le nouvel opt-in `CFDX_PCD_KP_CAPTURE_PREFIX` enregistre
les trois premiers vrais seconds membres et états initiaux Kp, avec
budget indépendant des captures Fp et limite de 25 000 cellules.
`CFDX_BFS_PCD_INNER_TRACE=1` rapporte aussi la préparation de Kp/Fp.
L'expérience native de référence à budget 110 s atteint des actions
Kp acceptées (préparation Kp 97,1 ms, Fp 7,46 ms), mais n'achève pas le
premier système couplé. Le problème n'est pas la seule préparation AMG.

## Rejeu et résultat comparatif

Recompiler le banc `tools/benchmarks/replay_bfs_pcd_kp.cpp` en GCC -O3
avec les sources `hypre_amg.cpp` et les en-têtes de chaque révision
(**#1194 899abd7f**, **#1285 e2ff5d54**; ne pas mélanger les objets).
Définir `CFDX_BFS_SA_PROFILE_API` uniquement pour #1285. UMFPACK utilise
l'adaptateur existant de #1194 et son option de compilation
`CFDX_WITH_UMFPACK`. Rejeu GMRES(40), plafond 100, tolérance 1e-10
(identiques au Kp du commutateur en production). La validation
indépendante accumule le résidu du CSR original en long double et exige
1e-10. Deux vecteurs construits, constant et oscillatoire, ajoutent un
contrôle de solution relative à 1e-7, annoncé comme contrôle
supplémentaire, non comme porte physique existante.
Les trois captures réelles ne possèdent pas de solution exacte connue;
leur validation est uniquement algébrique.

### Vrai Kp — trois RHS, trois répétitions par RHS

| Méthode | Préparation médiane (ms) | Résolution chaude (ms) | Itérations | Résidu vrai max | Contrôles |
| --- | ---: | ---: | --- | ---: | ---: |
| #1194 Native Boomer | 111,77 | 96,51 | 9 | 1,91e-11 | 9/9 |
| #1285 seuil 0,25 + Chebyshev 3 + MIS-2 | 86,46 | 76,39 | 15–16 | 5,66e-11 | 9/9 |
| #1285 idem, terminal 64 | 71,83 | 63,86 | 14–15 | 9,10e-11 | 9/9 |
| #1285 idem, MIS-2 sur deux niveaux | 61,09 | 67,77 | 15 | 9,70e-11 | 9/9 |
| #1194 UMFPACK réutilisé | incluse à froid | 8,10 | direct | 3,45e-13 | 9/9 |

Temps locaux CPU série, hôte partagé, pas une mesure PETSc (ni mesure
du temps total CFD). Les résolutions chaudes utilisent la même hiérarchie
ou la même factorisation et un nouveau RHS. Sur le témoin manufacturé,
UMFPACK requiert 63,35 ms médian pour le premier RHS (préparation comprise),
6,08 ms sur le second; erreur relative maximale 2,91e-12.
La hiérarchie MIS-2 sur deux niveaux diminue la complexité d'opérateur
de 3,40 (Boomer, premier grossier 10 216) à 2,93 (6 018), mais nécessite
davantage d'itérations. Les configurations SA testées réussissent la
porte de résidu sur la solution oscillatoire, pas le contrôle additionnel
de solution 1e-7 (meilleur 1,55e-7, Boomer historique 2,93e-6).
Conserver ces résultats négatifs : pas de promotion du profil SA sur
BFS ni d'assouplissement du seuil additionnel. Cette difficulté n'est pas
une preuve de défaut physique du solveur.

## Intégration ciblée

`pcd_kp_direct_umfpack_experimental=true` est une option bornée
(25 000 cellules, backend UMFPACK déjà optionnel dans #1194). Elle exige
COUPLED/PCD et l'une des deux compositions commutateur; elle est rejetée
sans le backend. Pour la durée du préconditionneur associé à un système
couplé, le contexte possède les facteurs Kp; la factorisation numérique
n'est réutilisée que si le CSR et les coefficients sont identiques.
Le coût froid est inclus dans la première action. Aucun changement de
défaut, aucune dépendance nouvelle obligatoire, aucune substitution
automatique; les contrôles de résidu, statut et qualité de l'inverse Kp
restent actifs. Ce n'est pas une substitution générale à l'AMG pour de
grands problèmes 3D. Ne pas utiliser par défaut sur 397 044 cellules.
La voie SA/MIS-2 de #1285 conserve son développement indépendant;
le transfert à cette branche est piloté par les captures et non par
un cherry-pick d'une PR encore ouverte.

Les empreintes et agrégats des résultats linéaires sont dans
`BFS_1194_KP_AMG_TRANSFER.json`. Les fichiers CFP01 sont régénérables
via les options de capture ci-dessus. La génération du cas équilibré
et les réglages de la matrice réduite sont définis dans
[BFS_1194_REDUCED_MATRIX.md](BFS_1194_REDUCED_MATRIX.md).

## Transfert dans le solveur

- **192 cellules**, même cas PCD commutateur amorti de la matrice réduite,
  avec uniquement l'option directe ajoutée. UMFPACK activé, cible
  couplée 1e-13 comme auparavant. Convergence en 216 itérations, preuve
  V8 vérifiée, continuité 9,48055e-13, plus grand résidu actif U 5,86656e-11.
  Audit indépendant du bilan de masse PASS (pire cellule 2,93721e-10).
  Pas de qualification expérimentale.
- **20 540 cellules**, même cas natif, seul le choix du solveur interne
  Kp diffère. Référence et direct interrompus par la borne de 110 s.
  372 actions Kp acceptées contre 591 actions Kp avec le direct.
  Aucun des deux ne termine le premier système couplé. Les campagnes
  partagent un hôte avec d'autres calculs, et la référence écrit trois
  captures; ces comptes ne constituent pas une mesure contrôlée du
  gain de temps du solveur complet. Le prochain diagnostic doit isoler
  le coût des produits du système couplé et de l'orthogonalisation de
  FGMRES, ainsi que l'évolution du vrai résidu extérieur.
- Le contrôle négatif refuse l'inverse direct Kp sur la composition
  PCD legacy. Le contrôle CLI positif vérifie les actions Kp et les trois
  captures non nulles; le contrôle C++ vérifie leurs budgets indépendants.

Validation locale sur l'exécutable final : 677 tests Python ciblés
réussis, 13 ignorés, 4 contrôles C++ du fichier de capture réussis,
Ruff PASS. Aucune CI distante lourde relancée, aucun seuil numérique
changé; la qualification physique, MPI et GPU restent ouvertes.

### Optional native multifrontal Kp

A separate research flag, `pcd_kp_direct_native_multifrontal_experimental=true`,
selects the native backend for the nested Kp of either commutator action.
It is off by default, mutually exclusive with the external UMFPACK option,
and limited to a serial auxiliary CSR of at most 25,000 rows. The pre-existing
Krylov and UMFPACK paths remain unchanged when this flag is off.

The adapter rebuilds the symbolic analysis on any pattern change and the
numeric factors on any coefficient change. It attempts bounded frontal panels
first and uses the native delayed-pivot path only if that factorization rejects
an unsafe pivot. An uncertain forward-error bound, an inapplicable operator,
or a failure of the original inner residual target is a refusal: no candidate
is published and no implicit switch to another backend takes place. The outer
PCD certificate, momentum, SST and physical criteria remain unchanged.

This is an experimental integration, not qualification of the native direct
solver on the 20,540-cell BFS capture or promotion to the default configuration.

#### Observability and explicit recovery

The native Kp trace identifies input/FP-environment failures, a resource limit,
no admissible pivot, nonfinite arithmetic, an absent forward certificate, and
whether the forward-error or residual budget failed. A finite outward
Euclidean residual bound checks the existing relative L2 target; it does not
replace the independent outer PCD check. An inapplicable result never publishes
the candidate. If the experiment refuses, retain the input capture and reason;
to continue with the established backend, explicitly disable the experimental
flag and replay the unchanged case. No automatic change of backend or tolerance.

One context belongs to a serial nonlinear solve. A subsequent outer iteration
can reuse the symbolic plan only with the same CSR pattern, and numeric factors
only with byte-identical coefficients; the context is not shared across cases.
Timings separate symbolic preparation, numeric factorization, witness,
triangular solve and certification. The reported front payload counts only the
dense numeric buffers, not overall process peak memory.

Local paired observation on the 192-cell fixture, two nonlinear iterations,
same tolerances and diagnostic flags, unoptimized functional binary: three
alternating pairs gave median 5.37 s with the existing iterative Kp and 3.85 s
with the experimental native Kp. Process peak RSS was 20,284 versus 20,328 KiB.
The native runs performed one symbolic and one numeric preparation across both
outer iterations, and accepted all 887 Kp actions; the iterative runs accepted
890. Neither complete case declared physical convergence at the two-iteration
cap. This is not a Release performance claim or a substitute for measuring the
20,540-cell BFS case with the same configurations.


#### Small exact-degree ordering experiment

With the native backend already selected, `pcd_kp_direct_native_multifrontal_minimum_degree_experimental=true`
uses a deterministic degree-bucket elimination order with bounded bitset
scratch (at most 1,024 rows). RCM remains the default. Exceeding the size or
symbolic work cap is a refusal, not an implicit change of ordering. Scaling,
pivot thresholds, certificates and other solver options are unchanged.

On the exact reduced BFS Kp matrices (192 and 768 rows), the factors contained
3,966 → 2,740 and 29,588 → 15,768 entries, respectively, counting the shared
diagonal once. In nine alternating single-CPU local runs the combined
ordering, symbolic plan and numeric factorization medians were approximately
0.165 → 0.174 ms and 1.072 → 0.781 ms in the run with captured nonzero inputs. The peak dense-front payload nevertheless
increased from 4,104 → 21,440 and 14,472 → 105,008 bytes. The external UMFPACK
reference on explicitly constructed CSC(A) had 2,450 and 14,894 entries.
Residuals were checked against the original CSR for 34 right-hand sides per
case and order, including a recorded nonzero right-hand side. The two
production-entry-point runs on 192 cells each accepted all 2,000 nested Kp
actions, but the outer solver stalled at the same reported relative residual
(6.441945e-3). On 768 cells the new path also accepted all 2,000 nested Kp
actions; the outer solve still did not converge. This is not a
full-solve speedup, an overall peak-RSS comparison, or a qualification on
the BFS mesh of 20,540 cells.
