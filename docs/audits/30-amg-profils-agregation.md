# FICHE MÉTHODE — Profil de force par niveau pour l’AMG natif à agrégation lissée

**En-tête d’évidence**
- Scope : préconditionnement de systèmes scalaires en volumes finis, CPU série.
- Statut : DRAFT (2026-12-17) ; contrat expérimental pour la PR #1283.
- Base : master `773968906a3b0376588500c9f7b1e3701a3628b5`. Implantation numérique testée : `9e51885015e4f264752ed6cd318a4097148d9e8b`.
- Registre : `docs/validation/CFDX_QUALIFICATION_REGISTRY.json`. Aucun passage de maturité revendiqué.

## 1. Références sources

- P. Vaněk, J. Mandel et M. Brezina, *Algebraic multigrid by smoothed aggregation for second and fourth order elliptic problems*, Computing 56 (1996), DOI [10.1007/BF02238511](https://doi.org/10.1007/BF02238511).
- [PETSc : PCGAMGSetThreshold](https://petsc.org/release/manualpages/PC/PCGAMGSetThreshold/), inspiration du réglage par niveau, sans réutilisation de code.

## 2. Formulation continue

Le préconditionneur ne modifie pas l’équation physique. La preuve ciblée concerne une diffusion–réaction scalaire elliptique : `−div(K grad u) + c u = f`, avec conductivité positive et un ancrage approprié.

## 3. Discrétisation Volume Fini

Le solveur conserve la matrice creuse et le second membre physiques. Au niveau l, le graphe fort existant de CFDX utilise le seuil du profil pour filtrer les voisins candidats. L’agrégation, le lissage du prolongateur et la construction de Galerkin `A_c = P^T A P` restent natifs ; le profil ne modifie pas les coefficients d’origine. La normalisation des lignes garde le mode constant de la prolongation à la précision d’arrondi. Le dernier seuil renseigné est prolongé sur les niveaux suivants.

## 4. Traitement des frontières

Les conditions physiques sont traitées dans l’assembleur existant ; aucune face ou valeur de frontière n’est modifiée par ce réglage. En pression Neumann, la compatibilité du second membre et la jauge restent des obligations indépendantes. La conservation du mode constant par `P` ne suffit pas à valider un cas singulier réel.

## 5. Pièges connus

Un même seuil n’est pas équivalent chez PETSc et CFDX. Changer les valeurs de la matrice peut modifier ses connexions fortes sans modifier son patron CSR ; cette option impose donc une nouvelle construction après modification des coefficients. Le meilleur profil dépend de l’anisotropie. Le profil vide garde le réglage historique. Pour un profil explicite, les pivots de la dernière matrice dense sont contrôlés dès la construction, avec le même critère que le solveur direct. Si cette matrice est refusée, le niveau précédent reste terminal et utilise le lisseur creux borné existant ; la garde `terminal_pivot_backoff()` expose ce choix. Le seuil de pivot n’est pas abaissé. Aucun seuil d’acceptation, préconditionneur par défaut, workflow ou chemin GPU/MPI n’est modifié.

## 6. Ordre de précision attendu et validation exigée

Pas de changement d’ordre de discrétisation ni de critère de convergence. Les preuves locales couvrent le profil historique, le changement de niveaux, le rejet des valeurs/configurations invalides, la conservation de la constante, le résidu physique et l’erreur par rapport à une solution fabriquée. Un cas de pression Neumann avec jauge, 13 824 cellules, exerce un pivot trop petit sur le niveau 16 : le repli garde le niveau 17 et le test exige le résidu du système avant jauge. Les 120 essais de diffusion passent ; voir [détails et coûts](../development/NATIVE_GAMG_PROFILE.md). Avant promotion, vérifier sur matrices de pression et de chaleur natives, puis coût complet et résidus/bilans CFD. Ni MPI ni GPU ne sont qualifiés par ce lot.

## 7. Statut d’implémentation

Implémentation optionnelle pour l’agrégation lissée scalaire. API documentée, résultats CPU synthétiques et contrôles locaux uniquement. Revue, qualification CFD et décision de fusion restent à faire.
