# CFDX — Développement, corrections et qualification

État de départ vérifié le 16 décembre 2026 à 11 h 50 UTC, sur `c8a9ec27cbff3b94423b3a314bf6ad199c9a935b`.
**[Consolidation #1271](https://github.com/stevendaix/cfdx_dev/issues/1271) · [Audit des équations #1269](https://github.com/stevendaix/cfdx_dev/issues/1269) · [Registre des preuves #1207](https://github.com/stevendaix/cfdx_dev/issues/1207)**

Ce fichier donne la photographie et l’ordre de travail, pas un deuxième backlog. Les décisions et reprises opérationnelles restent dans les issues permanentes. Un statut est attaché aux SHA et aux preuves utilisés ; « CI réussie » n’est pas « physiquement qualifié ».

## Situation et critères de sortie

| Indicateur | Situation observée | Cible |
|---|---|---|
| PR / issues ouvertes | 12 PR dont 5 brouillons ; 73 issues | Moins de 5 PR hors recherches longues ; issues triées |
| CI master | [CI standard verte](https://github.com/stevendaix/cfdx_dev/actions/runs/49696564878) au SHA ci-dessus | Standard et validation totale verts |
| Distance à la paroi | [8/9 méthodes N128 passent sur l’intégration #1194](https://github.com/stevendaix/cfdx_dev/actions/runs/49735728638) ; AD signé bloqué | Origine corrigée ; N64/N128/N256 selon le protocole et les seuils existants |
| Audit des équations | Couverture globale non consolidée | 22/22 lots avec statut, preuves et anomalies tracées |
| BFS / canal turbulent SST | Non qualifiés | Bilans, résidus et références physiques comparables |
| CI interne | Préflight sur #1275 ; persistance et équivalence de couverture non démontrées | Niveaux 0–3 reproductibles sur environnement interne |
| Performance | Pas de baseline commune validée | ×2 puis ×5, ×10 exploratoire ; précision physique et maillage constants |

## Priorités et file

**P0 :** stabiliser master, traiter l’AD signé et auditer systématiquement les opérateurs. **P1 en parallèle :** solveurs, SST/physique et performance. **P2 :** Lean, RAG, modèles, ergonomie et industrialisation. Pas de nouvelle file ni d’attente séquentielle entre les phases, mais les fusions, elles, se font une par une.

| Vague | PR et prochain point de décision |
|---|---|
| 1 — Infrastructure | [#1275](https://github.com/stevendaix/cfdx_dev/pull/1275) CI interne : vérifier le dernier HEAD et la qualification locale des profils, puis sortir du brouillon ; [#1273](https://github.com/stevendaix/cfdx_dev/pull/1273) recherche fédérée : contrôles courants verts au HEAD testé, revue propriétaire du workflow et validation totale non acquises ; [#1274](https://github.com/stevendaix/cfdx_dev/pull/1274) historique : pré-commit, History et Release verts au HEAD testé, DebugSanitizers à vérifier, revue workflow et brouillon |
| 2 — Corrections | [#1261](https://github.com/stevendaix/cfdx_dev/pull/1261) certification du noyau ; [#1251](https://github.com/stevendaix/cfdx_dev/pull/1251) échelle AMG ; [#1258](https://github.com/stevendaix/cfdx_dev/pull/1258) conservation CHT ; [#1270](https://github.com/stevendaix/cfdx_dev/pull/1270) robustesse SST. Réutiliser les oracles courts et isoler la panne partagée N128 sans la déclarer exempte de qualification |
| 3 — Déblocage | [#1267](https://github.com/stevendaix/cfdx_dev/pull/1267) trace AD dense ; [#1236](https://github.com/stevendaix/cfdx_dev/pull/1236) CSR / requalification ; [#1233](https://github.com/stevendaix/cfdx_dev/pull/1233) AMG et preuves. Les diagnostics peuvent avancer avant la fusion de corrections indépendantes |
| 4 — Physique | [#1240](https://github.com/stevendaix/cfdx_dev/pull/1240) canal turbulent ; [#1194](https://github.com/stevendaix/cfdx_dev/pull/1194) BFS. Ne pas promouvoir SST avant comparaison valide et bilans physiques |

Cocher dans #1271 seulement après correction, qualification, revue et fusion. Reprendre le master et les deux SHA après chaque fusion. Ne pas affaiblir un contrôle, contourner les règles de revue ou considérer un job ignoré comme vert.

## Cinq chantiers à reprendre dès maintenant

1. **AD signé (#946 / #1267 / #1236).** Sur la trace dense N128, le résidu alterne entre 0,58268014 et 1,02412278 ; le lieu du pire point revient sur six échantillons, sans preuve de cycle du champ complet. Les pires lignes ne sont pas coupées et leur gradient reste loin du garde de normalisation. Prochain livrable : témoin natif court à indices fixes, jacobienne locale de l’itération sur les deux phases, analyse de stabilité, puis petit cas manufacturé orthogonal et coupé. Audit continu/discret et comparaison Eikonal/Godunov ; garder les formulations et critères distincts. Aucune augmentation de budget ou sous-relaxation ne remplace la preuve.
2. **Corrections #1261, #1251, #1258, #1270.** Préparer des validations de tête exactes et des contre-exemples minimaux en parallèle. Concentrer les campagnes longues sur des hypothèses différentes, pas des duplications. Passer par la consolidation pour les fusions.
3. **CI interne #1275.** Lier l’évidence au commit/compilateur et refuser le tout-ignoré ; mesurer hits, coûts à froid/à chaud, temps de queue et coût d’une qualification équivalente. Niveaux 0 format/analyse, 1 unitaires, 2 compilation et régressions, 3 Release/sanitizers/ciblé ; physique complète et HPC à la demande ou planifiés. Garder les workflows obligatoires en place.
4. **Audit mathématique #1269.** Garder une micro-PR audit à la fois, sans dupliquer les branches propriétaires. Livrer un témoin RED/GREEN réellement exécuté (ou une réfutation reproductible), un correctif de production si démontré et le lien de la preuve dans #1207. Séparer preuve formelle, test numérique et qualification.
5. **SST #1240 / #1194.** D’abord le contrat expérimental et les bilans natifs. Pour BFS, la parité CFDX/OpenFOAM exige maillage, Re_h, frontières, critères et métriques identiques ; le cas nominal ≈36 000 n’est pas l’essai à 37 500. Sur les petites reprises, le bilan global ne remplace pas le maximum local. Pour le canal, distinguer écoulement ouvert en développement et DNS pleinement établi. Comparer profils, frottement, y+, Reτ/recollement et flux signés ; trois maillages quand une étude de convergence l’exige.

## Couverture de l’audit

| Lot | Opérateur | Priorité |
|---|---|---|
| A01 | Géométrie, volumes et surfaces | P0 |
| A02 | Gradients Green–Gauss / LSQ | P0 |
| A03 | Interpolation et champ aux faces | P0 |
| A04 | Diffusion orthogonale / non orthogonale | P0 |
| A05 | Convection et limiteurs | P0 |
| A06 | Conservation de la masse | P0 |
| A07 | Quantité de mouvement | P0 |
| A08 | Viscosité variable et tenseur visqueux | P0 |
| A09 | Pression et Rhie–Chow | P0 |
| A10 | Conditions aux limites | P0 |
| A11 | Intégration temporelle | P1 |
| A12 | Énergie et conduction | P1 |
| A13 | Couplage CHT | P1 |
| A14 | Rayonnement | P1 |
| A15 | Flottabilité / Boussinesq | P1 |
| A16 | Distance à la paroi | P0 |
| A17 | RANS | P1 |
| A18 | LES / hybrides | P2 |
| A19 | Algèbre linéaire et préconditionnement | P0 |
| A20 | Convergence non linéaire | P0 |
| A21 | Restart et conservation des états | P1 |
| A22 | Conservation aux interfaces MPI | P1 |

Chaque fiche garde hypothèses, équations continues et discrètes, chemins C++, oracles, cas limites et statut. Le tableau n’attribue aucun PASS sans fiche et preuve au SHA évalué.

## Qualification et performance : contrat commun

- Solveurs : CG, GMRES/FGMRES, BiCGStab, AMG, Line-AMG, MGR, PCD, LSC/BFBT, Braess–Sarazin, Vanka, AL et FieldSplit. Tester sur SPD, non symétriques, singuliers, mal conditionnés, anisotropes et matrices CFDX réelles. Rapporter résidu vrai, setup, temps solveur, total et mémoire.
- Physique : Poiseuille, Couette, Taylor–Green, Ghia, BFS, canal turbulent, plaque plane, NACA laminaire/turbulent, convection naturelle, canal chauffé, CHT, rayonnement. Fixer les critères et les références avant calcul ; ne pas assimiler un build ou un calcul terminé à une validation.
- Performance : CSR symbolique/numérique, structures et AMG réutilisés, solves internes Schur/PCD, métriques/gradients, allocations et mémoire, SIMD/OpenMP/MPI. Précision mixte et GPU sont des pistes à certifier, pas des gains mesurés. Comparer coût total à précision et configuration identiques.
- Recherche : Lean et RAG produisent hypothèses, références vérifiées, démonstrations et tests de conformité C++. Ne pas introduire de modèle non qualifié par substitution de critère.

**Cadence de travail indicative, à réviser selon les résultats :** semaines 1–3 stabilisation et témoins ; 4–6 audit et solveurs ; 7–9 campagnes physiques appariées ; 10–12 requalification et mesure des optimisations. Chaque session doit livrer code, test réellement exécuté, fusion vérifiée, résultat reproductible ou preuve nouvelle ; une simple consultation de GitHub ne compte pas.

## Checkpoint 12 h UTC — 16 décembre 2026

- **File :** 12 PR dont cinq brouillons, aucun changement de master ; aucune case de fusion cochée.
- **Vague 1 :** #1273 (HEAD `9249c689`) et #1274 (`e3bd046e`) ont Release et DebugSanitizers verts ; #1274 reste en brouillon. #1273 attend la revue propriétaire du workflow et la validation totale, ignorée sur le run observé. Sur #1275 (`ef64fb79`), pré-commit et Release verts après activation du cache sur tous les profils natifs ; DebugSanitizers en cours.
- **Paroi :** #1267 a un correctif diagnostic local (30 erreurs de provenance corrigées, 4 096 rejeux numériques inchangés) ; validation du garde complet avant publication. Le défaut d’oscillation signé reste ouvert et n’est pas assimilé à cette correction.
- **SST/BFS :** [témoin des deux faces internes et défaut de bilan local](https://github.com/stevendaix/cfdx_dev/pull/1194#issuecomment-7769703615) ajouté à #1194. Sept tests d’export, aucun calcul TH03 relancé. La qualification physique n’est pas acquise.

## Décisions guidées par les mesures — 16 décembre 2026

Pour chaque optimisation, garder **témoin + SHA → résultat de départ → changement isolé → mesure et oracle → décision**. Mesurer à configuration identique ; un résultat global, un microbenchmark et un résultat physique restent trois preuves différentes. Ne pas relancer une campagne lorsque ses entrées ou hypothèses n’ont pas changé.

| Piste | Mesure ou preuve | Décision et prochaine vérification |
|---|---|---|
| #1267 — Provenance de la trace | Sur le HEAD exact `dca74f47`, correctif local : 30 erreurs → 0 ; 4 096 résultats numériques identiques. Garde natif, quatre tests de fumée, test de distance 1/1 et binaire de benchmark construits localement avec MPI et HDF5. | Correctif prêt localement. Pas de push isolé : le label de validation totale relancerait une campagne lourde alors que l’oscillation physique n’a pas changé. Aucun contrôle supprimé. |
| TH03 — Profil existant | Dans la tentative regradée arrêtée, l’assemblage scalaire représente environ **1 831 s sur 3 615 s** jusqu’à l’arrêt, hors conclusion sur le temps à solution. [Trace et périmètre](https://github.com/stevendaix/cfdx_dev/pull/1194#issuecomment-7763445632). | Tester la réutilisation de structures sur un même maillage et des états appariés. Comparer les coefficients, flux et historiques de résidus, puis mesurer le temps à précision identique. Ce profil seul ne valide aucun gain sur TH03. |
| #1275 — CI locale | Les profils Release, DebugSanitizers et ciblé appellent le cache optionnel ; le banc CMake vérifie le passage par le lanceur. Aucun gain de temps réel encore mesuré. | Mesurer hits/miss, temps à froid et à chaud, coûts totaux et rejets ; ne pas compter les durées des tests comme la durée du job. |
| #1194 — Résidus et conservation | Sur les petits checkpoints, un bilan signé global peut passer avec défaut local élevé ; les deux mesures sont nécessaires. | Garder les seuils, distinguer la pire cellule absolue de la pire relative dans l’export avant de choisir une correction du solveur. Pas de promotion physique. |

## Checkpoint 12 h 30 UTC — 16 décembre 2026

- **CI locale #1275 :** microbanc Release de neuf unités C++, répertoire neuf à chaque SHA. Trois passes avec cache chaud, trois avec cache désactivé : médiane totale **0,896 → 0,344 s** ; 27 objets réutilisés et binaires identiques. Une modification fautive du code force une recompilation et laisse le vrai test rouge. Ce résultat valide le mécanisme de cache, pas un gain mesuré sur CFDX complet.
- **Assemblage :** réutiliser seulement les buffers en plus du graphe CSR ne donne pas de gain robuste sur un témoin natif de 1 024 cellules (298,91 → 296,30 µs ; 7 séries sur 12 plus rapides, 60 comparaisons bit-identiques). L’opérateur numérique SST change quand flux, diffusion ou pseudo-temps changent, même si le graphe reste le même. Ne pas mettre les coefficients en cache à partir de la seule topologie.
- **Vague 1 :** #1274 a désormais aussi DebugSanitizers vert au SHA testé ; il reste en brouillon. DebugSanitizers #1275 reste en cours. Aucun merge ni nouvelle campagne physique.

## Checkpoint 13 h UTC — 16 décembre 2026

- **CI locale #1275 :** [Release et DebugSanitizers verts](https://github.com/stevendaix/cfdx_dev/actions/runs/49789413521) sur le HEAD `ef64fb79`, intégré en `49889c5b`. Total ignoré ; brouillon. Le build sanitizers a pris **50 min 33 s** sur ce run, contre un délai local par défaut de 30 min. Un correctif local relève le délai de ce seul profil et journalise la limite ; **13 tests passent**, dont l'échec réel par dépassement d'un délai explicite. Aucun seuil solveur ni workflow modifié. À grouper lors du prochain push utile, pas de relance dédiée.
- **Paroi #1267 :** l'instrumentation locale enregistre l'état juste avant la mise à jour des cellules suivies. Sur master, rejeu exact de **240 visites** N12/N16, sans changement des champs ni des verdicts. Intégration dans le diagnostic #1267 en cours ; pas de nouvelle campagne N128 ni de preuve de convergence.
- **Assemblage #1236 :** sur un substitut natif de 1 024 cellules, **479 → 298 µs** par assemblage avec graphe CSR réutilisé (12/12 séries plus rapides, 120 comparaisons bit à bit). Ajouter les buffers réduit le volume alloué mais ne rend pas le calcul plus rapide sur ce banc. Prochaine mesure : graphe seul, même état TH03 et mêmes bilans, avant toute extrapolation au solveur complet.
- **File :** master inchangé, 12 PR dont cinq brouillons, aucune fusion ni validation physique nouvelle.

## Checkpoint 13 h 30 UTC — 16 décembre 2026

- **Distance à la paroi #1267 :** les deux diagnostics sont combinés localement sur la branche exacte (arbre `3f5f4788`). Pre-commit et tests CMake ciblés verts en Release avec HDF5, sans MPI sur cette passe. Sur N12/N16, 240 captures, 228 liens entre deux mises à jour d’une même cellule et 546 lectures de voisins déjà observés sont cohérents bit à bit. Le contrôle rejette notamment un voisin modifié, un ordre inversé et une fenêtre incomplète. Aucun champ ni résidu du solveur modifié.
- **Stabilité locale :** 1 208 dérivées libres confrontées à des différences finies sur ces mêmes visites. Normes maximales de ligne 0,9394 (N12) et 0,9719 (N16) : aucune amplification locale observée sur ces petits témoins. Les six cellules à relever dans le cas N128 ne forment que trois paires adjacentes : une capture permettra de contrôler leur cycle local, pas de conclure sur le spectre du domaine entier. Pas de relance N128 avant revalidation de l’instrumentation et choix explicite du témoin.
- **BFS #1194 :** à la sortie, l’oracle qui confond pression statique et pression modifiée SST signalait 48 signes incompatibles sur 2 832 observations ; la représentation native, au bon stade de calcul, les ramène à zéro. C’est une correction de diagnostic, pas un nouveau résultat physique. Au ressaut, mesurer séparément vitesse interpolée et correction de pression plutôt que retirer cette dernière.
- **File :** master inchangé, 12 PR dont cinq brouillons. Aucun changement de seuil, fusion ou nouvelle campagne.

## Checkpoint 14 h UTC — 16 décembre 2026

- **#1267 :** l’arbre combiné `3f5f4788` passe aussi le pré-commit, les quatre tests rapides et le test ciblé de distance avec MPI et HDF5 activés. Les six fichiers de trace N6/N12/N16 restent identiques octet pour octet. Ce n’est ni un test MPI multi-rang ni une validation N128.
- **#1194 :** la sonde bornée avant SST sépare les contributions au flux. Sur six états archivés et deux géométries, les **9 576 valeurs de flux** sont identiques bit à bit entre le code non instrumenté et la sonde activée ou désactivée. Le coefficient de réponse a été construit pour le test : la prochaine comparaison doit employer celui d’un vrai pas du solveur. Pas de conclusion physique.
- **File :** master inchangé, 12 PR dont cinq brouillons. Aucune fusion, aucun seuil changé, aucune nouvelle campagne lourde.

## Checkpoint 14 h 30 UTC — 16 décembre 2026

- **Paroi #1267 :** intégration locale exacte sur master `c8a9ec27`, arbre instrumenté `ce5d127c`. Build MPI+HDF5, pré-commit, cinq tests et six CSV courts vérifiés. Pour N128, le dernier calcul signé seul a occupé **2 h 28 min 54 s** ([run de référence](https://github.com/stevendaix/cfdx_dev/actions/runs/49470193080/job/152299685000)). Les profils GitHub existants ne combinent pas le cas signé N128 seul et la capture voulue. Préparer un calcul isolé avec conservation des résultats, sans relancer la validation totale. L’ordre réel de visite peut inverser le signe d’un couplage mesuré sur un témoin synthétique ; tester les trois paires N128 dans leur ordre réel, sans présumer la cause.
- **BFS #1194 :** sur le banc natif de 192 cellules, la sonde ne modifie aucun des 29 fichiers comparés entre variantes. À la cellule 0, figer le gradient à sa valeur d’assemblage donne un bilan près de l’arrondi ; sa réévaluation explique les deux écarts observés, **+0,00583 et −0,02922 kg/s**. Enlever la compensation laisse un écart : piste écartée. Tester une formulation cohérente entre l’équation assemblée et le flux retourné. Le résultat ne qualifie pas TH03 complet.
- **Performance #1236 :** sur le maillage TH03 de 20 540 cellules, avec coefficients fabriqués, le graphe s’amortit dès le premier assemblage : **−28,8 % en amont et −15,8 % en ordre 2**, construction de la géométrie comprise. 35 tests natifs et 16 opérateurs identiques bit à bit. Avant activation, rejouer les vrais arguments de transport k/ω et vérifier les mêmes décisions d’acceptation ; aucun gain à convergence affirmé.
- **File :** master inchangé, 12 PR dont cinq brouillons, ni fusion ni seuil changé.

## Checkpoint 15 h UTC — 16 décembre 2026

- **BFS #1194 — candidat numérique, pas un correctif intégré :** sur deux systèmes monolithiques figés (192 cellules, 768 inconnues), ajouter la réponse du gradient à la continuité ramène le défaut maximal de masse de **5,83×10⁻³ et 2,92×10⁻² à moins de 6×10⁻¹⁶ kg/s**, flux recalculés en C++, mêmes bords. Résidu relatif vrai inférieur à 2,1×10⁻¹⁵, quantité de mouvement vérifiée sur le système corrigé. Les coefficients non nuls passent de 5 438 à 6 086 (+11,9 %). Mais l’écart de vitesse dépasse 100 m/s sur le second état : il faut encore vérifier une trajectoire enchaînée, le coût itératif et les grandeurs physiques. Corriger la pression seule est écarté : la quantité de mouvement se dégrade.
- **Paroi #1267 — post-traitement prêt sur témoins :** 280 visites natives N12/N16 rejouées exactement dans leur ordre ; 210 changeraient avec des voisins périmés. À ordre de balayage égal, remplacer les voisins extérieurs change davantage la paire que remplacer son état dans 448/448 comparaisons courtes. Ces comparaisons se recouvrent ; elles ne prouvent pas la cause du cycle N128. Mesurer ces deux contributions séparément sur les trois paires du futur relevé.
- **File :** master inchangé, 12 PR dont cinq brouillons, aucun nouveau calcul long ni seuil modifié.

## Checkpoint 15 h 30 UTC — 16 décembre 2026

- **BFS #1194 — prototype non retenu :** sur quatre pas réellement enchaînés, LSC et BlockLocal valident 8/8 résolutions linéaires et le défaut de masse au pas 4 tombe de 5,27×10⁻³ à moins de 3,14×10⁻¹⁴ kg/s. Mais les résidus de turbulence augmentent, la vitesse diffère jusqu’à 183,6 m/s et les deux calculs courts ralentissent de 7 à 9 %. BFBT n’achève pas le premier pas en 45 s au lieu de quatre pas en 5,8 s pour le témoin. Tester la séparation entre opérateur corrigé et préconditionneur avant toute adoption.
- **Certification GMRES :** sur le code natif exact #1194, une matrice à deux lignes reproduit indépendamment **10 faux succès sur 25 cas**, par annulation en FP64. Le résidu affiché est zéro, le résidu exact vaut 1,82×10⁻¹² pour un seuil inchangé de 10⁻¹². Les 15 témoins dans la tolérance sont préservés par le contrôle indépendant. Cela n’établit pas de faux succès du solveur externe du BFS.
- **Paroi N64 :** pilote signé sur l’intégration locale exacte, **60 balayages, résidu 5,12×10⁻⁹**, mais **8 736 violations de monotonie** demeurent. Activer la trace ne change aucune des 46 mesures hors temps ni le CSV historique. Les 72 mises à jour de paires sont rejouées exactement. Le seuil de convergence ne doit donc pas être confondu avec la qualification de la monotonie. N128 non relancé.
- **Lean et oracles :** cinq lemmes vérifiés et 162 792 contrôles de flux sur le petit maillage TH03. Le correctif local d’un oracle partagé rétablit la priorité de la trace de pression prescrite dans un cas de bord manufacturé ; 87 tests SST passent. Ce défaut de diagnostic n’explique pas le blocage BFS courant.
- **File :** master inchangé, 12 PR dont cinq brouillons, aucune fusion ni validation physique nouvelle.

## Checkpoint 16 h UTC — 16 décembre 2026

- **BFS #1194 — boucle d’amélioration :** sur le témoin natif réduit de 192 cellules au SHA `3f07d78470c5701599ea7b08f355219fc14d7c8f`, reconstruire le préconditionneur BFBT à partir du bloc avant correction, à chaque état, rend possibles quatre pas du système corrigé. Les quatre résidus relatifs externes vérifiés sont ≤ 9,77×10⁻¹³ au seuil inchangé de 10⁻¹². Au pas 4, défaut maximal de masse de 5,27×10⁻³ à 3,78×10⁻¹⁶ kg/s ; temps Krylov 674→416 ms, **temps total 5,182→5,913 s (+14 %)**, et résidus k et ω moins bons. **Non retenu**. Six témoins internes GMRES ont été archivés et 48 rejeux natifs correspondent ; un faux succès est reproduit aussi avec l’opérateur d’origine. Recertifier le solveur interne séparément, sans conclure sur l’externe.
- **Nouvelle tête #1194** `6a932cb7b04430a7c3cf9cff480503d8ed45241d` : [campagne native/regradée](https://github.com/stevendaix/cfdx_dev/actions/runs/49836591604), déjà lancée. Le natif compile mais échoue aux contrôles de maillage (2 407 cellules sous le seuil du déterminant) ; pas de comparaison physique réussie. Regradé en cours au relevé. Pas de relance. Le comparateur LDV est un diagnostic, pas un certificat.
- **Paroi N64 :** le rejeu complet localise les 8 736 inversions : 3 984 vers les arêtes prescrites, 4 728 vers les coins prescrits et 24 entre deux cellules actives en première couche près des coins. Aucune dans les zones planaires ou plus profondes. Masquer les liens vers l’extérieur ne corrige donc pas le stencil. N128 non relancé.
- **File :** master `c8a9ec27cbff3b94423b3a314bf6ad199c9a935b` inchangé, 12 PR dont cinq brouillons. Aucune fusion, aucun seuil modifié.

### Complément de validation locale — 16 h 06 UTC

- **Reprise de diagnostic AD signé :** sur l’intégration instrumentée `ce5d127c1cf7d5d0062efe08ce45811e7911e0f8`, 14 interruptions forcées de N12 à N64 reproduisent bit pour bit le champ à 300 736 valeurs au total, les 244 visites et les sorties numériques, y compris un cas restant en échec. La perte du sens de balayage après un arrêt impair altère le résidu et quatre visites sur 20. Le prototype refuse 19 fichiers corrompus. En N64, 1,53 s en continu contre 2,85 s avec quatre reprises et synchronisations disque. C’est une piste de robustesse, pas d’accélération : persistance du serveur et N128 à vérifier.
- **GMRES/FGMRES, recertification locale :** au HEAD `6a932cb7b04430a7c3cf9cff480503d8ed45241d`, le garde-fou exact refuse les trois faux succès dans les six témoins internes rejoués, sans modifier la solution ni le nombre d’itérations. Les 10 faux succès synthétiques sont aussi refusés et les 15 vrais conservés. Surcoût médian de +8,8 % à +17,1 % sur les petits systèmes instrumentés, pas de mesure globale. Une reprise dans le budget existant sauve deux appels internes sur trois, mais pas BFBT direct. **Prototype à optimiser et à éprouver dans le solveur imbriqué, non retenu en production.**
- **Comparateur LDV #1194 :** un en-tête CSV ambigu pouvait faire apparaître un état non convergé comme convergé dans le diagnostic, sans modifier le drapeau de qualification. Le correctif local rejette trois formats ambigus ; 12 tests ciblés et le pré-commit passent. Sur 20 480 lignes synthétiques, diagnostic identique sur les 112 points. Médianes 103,53→91,78 ms avec plages recouvrantes, sans conclusion de gain solveur. Pas de push pendant les campagnes actives.

## Checkpoint 16 h 30 UTC — 16 décembre 2026

- **Robustesse, reprise N64 sur le même hôte :** quatre arrêts brutaux du processus qui écrit le diagnostic. Avant publication complète, le dernier état validé au balayage 36 est repris ; après publication synchronisée sur disque, c’est le balayage 37. Dans les quatre cas, un nouveau processus de calcul restitue le champ et les traces à l’identique. Quatre familles de manifestes absents, ambigus ou périmés sont rejetées. Prototype local sur `ce5d127c`, pas de preuve de reprise après panne de l’hôte et pas de qualification N128.
- **#1194 `6a932cb7` :** dans la [validation totale déjà engagée](https://github.com/stevendaix/cfdx_dev/actions/runs/49836591116), les huit méthodes N128 hors AD signé passent ; l’AD signé est encore en cours au relevé, ainsi que plusieurs autres lots. La [qualification sur maillage regradé](https://github.com/stevendaix/cfdx_dev/actions/runs/49836591604) continue. Pas de relance, aucun remplacement de témoin ni seuil modifié.

- **GMRES/FGMRES, optimisation mesurée du contrôle exact :** sur six matrices internes archivées, au SHA `6a932cb7b04430a7c3cf9cff480503d8ed45241d`, un calcul entier compact quand les bornes le permettent, avec repli exact dans les autres cas, conserve les mêmes décisions et itérés. Les trois faux succès réels restent refusés. Aucun écart sur 16 672 décisions indépendantes. Le contrôle seul passe de 62–70 à 15–18 µs (96/96 paires plus rapides). Sur trois résolutions courtes, le surcoût par rapport au solveur sans contrôle passe de 12–16 % à 2–4 %, au seuil inchangé. Pré-commit et 38 tests GMRES/FGMRES passent. **Retenu pour le banc local**, à éprouver dans le solveur imbriqué. Pas de gain global CFDX mesuré, pas de qualification physique ni de publication.

## Checkpoint 17 h UTC — 16 décembre 2026

- **BFS #1194, SHA `6a932cb7b04430a7c3cf9cff480503d8ed45241d` :** les deux essais de [la campagne](https://github.com/stevendaix/cfdx_dev/actions/runs/49836591604) sont terminés et non qualifiés. Le maillage natif échoue au contrôle. Sur le regradé, le contrôle étendu échoue encore et CFDX est arrêté après 3 615 s. OpenFOAM termine ses 2 000 pas en 45 s sans certificat non linéaire : **pas de rapport de vitesse comparable**. Le contrat physique (Reynolds, entrée, traitement de paroi et discrétisation) reste non apparié.
- **Profil mesuré, pas un résultat de convergence :** les 232 lots de l’artefact regradé reproduisent exactement le rapport, dont 118 784 assemblages scalaires pour 1 806,47 s. Environ la moitié du temps écoulé ; les phases de résolution et de préconditionnement peuvent se recouvrir, sans addition. Le journal annonce l’entrée dans le premier pas sans mesure de pas validé. L’archive contient l’état initial, pas les coefficients effectifs par assemblage. Prochain comparatif : capturer ces entrées sur un petit nombre de vrais pas et rejouer à champs, flux et critères identiques.
- **Garde-fou du rapport :** le correctif local interdit d’afficher un délai jusqu’à qualification physique sans certificat non linéaire. Les 51 tests ciblés et les hooks passent ; le rapport de l’essai réel reste identique. Aucun push de code, aucun changement de seuil. Le N128 signé reste déjà en cours dans [la validation totale](https://github.com/stevendaix/cfdx_dev/actions/runs/49836591116) ; huit autres méthodes fines passent.

### Complément de validation locale — 17 h 07 UTC

- **Paroi N64 :** les 24 paires actives inversées près des coins admettent chacune deux solutions avec les mêmes voisins gelés et les mêmes distances extérieures. Le premier sens de balayage suffit à passer de la branche inversée à la branche ordonnée, avec résidu local ≤ 3,3×10⁻¹⁴. Les deux racines sont confirmées par encadrement rationnel. Substituer les solutions ordonnées dégrade 144 équations voisines (défaut jusqu’à 0,0151). Lorsqu’on recouple ces voisines, puis sur onze tailles de bloc jusqu’à 52 232 cellules actives, les inversions reviennent malgré le faible résidu. **Le changement de sens ou de racine n’est pas un correctif.** Étudier la compatibilité du stencil avec le bord ; aucun lien causal N128 établi.
- **CSR sur une trajectoire SST réduite :** 240 assemblages natifs sur 528 cellules, deux pas et deux lois de diffusion murale, au HEAD #1194. Le graphe réutilisé conserve explicitement la relaxation : coefficients, seconds membres et champs finaux sont identiques bit à bit. Sur 24 comparaisons courtes avec capture désactivée, temps réduit de 21,8 % / 20,6 % selon la variante (23 paires sur 24). Les cas restent non convergés ; **pas d’extrapolation au maillage complet**. À requalifier avec les entrées SST réelles sur le grand maillage.
- **GMRES/FGMRES :** la reprise native à partir du défaut recalculé sauve deux des trois appels internes en échec, LSC (7+8 itérations) et BFBT décalé (7+7), au seuil et budget d’origine. BFBT direct ne passe pas après 1 033+967 et conserve son ancien état. La base est reconstruite et le préconditionneur continue sans redémarrage de son état. C’est un prototype opt-in ; aucun gain global, aucune fusion ni promotion physique.

### Relecture BFS/SST sur le même maillage réduit — 17 h 30 UTC

- **[Campagne archivée](https://github.com/stevendaix/cfdx_dev/actions/runs/49836591188)** : HEAD #1194 `6a932cb7`, intégration sur `c8a9ec27` à `2982555f`. Les neuf tableaux HDF5 de géométrie/connectivité sont identiques sur les quatre variantes (192 cellules). SIMPLE et SIMPLE+V41 épuisent les 1 500 itérations sans converger : historique, champs et flux bit-identiques ; aucun sauvetage V41 committé. Temps mur 1 772,8 s / 1 772,2 s (une observation, aucun gain établi). SST représente 99,5 % du temps cumulé des pas, sur ce seul maillage.
- **PCD :** les deux variantes ne sont pas arrêtées au préflight mais par FGMRES dès le premier pas : 2 000 itérations, résidus relatifs 0,005982 (historique) et 0,006442 (commutateur). Le diagnostic masquait cette cause. Correctif local : 5 tests reproduisent l’erreur, 47 passent sur la branche et sur l’intégration ; les deux logs réels sont reclassés, les deux témoins SIMPLE restent identiques. Les critères et verdicts physiques sont inchangés. **Décision :** garder le diagnostic corrigé pour la revue, pas de promotion V41/PCD ; analyser le premier système PCD et sa continuité avant toute relance lourde.

### Deux incompatibilités à traiter avant de relancer

- **Distance signée sur le cube N128 (#1267, `dca74f47`).** Sur le cube uniforme et avec les ancrages géométriques du banc, une preuve en arithmétique entière couvre 1 712 880 rangées actives non coupées. Le transport signé est majoré par Godunov au même champ ; l’encadrement par une sous-solution et le principe du maximum imposent **au moins 46 392 inversions** vers les arêtes et coins extérieurs pour un résidu signé ≤ 10⁻⁸. Le champ sans inversion force un résidu > 0,01904. La borne relative L2 au faible résidu est ≥ 3,1804754 %. Le vérificateur a été rejoué sur N16/N32/N64/N128 et refuse trois certificats corrompus. **Portée :** incompatibilité du stencil et de cet ancrage avec la monotonie, pas preuve d’impossibilité de la convergence résiduelle seule ni cause établie du cycle. Prochain essai : reformulation monotone sur le cube et témoins plans, avec le stencil signé conservé comme contrôle distinct.
- **Entrée SST du banc réduit CMP32-Pitot (#1194, `6a932cb7`).** À x/H = −4, le banc impose k = 0,00109 m²/s². Sur les 17 points LDV [AGARD](https://torroja.dmt.upm.es/turbdata/agard/docs/AGARD-AR-345.pdf#page=206) recoupés avec [l’archive NASA/TMR](https://tmbwg.github.io/turbmodels/bradshaw.html), k doit être au moins égal à (u′² + v′²)/2, sans supposer la composante non mesurée. Même en diminuant les deux variances de 12 %, cette borne est **489 à 6 199 fois** la valeur imposée sur les 17 points. **Décision :** ne pas présenter cette entrée comme appariée aux contraintes LDV ; reconstruire k et ω ou un précurseur ensemble, avec incertitude et contrôle de la viscosité turbulente. Ce n’est ni une qualification physique, ni une cause démontrée du décrochage. Aucun réglage de production changé.

### Contrôles de décision — 18 h UTC

- **Paroi / recherche Lean :** huit théorèmes compilés sous Lean 4.19 (redémontrés à partir du fichier archivé) relient la majoration de l’advection signée, la comparaison au point de défaut maximal et les inégalités entières à la borne N128 > 0,01904351 sans inversion. Le décompte sur le maillage reste vérifié séparément en Python ; ce n’est ni une preuve FP64 ni une preuve du cycle. En N16/N32, une fermeture sortante expérimentale supprime les 24/816 inversions à opérateur intérieur Godunov identique et γ/h = 0,08. En N32, L2 se dégrade de 5,96 % à 7,87 % et le résidu remonte à 0,691 si on rétablit les ancrages d’origine : **fermeture rejetée comme correctif**.
- **SST #1194, CMP32-Pitot `6a932cb7` :** indépendamment du choix de k, garder k/(ων) = 0,009 ne permet de reproduire le cisaillement d’aucun des 17 points LDV sous l’hypothèse localement parallèle. Dix points ont le bon signe du gradient ; ils exigeraient νt/ν ≈ 33–119 (avec ±12 % de sensibilité sur les mesures ; jusqu’à 141 selon le côté d’interpolation d’un nœud). Sept points échouent par pente nulle ou signe. L’estimation de la dérivée longitudinale change le diagnostic du cœur. **Décision :** comparer un précurseur 2D et vérifier les gradients ; ni couple uniforme ni profil unique établi.
- **Contrôle thermique/rayonnement :** sur `c8a9ec27` et #1258 `a182aeaa`, le rapport acceptait une sortie zéro avec diagnostics mais sans résumé de tests fiable (six faux verts synthétiques). Correctif local : résumé unique, non vide et cohérent avec les cas déclarés. Sept tests et pre-commit passent ; le rejeu de [l’archive](https://github.com/stevendaix/cfdx_dev/actions/runs/49836591116/artifacts/17023730461) conserve les 52 résultats des 7 suites. Aucun changement de seuil, de verdict physique, ni lancement de CI.

### Validation totale #1194 terminée — 18 h 30 UTC

- [La validation totale du HEAD `6a932cb7`](https://github.com/stevendaix/cfdx_dev/actions/runs/49836591116) échoue uniquement sur la distance advection–diffusion signée N128 : 64 000 balayages, résidu 1,02412278175 (seuil 10⁻⁸), 50 064 inversions. Les huit autres méthodes fines, les quatre lots longs, Release et DebugSanitizers passent. Pas de fusion ni de qualification physique.
- **Décision fondée sur trois traces :** les 16 000 enregistrements (un tous les quatre balayages) sont bit à bit identiques entre `6a932cb7`, l’ancien #1194 `3f07d784` et #1236 `f242895d`. Les 46 champs non chronométriques du bilan sont identiques. À partir du balayage 19 792, les cellules de résidu et de changement maximum suivent exactement la même rotation à trois positions dans les échantillons ; résidu terminal dans une bande de 2,29×10⁻¹². Cela ne démontre pas la périodicité complète du champ. L’advection du maximum ne s’annule sur aucun des 16 000 échantillons : la coupure de normalisation trouvée sur le cas manufacturé ne se déclenche pas sur ces lignes enregistrées. **Ne pas répéter le calcul stock :** travailler sur le stencil et les états courts diagnostiqués tant qu’aucun opérateur candidat ne justifie une nouvelle campagne.

### Contrôles complémentaires — paroi et précurseur 2D

- **N128 signé :** la coupure de normalisation ne s’active pas non plus pendant la visite de la cellule qui porte ensuite le maximum du résidu, sur les 16 000 balayages *échantillonnés*. Si la direction s’annulait, le terme diffusif local vaudrait 1 au moment de la mise à jour ; ses trois voisins encore modifiables ne permettent pas d’atteindre cette valeur (borne 0,662499). Pour les 11 001 relevés à partir de 20 000, les ancrages donnent un minorant analytique de la norme de direction de 0,002 pendant cette visite, largement au-dessus de 10⁻¹⁴. Ne pas généraliser aux cellules ni aux balayages non observés.
- **[BFS CMP32 #1194](https://github.com/stevendaix/cfdx_dev/pull/1194), précurseur à x/H = −4 et −2 :** l’interpolation linéaire des 34 paires LDV viole le bilan de masse sur 112 des 136 rectangles testés, au-delà du demi-arrondi tabulaire (pas une estimation de l’incertitude expérimentale). À cette interpolation imposée, correction minimale 0,1663 m/s sur une vitesse pour rendre les bilans compatibles. Une fonction de courant de Hermite conserve les vitesses et le débit cible Pitot (erreur normalisée ≤ 1,8×10⁻¹⁵), et plusieurs prolongements reproduisent le cisaillement avec des viscosités turbulentes différentes. **Témoins cinématiques uniquement** : le débit cible n’est pas mesuré, les gradients longitudinaux ne sont pas connus et le modèle SST n’a pas été résolu. Prochain pas : comparer les précurseurs au même débit et garder les profils expérimentaux comme contrôles, pas comme preuve d’un jeu k/ω unique.

### Exécution locale et décisions — 19 h UTC

- **[PR thermique #1277](https://github.com/stevendaix/cfdx_dev/pull/1277)** publiée depuis `c8a9ec27`, HEAD `5d5d3bf5`. Sept tests locaux et le [pre-commit distant](https://github.com/stevendaix/cfdx_dev/actions/runs/49879141100) passent ; le rejeu conserve les 52 cas archivés. Autres contrôles en cours ; pas de fusion. 13 PR ouvertes.
- **Paroi N128, halo réel gelé au balayage 140 :** sur un bloc de huit cellules, la mise à jour alternée a un cycle local de 20 balayages, alors qu’une résolution simultanée donne un résidu inférieur à 7×10⁻¹⁴. Le rayon spectral de l’aller-retour est 9,672 avec la direction recalculée, contre 0,01058 en la figeant à la racine. Sur deux blocs, quatre racines numériques distinctes ont été retrouvées par bloc, dont deux attractives ; chacune conserve les 16 inversions vers les faces externes. **Pas de preuve du cycle terminal complet** : résoudre mieux le petit système ne suffit pas à garantir l’ordre physique.
- **BFS #1194, contrôle dynamique des précurseurs :** les quatre reconstructions à débit conservé, qui reproduisaient les profils LDV, échouent à un test faible de quantité de mouvement stationnaire. Pour ces seuls champs, même une viscosité turbulente scalaire variable et non négative nécessiterait un maximum du rapport νt/ν supérieur à 10 093,66 ; ce n’est pas une borne sur le tunnel. Les corrections locales de Galerkin annulent le résidu sur les modes ajustés mais le multiplient par 2,29 sur 36 témoins distincts. **Écarter ces reconstructions comme solutions SST** ; conserver leur rôle de témoins cinématiques.
- **CI locale #1275 :** deux commits propres, mêmes taille et date d’un fichier, produisaient un faux succès et un faux échec à cause du bytecode Python réutilisé. Un cache Python isolé à chaque exécution rétablit les quatre verdicts de contrôle ; 13 tests passent, dont six essais natifs CMake/Ninja. Correctif local non poussé ; exigences CI distantes inchangées.

### Essais bornés — 19 h 30 UTC

- **Paroi, seuils signés d’origine conservés :** le prédicteur Godunov suivi d’une continuation ramène le résidu signé sous le seuil sur les 20 phases d’un même cycle local de huit lignes (Newton direct : 3/20). Les phases sont corrélées, les 16 inversions persistent, et le succès ne se reproduit que sur 1/22 autres fenêtres explorées. Sur x35, le résidu du bloc tombe à 5,75×10⁻¹⁴ mais celui des voisines monte de 0,403 à 0,773. **Ne pas promouvoir la continuation sur le seul résidu du bloc.**
- **BFS #1194, précurseur 2D :** six calculs volumes finis stationnaires sur trois maillages convergent avec débit conservé, et Poiseuille confirme l’ordre deux en vitesse. Avec viscosité turbulente uniforme (rapports 80 et 160), l’erreur RMS de vitesse sur la station LDV réservée x/H = −2 atteint 0,07893 et 0,10806, contre 0,01035 en recopiant le profil Pitot. **Ces fermetures uniformes sont écartées**, pas de conclusion de qualification SST.
- **CHT #1258, `a182aeaa` :** un rejet régional laissait la première région avancée de 0,455 K ou 4,545 K selon la région en échec. Le correctif local restaure les deux champs avant de retransmettre l’exception. Les deux tests rouges passent, le résultat après reprise est identique à un calcul neuf, et les 14 tests passent, dont Address/Undefined (détection de fuites non validée localement). Aucun seuil changé ; les retours normaux restent inchangés.
- **[PR #1277](https://github.com/stevendaix/cfdx_dev/pull/1277) :** Release verte (535 CTest et 2 244 tests Python exécutés avec succès, 109 ignorés), pre-commit et maturité verts. DebugSanitizers encore en cours au contrôle ; aucune fusion.

### Couplage aux frontières et fiabilité des champs — 20 h UTC

- **Paroi N128, opérateur signé :** sur le champ archivé à 140 balayages, les lignes externes des 72 petits domaines testés interdisent à elles seules d’atteindre le seuil de 10⁻⁸ si le halo reste figé. Les domaines ont 8, 26 ou 56 cellules libres ; trois témoins affines passent. Sur x85, le meilleur résidu maximal possible pour deux des lignes externes est borné entre 0,0023667383 et 0,0023667390. **Écarter la relaxation avec halo figé pour ces témoins** ; ni le résultat global ni la cause du cycle terminal ne sont démontrés.
- **BFS #1194, marche incluse :** 22 calculs 2D indépendants à viscosité gelée, bilans et débit vérifiés. Au maillage le plus fin de ce banc et au même profil, déplacer la sortie de 8H à 12H décale le recollement de 6,21H à 6,95H (`q∞=160`), et de 7,08H à 8,89H (`q∞=80`). Avec la marche, la pression amont se rapproche de la mesure, mais le frottement manque toujours la cible (−14 % environ, tolérance ±6 %). Ne pas valider le modèle sur le seul accord du cas à 8H ; contrôler l’effet de sortie avant d’interpréter le recollement.
- **Copie des champs sur `c8a9ec27` :** quatre tests reproduisent l’alias entre la table de pointeurs d’une copie et le champ original. Le correctif local rattache les pointeurs au bon stockage, y compris pour les champs vectoriels, sans réallouer lors d’une affectation de même taille. 15 tests de stockage et les suites ciblées de reprise, CHT et HDF5 passent. Sur 24 comparaisons courtes à 20 540 cellules, coût d’une copie de même taille proche du témoin (environ 10,6 µs, plages recouvrantes) ; aucun gain global revendiqué. Aucun changement de seuil, aucune publication ni fusion.
- **Performance CSR #1236 / SST #1194, contrôle d’identité inclus :** sur le SHA #1194 `6a932cb7`, le prototype construit et libère son graphe à chaque résolution : 528 → 1 188 → 528 cellules dans le même processus, deux lois de diffusion murale. Les 888 assemblages sur huit sites (dont 168 appels de diagnostic), 72 bilans et champs sont bit à bit identiques au témoin. Sur 1 188 cellules, gain médian apparié de 21,0 % et 16,1 %, sur huit paires par loi ; les cas s’arrêtent toujours sans convergence après deux itérations. Le garde rejette un changement de numérotation à adresse inchangée (hors contrat actuel de maillage fixe) ; il ajoute 77 280 octets de données pour 27 892 octets de graphe, hors allocations. Le coût du garde seul et le gain sur 20 540 cellules ne sont pas établis. Retenir la preuve de réutilisation à périmètre fixe ; mesurer la mémoire et le coût complet avant de promouvoir.
