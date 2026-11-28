# FICHE MÉTHODE 25 — Diagnostic de convergence advection-diffusion du wall-distance

**Statut : DRAFT — instrumentation en attente de validation exacte sur CI.**

## 1. Objet et périmètre

Cette fiche décrit l'instrumentation diagnostique de la méthode `ADVECTION_DIFFUSION` du calcul de distance aux parois dans `src/cfdx/physics/wall_distance.h`.

Le travail vise le défaut observé sur le benchmark contrôlé du cube à N=128 : 64 000/64 000 itérations, `residual_inf=1.02412278175`, 50 064 violations de monotonie et `stopping_reason=max_iter` (run 46180393013, job 141089321316).

Cette fiche ne qualifie ni la méthode géométriquement, ni son aptitude à la production SST. Elle ne modifie pas l'équation, le stencil, la diffusivité, le budget ou les seuils.

## 2. Équation et opérateur discret actuel

La forme continue visée est :

`U · grad(d) = 1 + gamma laplacian(d)`

La direction `U` est reconstruite à partir du gradient upwind signé courant et normalisée lorsque sa norme dépasse le seuil numérique. L'advection est upwind au premier ordre.

Sur chaque axe cartésien, le stencil diffusif de production utilise, lorsqu'il existe un voisin de chaque côté, les poids de face `gamma/(h*delta_face)`. Les voisins solides ont la valeur de champ nulle et utilisent l'offset géométrique de face coupée ; les voisins fluides utilisent le pas `h`. Ce stencil est un choix discret explicite du solveur, déjà couvert par `tests/unit/test_wall_distance_advection_residual.cpp`. Il ne doit pas être remplacé par une autre formule de différences finies sans redéfinir et requalifier l'équation discrète.

Les graines exactes BVH et les nœuds de frontière externe imposés sont fixes et exclus de l'ensemble des lignes PDE actives.

## 3. Itération et critère d'acceptation

Le solveur utilise une mise à jour non linéaire de type Gauss-Seidel, avec ordre de parcours alterné à chaque itération. Le champ de vitesse est reconstruit à partir du champ courant. Le résidu global est évalué aux points de contrôle existants (toutes les quatre itérations, ou lorsque le changement maximal devient très faible).

L'acceptation continue d'exiger simultanément :
- `residual_inf < wall_distance_transport_residual_tolerance` (valeur 1e-8) ;
- `max_change < 1e-8*h`.

Le budget N=128 reste celui de la campagne totale : 64 000 itérations. Aucun relâchement de seuil ni prolongement du budget n'est autorisé par cette instrumentation.

## 4. Diagnostic opt-in

La variable d'environnement `CFDX_WALL_DISTANCE_ADVECTION_TRACE` active l'export d'un CSV annexe par le benchmark contrôlé. Sans cette variable, la collecte détaillée est désactivée.

À chaque évaluation de résidu déjà effectuée par le solveur, le trace retient :
- numéro d'itération ;
- changement maximal et identifiant de la ligne qui le porte ;
- résidu global ;
- maximum du résidu pour les lignes ayant 0, 1, 2 ou 3 axes cartésiens adjacents à au moins un nœud solide ;
- nombre d'échantillons actifs dans chaque classe ;
- identifiant de la ligne portant le maximum global.

Les classes « 1/2/3 cut axes » sont des catégories du stencil cartésien. Elles ne doivent pas être interprétées comme une classification géométrique certaine en faces, arêtes et coins, notamment pour une paroi oblique ou courbe.

Le calcul des catégories et l'historique ne sont exécutés que lorsque le pointeur de diagnostic est explicitement fourni. Le chemin par défaut conserve le calcul du résidu global sans classification.

## 5. Questions scientifiques auxquelles le trace doit répondre

1. Le résidu O(1) est-il dominé par les lignes intérieures ou par les lignes proches des faces coupées ?
2. Les régions à deux ou trois axes coupés portent-elles les maxima ?
3. Le résidu décroît-il, stagne-t-il ou oscille-t-il avec le changement maximal ?
4. Le maximum reste-t-il attaché à la même région ou se déplace-t-il au cours des balayages ?

Le trace n'est qu'un outil de localisation. Il ne prouve ni convergence, ni monotonie, ni précision géométrique.

## 6. Tests et preuve attendue

Le test unitaire `test_wall_distance_advection_residual` vérifie :
- la classification d'une ligne intérieure ;
- la classification d'une ligne à un axe coupé ;
- la provenance de l'identifiant de la ligne portant le résidu maximal ;
- la conservation des valeurs de résidu déjà établies pour les stencils manufacturés.

La validation exacte doit confirmer la compilation, les tests ciblés, le CSV annexe sur le job N=128 et le maintien du résultat bloquant tant que la convergence n'est pas démontrée.

## 7. Limites et statut

Aucune correction numérique de la non-convergence n'est revendiquée dans cette fiche. Les résultats NACA raw-face/accepted-state sont indépendants de ce défaut. La qualification géométrique de la méthode AD reste séparée de son statut de convergence PDE.

Issue de suivi : [#946](https://github.com/stevendaix/cfdx_dev/issues/946).  
PR d'instrumentation : [#1231](https://github.com/stevendaix/cfdx_dev/pull/1231).
