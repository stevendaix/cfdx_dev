# BFS #1194 — transport SST, pression et validation TH03

17 décembre 2026. **Qualification physique en attente.** Le résultat à 104
itérations du [cas réduit](BFS_1194_CONSERVATION.md) ne qualifie pas TH03.

## Reproduction du défaut de budget

Avec le transport provisoire autorisé, le démarrage utilisait son budget de
10 itérations même si le cas demandait un maximum de 1 ou 8. La trace indiquait
le maximum du cas, sans indiquer le nombre de balayages à mélange figé
(jusqu’à 200 par mise à jour par défaut). Les anciennes limites de temps
ne permettent donc pas d'attribuer le coût au premier système linéaire.

La limite provisoire vaut désormais le minimum du maximum demandé et du
budget de la phase. La trace indique le budget transmis, la phase, le budget
demandé et les balayages à mélange figé. La certification conserve son budget
distinct. Une mise à jour provisoire ne peut pas certifier la convergence.

Sur 20 540 cellules avec un balayage à mélange figé, l'ancien exécutable a
consommé 10 mises à jour pour un maximum de 1. Le nouveau en effectue 1 et
rend les mêmes fichiers de convergence et de reprise, octet pour octet, que
l'ancien avec démarrage explicitement limité à 1. Le cas à 8 en effectue 8.
Le test natif couvre aussi le maximum de 100 qui conserve le démarrage à 10.

## Cas complet et contrôle du maillage

Les paramètres expérimentaux sont accessibles avec un binaire compilé avec
HDF5 et `-DCFDX_WITH_UMFPACK=ON`. Pour exécuter le protocole de référence
sous Docker avec OpenFOAM v2606, utiliser un dossier de sortie neuf.

```bash
bash scripts/run_th03_native_matched.sh build/cfdx_production_solver \
  evidence-balanced balanced direct-sst-pair
```

Ce profil combine la jacobienne creuse V18, la correction complète de flux
V19, la pression en deux parties, UMFPACK et un balayage à mélange figé par
mise à jour. Il réduit à une mise à jour les étapes provisoires de démarrage
et de couplage lâche. Le couple de fichiers HDF5 sépare le seul paramètre
de cohérence Picard interne. Les options historiques restent disponibles.

L'essai local a utilisé le dictionnaire v2606 de l'artefact GitHub 17024154073
et les exécutables OpenFOAM **v1912**. La variante équilibrée modifie le
raffinement transversal. La topologie reste identique et l'import CFDX des
points et des faces a été contrôlé par empreinte. Les deux calculs CFDX
ci-dessous sont des états provisoires à trois pas sur 20 540 cellules.

| Mesure | Regradé v1 | Équilibré v2 |
| --- | ---: | ---: |
| Déterminants sous 0,001 | 3 067 | 0 |
| Déterminant minimal | 2,2602e-6 | 0,00108912 |
| Bilan global relatif | 6,26e-16 | 7,56e-17 |
| Bilan local relatif maximal | 8,01e-12 | 5,22e-15 |
| Maximum y+ estimé sur 466 faces | 30,26 | 28,72 |

Le contrôle étendu de géométrie passe sur v2. Le seuil y+ de 1 reste dépassé.
Une géométrie mieux conditionnée ne suffit pas à valider la paroi.
Sous v1912, simpleFoam a terminé les 2 000 pas avec correction de valeurs
négatives de k. Aucune équivalence de modèle, précision ou durée n'est établie.
Le suivi CFDX a dépassé 100 itérations sur les deux maillages sans convergence
conjointe démontrée. Les traces initiales de pression avant raffinement
doivent être rapprochées du résidu de flux final en précision étendue.

## PCD sur 192 cellules

```bash
python scripts/run_cfdx_coupled_campaign.py --build build --only bfs \
  --out evidence-pcd --iterations 3 --bfs-variants pcd_auto pcd_restart_768 \
  pcd_inflow_768 pcd_commutator_inflow_384 pcd_commutator_inflow_768
```

Les paramètres de redémarrage GMRES couplé et pression sont indépendants.
Le coût mémoire de la base augmente avec le redémarrage. Toutes les variantes
ajoutées sont hors campagne par défaut. L'ancrage porte sur l'opérateur
auxiliaire de pression du préconditionneur. Les conditions physiques restent
identiques. Les nombres sont les itérations des systèmes linéaires successifs.

| Variante | Pas 1 | Pas 2 | Pas 3 |
| --- | ---: | ---: | ---: |
| PCD de référence | échec à 2 000 | — | — |
| Redémarrage 768 seul | échec à 438 | — | — |
| Ancrage amont, 768 | 656 | 655 | 753 |
| Ancrage et commutateur, 384 | 423 | 381 | 1 148 |
| Ancrage et commutateur, 768 | 423 | 381 | 426 |

Les neuf systèmes résolus passent le résidu vrai relatif de 1e-12. Après
trois pas, le défaut de masse local reste à 33,32 % avec le commutateur.
FieldSplit échoue au premier système après 438 itérations. PIMPLE atteint
trois pas sans convergence. Ces essais ne classent pas les temps à solution.

En prolongeant la variante avec commutateur et redémarrage 384 à 12 pas
(`--iterations 12 --bfs-variants pcd_commutator_inflow_384`), les 12
systèmes linéaires passent le seuil de 1e-12. Le maximum observé est
9,994e-13. Le douzième système demande 234 itérations. Le calcul reste
en échec au niveau non linéaire avec des résidus de 0,286 pour k et
0,344 pour ω et un bilan global relatif de 1,59e-4.

## Conditions restantes avant fusion

- Vérifier le maillage équilibré avec v2606, et traiter ensemble le y+,
  les étirements, le profil amont et le Reynolds expérimental.
- Obtenir les bilans et les résidus finaux simultanés sur les maillages
  requis avant de comparer frottement, profils et recollement.
- Contrôler les reprises SST et la stabilité de PCD sur toute la trajectoire.
- Rejouer les contrôles d'intégration, dont la distance signée N128,
  avant toute décision de fusion.
