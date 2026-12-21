# BFS #1194 — matrice réduite et maillage pariétal renforcé

18 décembre 2026. **12/12 candidats convergent sur 192 cellules. TH03
reste non qualifié.** Les trois stratégies PCD, les sept autres stratégies
couplées et les deux algorithmes ségrégués passent le certificat V8 et
le bilan de masse indépendant. Les configurations historiques en échec
sont conservées. Les variantes corrigées sont explicitement optionnelles.

## Reproduction

Compilation locale Release avec HDF5 et UMFPACK, MPI désactivé,
optimisation O1 du pilote de diagnostic et O2 du cœur. Le [résumé
machine](BFS_1194_REDUCED_MATRIX.json) conserve les empreintes des fichiers
d'entrée, du binaire, des traces et des quatre fichiers retournés pour
chaque cas. La correspondance avec une archive source indépendante
n'est pas démontrée. Géométrie réduite identique (192 cellules, 798 faces),
pas de comparaison expérimentale ni de classement en temps à solution.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# Ségrégués, puis les sept stratégies couplées sans PCD.
python scripts/run_cfdx_coupled_campaign.py --build build --only bfs \
  --out evidence-segregated --iterations 340 \
  --bfs-variants simple_v19_full_flux simplec_full_pressure
python scripts/run_cfdx_coupled_campaign.py --build build --only bfs \
  --out evidence-blocks --iterations 340 \
  --bfs-variants block_local_beta05 lsc_amg_beta05 bfbt_amg_beta05 \
  simple_schur_amg_beta05 simplec_schur_amg_beta05 \
  block_local_mgr_beta05 block_local_braess_beta05
# Cible linéaire renforcée dans le cas PCD, seuils physiques inchangés.
CFDX_COUPLED_LINEAR_TOL=1e-13 python scripts/run_cfdx_coupled_campaign.py \
  --build build --only bfs --out evidence-pcd --iterations 340 \
  --bfs-variants pcd_commutator_beta05 pcd_pcd_beta05 pcd_amg_beta05
```

La relaxation V43 applique (q^{n+1}=q^n+0.5(q^*-q^n)) à U et p.
Le flux de Rhie–Chow est recalculé au nouvel état et SST est résolu.
La certification linéaire du candidat non amorti ne qualifie pas l'état
amorti. Le réassemblage FV final V7/V8 est conservé. Un balayage à
mélange figé est effectué entre les mises à jour des coefficients SST.
SIMPLEC utilise `alpha_u=0.5`, `alpha_p=1` et un balayage SST.
Le profil SIMPLE V19 est inchangé.

| Configuration | Itérations | Résidu U actif maximal | Continuité | Pire bilan local |
| --- | ---: | ---: | ---: | ---: |
| SIMPLE V19 | 104 | 9.374e-07 | 4.574e-17 | 2.726e-15 |
| SIMPLEC | 147 | 2.729e-10 | 9.302e-13 | 2.296e-11 |
| Schur PCD auto | 216 | 5.865e-11 | 9.488e-13 | 2.938e-10 |
| Schur BlockLocal | 212 | 8.440e-11 | 9.949e-13 | 4.266e-10 |
| Schur LSC | 212 | 8.408e-11 | 9.889e-13 | 4.313e-10 |
| Schur BFBT | 212 | 8.471e-11 | 9.747e-13 | 4.235e-10 |
| Schur SIMPLE + bloc AMG | 212 | 8.439e-11 | 9.949e-13 | 4.266e-10 |
| Schur SIMPLEC + bloc AMG | 213 | 7.764e-11 | 9.662e-13 | 4.065e-10 |
| PCD + PCD | 216 | 5.865e-11 | 9.488e-13 | 2.938e-10 |
| PCD + bloc AMG | 216 | 5.865e-11 | 9.488e-13 | 2.938e-10 |
| BlockLocal + MGR | 212 | 8.440e-11 | 9.949e-13 | 4.265e-10 |
| BlockLocal + Braess–Sarazin | 212 | 8.439e-11 | 9.949e-13 | 4.265e-10 |

Le seuil de continuité V8 reste 1e-12 et le seuil du bilan local
indépendant reste 1e-4. Le JSON confirme les préconditionneurs demandés
et réellement résolus. Il contient également les résidus k, omega,
la fermeture de viscosité et le contrôle de fin d'exécution.

### Témoins négatifs et PCD

À 160 itérations sur PCD et BlockLocal, sans amortissement et avec un
balayage SST, le résidu global reste de l'ordre de 0,04. Le facteur
0,25 atteint environ 0,00131. Le facteur 0,5 descend à 6,3e-9, mais
la continuité est encore au-dessus de 1e-12. Sur SIMPLEC, le facteur
de vitesse 0,7 et une correction entière de pression échouent à 340
itérations. Le couple 0,5 et 0,3 reste non convergé à 340.

Le PCD avec redémarrage FGMRES de 384, ancrage auxiliaire amont et
commutateur résout les systèmes linéaires mais finit par stagner à 262
itérations avec une continuité de 2,55241e-12. Le système linéaire
confirme l'état initial sans correction (0 itération, résidu relatif
9,81767e-13). La cible linéaire renforcée à 1e-13 débloque la
continuité sans modifier les critères physiques, et les trois PCD
convergent en 216 itérations. Le rejeu PCD auto est identique octet
pour octet sur convergence.json, restart.dat et les deux CSV bruts.

## TH03, maillage v3

Le maillage équilibré de 20 540 cellules avait un y+ provisoire maximal
de 28,72. Le nouveau maillage opt-in v3 conserve le domaine et les six
blocs. Il raffine les deux directions, avec des premières épaisseurs
de l'ordre de 17,6 à 23,9 micromètres sur les bords horizontaux et
un raffinement longitudinal au bord vertical de la marche. Le premier
essai v3 avait 20 faibles déterminants et 154 faces avec poids
d'interpolation inférieur à 0,05. Le raccordement amont a supprimé ces
154 défauts. Le raffinement longitudinal aux coins d'entrée/sortie a
supprimé les 20 faibles déterminants.

Le dictionnaire amont v2606 est épinglé, le dictionnaire produit est
identifié par SHA-256 `b9e0881f3c15c45ec5375571fff07d1ce2cc5f9ba1e95f627ade96ac950b83e5`.
Le calcul local a utilisé **OpenFOAM v1912**. Il produit 397 044 cellules
et 1 590 700 faces. Le contrôle `checkMesh -allGeometry -allTopology`
passe, déterminant minimal 0,00206551, poids minimal 0,0895913, rapport
d'aspect maximal 57,041 et non-orthogonalité maximale 2,98401°.
Le contrôle d'import reproduit les empreintes topologie
`7a4235c586d8a664`, géométrie `d90ca52355efb668` et maillage
`0c171c20547e4507`. Les neuf tableaux HDF5 des deux entrées SST sont
identiques octet pour octet après comparaison par blocs bornés (l'ancien
contrôle refusait les tableaux de plus de 16 Mio, même identiques).

Sur **un seul pas CFDX** du profil direct SIMPLE V18/V19, UMFPACK
et pression en deux parties, le raffinement du résidu de flux final
en précision étendue est accepté (1,11369e-14 avant stockage,
1,20076e-14 après stockage). Le bilan indépendant passe, global
3,88867e-16, pire cellule 4,56503e-12. Le y+ provisoire maximal
vaut 0,948861 sur 4 168 faces de lowerWall/upperWall, couverture
exacte, pour un seuil strict de 1. Cette estimation est issue
du cisaillement unilatéral au premier état non convergé. Elle doit
être vérifiée sur l'état convergé et sur les parois de développement.
Il n'y a pas de validation expérimentale. Le premier rejeu avec le
restart.dat produit par le pilote échouait à la restauration DAT6.
Le [correctif DAT6](BFS_1194_DAT6_RESTART.md) rétablit la reprise native,
sans certifier la convergence physique.

Sous v1912, simpleFoam termine 20 pas sans convergence physique et
borne des valeurs négatives de k (minimum -0,033413 au dernier pas).
Le post-traitement natif yPlus échoue avec une erreur IOstream sha1.
Ne pas comparer les temps à solution sur ces sorties.

### Transfert des variantes couplées

Sur le maillage équilibré natif de 20 540 cellules, essai de trois pas
avec le profil SST provisoire court et le même opérateur pariétal.
BlockLocal V43 résout les deux premiers systèmes (698, 969 itérations,
résidus vrais 9,91509e-13 et 9,85257e-13). Le PCD corrigé n'a pas terminé
le premier système. Les deux calculs atteignent la limite de 130 s,
sans état non linéaire certifié. La cible PCD est 1e-13.

Le nouveau profil `provisional-sst-pair` sépare les limites provisoires
SST de l'option UMFPACK réservée à SIMPLE. Pour poursuivre les expériences
sur le maillage natif équilibré, préparer ces entrées puis les passer à
`run_cfdx_coupled_campaign.py --bfs-reference-case <bfs.cfdx.h5>`.
La comparaison physique directe sous v2606 reste accessible via
`bash scripts/run_th03_native_matched.sh build/cfdx_production_solver evidence-v3 wall-refined direct-sst-pair`.

## Conditions de fusion restantes

- Poursuivre les calculs natifs jusqu'aux critères U/p/k/omega, ET y+ sur
  l'état final. Rejouer la reprise DAT6 sur la trajectoire complète.
- Traiter le coût de PCD sur les maillages physiques, ainsi que FieldSplit
  et PIMPLE, au-delà des essais courts antérieurs. Aucun seuil à relâcher.
- Établir le débit/Reynolds et le profil d'entrée correspondant aux
  données expérimentales (Re_h nominal OpenFOAM proche de 36 000,
  référence expérimentale du projet 37 500). Qualifier profils, Cf,
  contraintes de Reynolds et recollement sur plusieurs maillages.
- Rejouer les contrôles d'intégration, notamment la distance signée N128,
  et le protocole v2606. Aucune fusion avant ces contrôles.
