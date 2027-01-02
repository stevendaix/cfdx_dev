# SST V29 — cohérence du diagonal et contrat de projection scalaire

Audit local du noyau algébrique expérimental de la PR #1291, tête exacte `50ccab27be4864e2de9abf8dc780fddf1fa42c1f` (arbre `910d73d652c2cd1f674874b32e83cc34cfb2b12c`), master `6b845c5d3544205400f5b25288bd78831dce418f`. Il ne s'agit pas d'une qualification SST ni d'une géométrie d'application. Les corrections antérieures de débordement FP64 sont conservées.

**En-tête d'évidence**
- Scope : contrat algébrique expérimental de projection d'une valeur scalaire positive après assemblage FV, avec cache du diagonal et matrice CSR. Ne couvre ni la fermeture du modèle ni une simulation physique.
- Statut : DRAFT (2026-12-24), candidat local vérifié ; qualification de production non démontrée.
- Registre autoritaire : `docs/validation/CFDX_QUALIFICATION_REGISTRY.json` et fiche méthode [09](09-turbulence-rans.md).
- PR liée : #1291.
- Dernier candidat numérique testé : arbre `ad4f1802be6c963be80006ec265d069a2eb65e99`.
- Limitations : FP64 standard, MPI OFF, LSan OFF ; pas de qualification sous DAZ/FTZ ou sur un cas physique.

## 1. Références sources

- Référence de contexte du modèle, déjà citée dans la fiche 09 : F. R. Menter, « Two-equation eddy-viscosity turbulence models for engineering applications », *AIAA Journal* 32(8), 1598–1605 (1994), DOI : 10.2514/3.12149.
- [Fiche méthode 09](09-turbulence-rans.md), sections 2–6 : formulation, discrétisation et contrat des conditions aux limites. Les oracles de la présente fiche sont algébriques et indépendants de la validation de cette publication.

## 2. Formulation continue

Le transport scalaire et sa condition aux limites restent ceux de la fiche 09 ; ce noyau ne définit aucune nouvelle EDP ni constante physique. Son contrat d'entrée est une équation scalaire déjà discrétisée, accompagnée de valeurs cibles et poids de contrainte. Une contrainte complète remplace la valeur inconnue locale par la cible positive ; le traitement fractionnaire existant ajoute une pénalité au système assemblé. La cohérence du diagonal et la représentabilité numérique de la transformation sont des préconditions, non une nouvelle loi de paroi.

## 3. Discrétisation Volume Fini


`ScalarEquation::diagonal[i]` est une copie du coefficient diagonal de la matrice CSR assemblée. Le noyau V29 conserve le diagonal CSR dans une contrainte complète, annule les autres coefficients de la ligne, forme `b_i=diagonal[i]*target_i`, puis élimine les colonnes adjacentes en employant la même cible. Dans la contrainte fractionnaire, il ajoute `delta=w/(1-w)*diagonal[i]` au diagonal et `delta*target_i` au membre de droite. Si le cache et le coefficient CSR diffèrent, ces opérations ne sont plus les transformations algébriques promises. Les anciens contrôles vérifiaient seulement la présence de l'entrée CSR et la positivité/finitude du cache, pas leur identité.

Témoin exact : ligne active `A_00=4`, cache=8, cible=3 ; l'ancien code forme `4*x=24`, donc impose `x=6` tout en éliminant les contributions voisines à la valeur 3. Dans le témoin natif, la ligne voisine originale a `A_10=-3/4`, `A_11=6`, `b_1=-3/4` ; la transformation donne `y=1/4` et un résidu original `-9/4` après substitution du vrai résultat `x=6`. Ce n'est pas un défaut d'arrondi. Même incohérence avec une pénalité fractionnaire et des données finies ordinaires.

La correction vérifie, avant la copie transactionnelle, que le diagonal CSR de chaque ligne active est fini, strictement positif et exactement égal à son cache. Les lignes non masquées ou de poids nul ne consomment pas leur cache dans cette opération et conservent leur comportement. Aucun coefficient ni seuil de poids n'est modifié sur une entrée valide.

## 4. Traitement des frontières

Le noyau ne calcule pas les valeurs limites ni le flux aux faces. Il consomme les masques, cibles et poids déjà établis par l'assemblage ; les contributions aux autres lignes doivent conserver la même cible qu'à la ligne contrainte. La contrainte complète élimine les coefficients hors diagonale et déplace les contributions des voisins vers leur RHS ; une contrainte partielle conserve l'équation originale avec la pénalité indiquée en section 3. Les branches non masquées ou de poids nul préservent les coefficients existants. Les autres conditions aux limites et la géométrie restent hors périmètre.

## 5. Pièges connus


Les protections antérieures refusaient les débordements du membre de droite. Une valeur finie ne garantit pourtant pas une projection positive : `A_ii=target_i=2^-600` sont deux nombres normaux positifs, mais leur produit exact `2^-1200` s'arrondit à zéro. L'ancien code imposait zéro. Même un produit sous-normal non nul peut être destructeur : avec `A_ii=2^-1074`, `target=3/2`, l'arrondi au plus proche donne `b_i=2*2^-1074`, donc un quotient imposé égal à 2. Les deux exemples sont des transformations algébriques réellement exécutées localement, pas des cas de turbulence réels.

La correction conserve le coefficient diagonal OpenFOAM : elle refuse explicitement le membre de droite nul et le membre de droite sous-normal positif dont le quotient FP64 par le diagonal ne retrouve pas la cible. Un sous-normal positif qui retrouve exactement la cible FP64 reste accepté. Les produits normaux et les arrondis ordinaires restent inchangés. Cette condition d'admissibilité n'ajoute pas une tolérance numérique, ne met pas à l'échelle la ligne et ne modifie pas les contrôles de débordement. Elle ne prétend pas rendre exact le quotient réel de tous les produits normaux ou établir une preuve générale sous DAZ/FTZ.

## 6. Ordre de précision attendu et validation exigée

Ce test vérifie l'identité algébrique de la transformation et son contrat FP64, pas l'ordre en maillage du transport. Aucun seuil numérique existant n'est relâché. Les exigences de convergence MMS, GCI et validation physique restent celles de la fiche 09 et ne sont pas démontrées ici.


- Deux tests natifs discriminants RED→GREEN : cache actif incohérent/CSR invalide, puis sous-flux zéro et sous-normal non nul arrondi destructeur ; conservation de l'équation entière avant refus et d'un sous-normal positif admissible. Les 12 tests préexistants V29 sont préservés.
- 4 500 assemblages génériques (deux lignes, poids complets/fractionnaires/ignorés, ordre et masque variés, cache cohérent ou altéré) et 256 produits dyadiques aux limites FP64. Oracle Python Fraction indépendant, avec arrondis FP64 explicites pour chaque opération de la transformation. Sur l'ancien code : 1 662 faux acceptés (1 600 incohérences de cache, 56 produits nuls, 6 sous-normaux positifs destructeurs). Sur le candidat : aucun écart, et 3 094 enregistrements valides byte-identiques aux précédents, dont 14 produits sous-normaux positifs à quotient fidèle. Les sorties de refus vérifient l'absence de mutation.
- Cibles natives V29, V30, V31, V32 testées en Release et ASan/UBSan ; aucun modèle/option de production activé. Ne pas déduire d'un test d'opérateur une convergence ou une qualification physique du modèle entier.
## 7. Statut d'implémentation CFDX

- Source : `src/cfdx/physics/sst_openfoam_weighted_owner_v29.h`.
- Tests : `tests/unit/test_sst_pseudo_transient_v29.cpp` et cibles natives V30–V32.
- Correctif local vérifié sur l'arbre numérique indiqué ; intégration et qualification complète au SHA publié encore dépendantes des contrôles obligatoires. La vérification de la fiche ne démontre ni l'activation d'un modèle en production ni sa convergence physique.
- Prochaine action : achever les contrôles du SHA exact et conserver les gates et critères de qualification existants.

## 8. Journal des modifications de la fiche

- 2026-12-24 — PR #1291 : audit du diagonal et de la représentabilité, preuves RED/GREEN ; mise au format de la fiche méthode après contrôle structurel.

## 7. Cohérence du cache dans la continuation pseudo-temporelle

La même identité entre cache et CSR s'applique à chaque ligne effectivement décalée par `sst_add_local_pseudo_time_v29`. Un cache positif déphasé est refusé avant la préparation de la masse, même si les deux additions restent finies (ou si leur différence disparaît lors de l'arrondi). Le témoin construit la vraie équation gelée de `sst_reassembled_equations_v22` sur des chaînes de 1, 3, 7 et 17 cellules, puis altère séparément le cache d'une seule ligne par un facteur deux ou un ULP. Le décalage sur les entrées valides reste identique ; les lignes owner explicitement masquées ne sont pas décalées, et leur cache est hors du contrat actif. La comparaison porte sur la transaction algébrique expérimentale, sans prétendre qu'un assemblage physique valide produise ce cache incohérent ni que le défaut explique un échec SST. Aucun changement de CFL, modèle physique ou seuil d'acceptation.
