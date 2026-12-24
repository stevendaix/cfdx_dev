# SST V29 — cohérence du diagonal et contrat de projection scalaire

Audit local du noyau algébrique expérimental de la PR #1291, tête exacte `50ccab27be4864e2de9abf8dc780fddf1fa42c1f` (arbre `910d73d652c2cd1f674874b32e83cc34cfb2b12c`), master `6b845c5d3544205400f5b25288bd78831dce418f`. Il ne s'agit pas d'une qualification SST ni d'une géométrie d'application. Les corrections antérieures de débordement FP64 sont conservées.

## Deux représentations, une seule équation

`ScalarEquation::diagonal[i]` est une copie du coefficient diagonal de la matrice CSR assemblée. Le noyau V29 conserve le diagonal CSR dans une contrainte complète, annule les autres coefficients de la ligne, forme `b_i=diagonal[i]*target_i`, puis élimine les colonnes adjacentes en employant la même cible. Dans la contrainte fractionnaire, il ajoute `delta=w/(1-w)*diagonal[i]` au diagonal et `delta*target_i` au membre de droite. Si le cache et le coefficient CSR diffèrent, ces opérations ne sont plus les transformations algébriques promises. Les anciens contrôles vérifiaient seulement la présence de l'entrée CSR et la positivité/finitude du cache, pas leur identité.

Témoin exact : ligne active `A_00=4`, cache=8, cible=3 ; l'ancien code forme `4*x=24`, donc impose `x=6` tout en éliminant les contributions voisines à la valeur 3. Dans le témoin natif, la ligne voisine originale a `A_10=-3/4`, `A_11=6`, `b_1=-3/4` ; la transformation donne `y=1/4` et un résidu original `-9/4` après substitution du vrai résultat `x=6`. Ce n'est pas un défaut d'arrondi. Même incohérence avec une pénalité fractionnaire et des données finies ordinaires.

La correction vérifie, avant la copie transactionnelle, que le diagonal CSR de chaque ligne active est fini, strictement positif et exactement égal à son cache. Les lignes non masquées ou de poids nul ne consomment pas leur cache dans cette opération et conservent leur comportement. Aucun coefficient ni seuil de poids n'est modifié sur une entrée valide.

## Sous-flux d'une contrainte complète positive

Les protections antérieures refusaient les débordements du membre de droite. Une valeur finie ne garantit pourtant pas une projection positive : `A_ii=target_i=2^-600` sont deux nombres normaux positifs, mais leur produit exact `2^-1200` s'arrondit à zéro. L'ancien code imposait zéro. Même un produit sous-normal non nul peut être destructeur : avec `A_ii=2^-1074`, `target=3/2`, l'arrondi au plus proche donne `b_i=2*2^-1074`, donc un quotient imposé égal à 2. Les deux exemples sont des transformations algébriques réellement exécutées localement, pas des cas de turbulence réels.

La correction conserve le coefficient diagonal OpenFOAM : elle refuse explicitement le membre de droite nul et le membre de droite sous-normal positif dont le quotient FP64 par le diagonal ne retrouve pas la cible. Un sous-normal positif qui retrouve exactement la cible FP64 reste accepté. Les produits normaux et les arrondis ordinaires restent inchangés. Cette condition d'admissibilité n'ajoute pas une tolérance numérique, ne met pas à l'échelle la ligne et ne modifie pas les contrôles de débordement. Elle ne prétend pas rendre exact le quotient réel de tous les produits normaux ou établir une preuve générale sous DAZ/FTZ.

## Vérification indépendante

- Deux tests natifs discriminants RED→GREEN : cache actif incohérent/CSR invalide, puis sous-flux zéro et sous-normal non nul arrondi destructeur ; conservation de l'équation entière avant refus et d'un sous-normal positif admissible. Les 12 tests préexistants V29 sont préservés.
- 4 500 assemblages génériques (deux lignes, poids complets/fractionnaires/ignorés, ordre et masque variés, cache cohérent ou altéré) et 256 produits dyadiques aux limites FP64. Oracle Python Fraction indépendant, avec arrondis FP64 explicites pour chaque opération de la transformation. Sur l'ancien code : 1 662 faux acceptés (1 600 incohérences de cache, 56 produits nuls, 6 sous-normaux positifs destructeurs). Sur le candidat : aucun écart, et 3 094 enregistrements valides byte-identiques aux précédents, dont 14 produits sous-normaux positifs à quotient fidèle. Les sorties de refus vérifient l'absence de mutation.
- Cibles natives V29, V30, V31, V32 testées en Release et ASan/UBSan ; aucun modèle/option de production activé. Ne pas déduire d'un test d'opérateur une convergence ou une qualification physique du modèle entier.
