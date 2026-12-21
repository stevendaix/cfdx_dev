# BFS #1194 — reprise de la pression compensée DAT6

18 décembre 2026. La qualification physique du BFS complet reste ouverte.

## Défauts reproduits

Une exécution du profil direct sur 397 044 cellules atteint un premier
état admissible de transport provisoire. Le fichier final restart.dat
commence pourtant par CFDX-DAT 5. Il ne contient pas la composante basse
de la pression, bien que l'opérateur V6 emploie la représentation
p = p_high + p_low et le flux de face cohérent.

Au redémarrage, le pilote SST crée de plus un champ de destination mdot
alors que le solveur V7 possède lui-même les deux destinations p_low et
mdot. La reprise échoue avant la première itération avec
`V7 split pressure restart owns p_low and phi restore targets`.

Le test CLI sur 192 cellules reproduit d'abord le DAT5 manquant. Il
contrôle ensuite une exécution ininterrompue à deux pas comparée à deux
segments d'un pas avec reprise. La première étape est encore provisoire.
Ce test de sérialisation ne qualifie pas le cas CFD.

## Correction

Le pilote laisse la transaction de lecture DAT6 au solveur V7. À la fin
du calcul, il sérialise la pression basse publiée par le dernier état
accepté, avec son flux de face et les champs SST. Le format porte
l'identité topologique ordonnée. Si aucun état apparié n'a été accepté,
le pilote conserve le rapport d'échec et n'annonce pas un checkpoint
utilisable. Le test négatif force l'échec du premier système de pression
et contrôle l'absence de fichier et le statut du résumé.

Le lecteur Python conserve désormais le checksum topologique DAT6 dans
la représentation texte et dans la conversion HDF5. Les champs
U, p, p_low et mdot doivent être présents avec les dimensions attendues,
et le checksum doit être un entier non signé de 64 bits. Un remappage
avec les seuls identifiants cellulaires est refusé pour DAT6 faute
d'identité ordonnée des faces. Le lecteur ne prétend pas vérifier le
checksum sans maillage natif.

## Vérification

Sur l'exécutable local, le test RED reproduit CFDX-DAT 5 à la place du 6.
Après le correctif, le test GREEN compare octet pour octet les sections
de champs du calcul continu et des segments (seul le compteur
d'itérations du segment diffère). Le contrôle négatif passe. Les tests
du lecteur Python incluent la conservation du checksum maximal,
la conversion HDF5 et le refus d'une pression/flux/topologie manquants.

Aucun seuil numérique, modèle physique ou limite de certification
n'a été modifié. Un ancien DAT5 issu du profil compensé est incomplet
et ne doit pas être promu en DAT6 en inventant p_low.

### Transfert au maillage TH03 de 397 044 cellules

Le nouveau pilote émet un checkpoint DAT6 de 93 Mio à l'issue du premier
pas provisoire. La restauration native de ce fichier franchit le système
linéaire de pression et le transport SST du pas suivant. Le résidu relatif
du flux reconstruit en précision étendue est 1,67727e-13 (1,67763e-13
après stockage). Le bilan de continuité du pas vaut 9,07127e-16, mais
le critère non linéaire reste non satisfait. Cette expérience vérifie le
franchissement de l'ancienne erreur de lecture, mais ne démontre ni
l'équivalence bit à bit sur ce maillage ni la convergence physique. Le test C++
`test_v7_hilo_solver_restart`, recompilé localement, passe.

Sur le dernier exécutable recompilé, 73 tests Python ciblés passent
(campagne BFS, vérification native de reprise et lecteur DAT).

Le segment repris termine avec un nouveau DAT6 (92 Mio) de même identité
et de même checksum topologique (`3500438380222489429`). Les deux
résumés d'exécution annoncent `restart_dat=true`, `converged=false`
et la limite d'un pas atteinte, conformément au protocole provisoire.
