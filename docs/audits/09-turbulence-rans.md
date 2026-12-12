# FICHE MÉTHODE 09 — Turbulence RANS (k-epsilon, k-omega, SST, Spalart-Allmaras) et lois de paroi

**En-tête d'évidence**
- Scope : modèles RANS à viscosité tourbillonnaire (k-epsilon standard, k-omega, SST de Menter), modèle à une équation de Spalart-Allmaras, lois de paroi (couche logarithmique), distance de paroi. Non couvert : LES/hybrides, RSM, transition, correction de compressibilité (à documenter séparément si activée).
- Statut : APPROUVÉE (2026-10-12, PR #861) — contrat mathématique approuvé ; le code Phase 10 existant doit être audité contre cette fiche avant toute promotion (Règle d'Or 1).
- Registre autoritaire : docs/validation/CFDX_QUALIFICATION_REGISTRY.json (cas TUR-CHANNEL, TUR-FLATPLATE, TUR-NACA0012) + docs/validation/NUMERICAL_METHOD_REQUIREMENTS_AUDIT.json
- Issues liées : #34 (roadmap, Phase 10) ; docs/validation/TURBULENCE_QUALIFICATION_MATRIX.md
- Dernier commit vérifié : f5a728f205cb45ad6186c9fab92554ae4af06bdd (master, 2026-10-12 — présence des sources et tests confirmée)
- Limitations connues : les campagnes TUR-* n'ont pas pu être exécutées depuis l'environnement d'audit ; les statuts de test restent déclaratifs jusqu'à exécution sur un HEAD exact.

## 1. Références sources
- W. P. Jones, B. E. Launder, « The prediction of laminarization with a two-equation model of turbulence », *Int. J. Heat Mass Transfer* 15:301-314, 1972. (k-epsilon original ; DOI non confirmé — citation bibliographique complète exigée)
- B. E. Launder, D. B. Spalding, « The numerical computation of turbulent flows », *Comput. Methods Appl. Mech. Engrg.* 3(2):269-289, 1974 — DOI : 10.1016/0045-7825(74)90029-2. (constantes k-epsilon standard et lois de paroi)
- D. C. Wilcox, « Reassessment of the scale-determining equation for advanced turbulence models », *AIAA Journal* 26(11):1299-1310, 1988 — DOI : 10.2514/3.10041. (k-omega)
- F. R. Menter, « Two-equation eddy-viscosity turbulence models for engineering applications », *AIAA Journal* 32(8):1598-1605, 1994 — DOI : 10.2514/3.12149. (SST original formulation).
- NASA Turbulence Modeling Resource, « Menter Shear Stress Transport (SST) Model », SST-2003 formulation and production limiter: https://tmbwg.github.io/turbmodels/sst.html. The cell-source convention documented below uses the SST-2003 limited-production form; full-model qualification remains separate.
- P. R. Spalart, S. R. Allmaras, « A One-Equation Turbulence Model for Aerodynamic Flows », *AIAA Paper* 92-0439, 30th Aerospace Sciences Meeting, 1992 — DOI : 10.2514/6.1992-439.
- D. C. Wilcox, *Turbulence Modeling for CFD*, 3e éd., DCW Industries, 2006. (référence de synthèse)

## 2. Formulation continue
Moyenne de Reynolds de Navier-Stokes incompressible, hypothèse de Boussinesq pour le tenseur de Reynolds :

$$-\langle u_i' u_j' \rangle = \nu_t\left(\frac{\partial U_i}{\partial x_j}+\frac{\partial U_j}{\partial x_i}\right)-\frac{2}{3}k\delta_{ij}, \qquad \nu_t = C_\mu\, k^2/\varepsilon \;\;(k\text{-}\varepsilon)$$

Équations transportées (k-epsilon) :
$$\frac{\partial k}{\partial t}+\nabla\cdot(\mathbf{u}k)=P_k-\varepsilon+\nabla\cdot\left[\left(\nu+\frac{\nu_t}{\sigma_k}\right)\nabla k\right]$$
$$\frac{\partial \varepsilon}{\partial t}+\nabla\cdot(\mathbf{u}\varepsilon)=C_{\varepsilon 1}\frac{\varepsilon}{k}P_k-C_{\varepsilon 2}\frac{\varepsilon^2}{k}+\nabla\cdot\left[\left(\nu+\frac{\nu_t}{\sigma_\varepsilon}\right)\nabla \varepsilon\right]$$
avec $P_k=2\nu_t\,\mathbf{S}:\mathbf{S}$, $\mathbf{S}=\tfrac{1}{2}(\nabla\mathbf{u}+\nabla\mathbf{u}^T)$ ; constantes Launder-Spalding : $C_\mu=0.09$, $C_{\varepsilon 1}=1.44$, $C_{\varepsilon 2}=1.92$, $\sigma_k=1.0$, $\sigma_\varepsilon=1.3$.

k-omega (Wilcox 1988) : $\nu_t=k/\omega$, même équation k avec $\sigma_k=0.5$, et
$$\frac{\partial \omega}{\partial t}+\nabla\cdot(\mathbf{u}\omega)=\alpha\frac{\omega}{k}P_k-\beta\omega^2+\nabla\cdot\left[\left(\nu+\frac{\nu_t}{\sigma_\omega}\right)\nabla \omega\right]$$

SST (variante SST-2003, Menter) : mélange de k-omega près de la paroi et k-epsilon transformé à distance via $F_1$ ; limiteur de viscosité :
$\nu_t=\frac{a_1 k}{\max(a_1\omega,\; S\,F_2)},\qquad a_1=0.31$
Production turbulente limitée :
$\widetilde P_k=\min(\rho\nu_t S^2,\;10\beta^*\rho k\omega),\qquad P_\omega=\gamma\,\frac{\widetilde P_k}{\nu_t}$
Le même $\widetilde P_k$ alimente la production de $k$ et celle de $\omega$ ; si $\nu_t=0$, la contribution de production de $\omega$ est définie comme nulle. Les termes de diffusion croisée restent ajoutés séparément. Cette convention doit être vérifiée contre les références SST-2003 avant qualification physique.

Spalart-Allmaras (variable de travail $\tilde{\nu}$, $\nu_t=\tilde{\nu} f_{v1}$, $f_{v1}=\chi^3/(\chi^3+C_{v1}^3)$, $\chi=\tilde{\nu}/\nu$) :
$$\frac{\partial \tilde{\nu}}{\partial t}+\nabla\cdot(\mathbf{u}\tilde{\nu})=c_{b1}\tilde{S}\tilde{\nu}+\nabla\cdot\left[(\nu+\tilde{\nu})\nabla\tilde{\nu}\right]+c_{b2}|\nabla\tilde{\nu}|^2-c_{w1}f_w\left(\frac{\tilde{\nu}}{d}\right)^2$$

## 3. Discrétisation Volume Fini
Forme discrète pour chaque scalaire turbulent $\phi\in\{k,\varepsilon,\omega,\tilde{\nu}\}$ sur la cellule $P$ :
$$a_P\phi_P=\sum_{nb}a_{nb}\phi_{nb}+b,\qquad a_P=\sum_{nb}a_{nb}+\frac{\rho V_P}{\Delta t}\;(+\,S^{lin}_{P})$$
- **Convection** : somme sur les faces $\sum_f \dot m_f \phi_f$ avec schémas bornés (UPWIND au minimum ; convection bornée obligatoire pour k, epsilon, omega, nu-tilde — pas d'overshoot non physique, Règle d'Or 3).
- **Diffusion turbulente** : les coefficients de face utilisent $\nu_{eff}=\nu+\nu_t$ (et $\sigma$ du modèle) et sont **assemblés dans la matrice $A$** — leçon d'audit #419 B1 : jamais de diffusion turbulente reportée au second membre $b$, sous peine de perdre la conservativité et la stabilité.
- **Production** $P_k=2\nu_t\mathbf{S}:\mathbf{S}$ : linéarisée quand possible (traiter $\nu_t$ explicite de l'itération externe), **bornée** (limiteur realizable ou Kato-Launder — choix documenté par modèle) ; jamais de source non bornée entrant dans la matrice.
- **Destruction** : linéarisation de Patankar implicite ($-C\phi_P^{k-1}\phi_P$) pour la robustesse ; le signe de chaque contribution doit être vérifié par le test de bilan.
- **Bornitude** : $k\ge 0$, $\varepsilon\ge 0$, $\omega\ge 0$, $\tilde{\nu}\ge 0$ vérifiés **avant tout clipping**, avec télémétrie de clipping (Règle d'Or 3).

## 4. Traitement des frontières
- **Paroi résolue** ($y^+\lesssim 1$) : $k=0$ (Dirichlet) ; $\varepsilon_P=2\nu k_P/y_P^2$ à la cellule adjacente ; $\omega_{wall}=6\nu/(\beta_1 y_1^2)$ (Wilcox, $\beta_1$ du modèle) ; SA : $\tilde{\nu}=0$ à la paroi.
- **Loi de paroi** ($y^+\gtrsim 30$) : $U^+=\frac{1}{\kappa}\ln y^+ + B$, $\kappa=0.41$, $B\simeq 5.2$ (paroi lisse) ; production amortie et dissipation imposées dans la cellule de paroi ($k_P$ du $u_\tau$ local, $\varepsilon_P=u_\tau^3/(\kappa y_P)$). **Leçon B7** : les mêmes constantes $\kappa$, $E$, $B$ doivent être utilisées de façon cohérente entre la loi de vitesse, la production amortie et le calcul de $\tau_w=\rho u_\tau^2$ — aucun mélange de jeux de constantes.
- **Entrée** : $k=\tfrac{3}{2}(I\,|\mathbf{u}|)^2$, $\varepsilon=C_\mu^{3/4}k^{3/2}/\ell$, $\omega=\sqrt{k}/(C_\mu^{1/4}\ell)$ — intensité $I$ et longueur $\ell$ déclarées par cas.
- **Sortie** : gradient nul sur tous les scalaires turbulents. **Freestream** : sensibilité documentée du k-omega (motivation même du SST de Menter) — les valeurs freestream doivent être enregistrées dans le rapport de cas.
- **SA** : termes de trip désactivés par défaut, activation explicite documentée par cas.

## 5. Pièges connus
- **B1** — diffusion turbulente assemblée dans la matrice, jamais au second membre.
- **B4** — SA : la fonction $f_w=g\left[(1+g_{w3}^6)/(1+g^6)\right]^{1/6}$, $g=r+c_{w2}(r^6-\dots)$ doit être implémentée exactement (formule continue), pas par morceaux discontinus : une discontinuité tue la convergence près de la paroi.
- **B7** — cohérence $\kappa$/$E$ entre loi de paroi, production amortie et frottement pariétal.
- Anomalie du point d'arrêt : surproduction k-epsilon ; limiteur (realizable, Durbin, ou Kato-Launder) — choix documenté par modèle dans le registre.
- Sensibilité du k-omega au freestream : déclarer et geler les valeurs ; en comparer l'effet (étude de sensibilité) pour toute qualification.
- $\omega$ pariétal très grand : raideur numérique ; formule de la cellule adjacente, jamais de division par $y_1\to 0$ non gardée.
- Régime tampon ($5<y^+<30$) : ni paroi résolue ni log-law valide — politique explicite par cas (rejeter ou déclarer), pas de zone grise silencieuse.
- Négativité post-solve de k/epsilon/omega : correction bornée **télémetrée** ou rejet fort ; jamais de clipping silencieux (Règle d'Or 3).

## 6. Ordre de précision attendu et validation exigée
- Ordre attendu : $O(h)$ UPWIND, $O(h^2)$ centré/correction différée pour k, epsilon, omega, nu-tilde ; temps : ordre du schéma temporel déclaré. À valider par MMS sur au moins 3 niveaux de maillage (pente log-log).
- GCI (Roache, DOI : 10.1115/1.2910291 ; Celik, DOI : 10.1115/1.2960953) sur les QoI : $u_\tau$, $C_f$, profils $u^+$.
- Oracles quantitatifs : TUR-CHANNEL (profil $u^+$ vs log-law et données DNS de canal ; écart pré-déclaré), TUR-FLATPLATE ($C_f(x)$ vs corrélations), TUR-NACA0012 (Cp/Cf vs SU2, matrice N14). Tolérances pré-déclarées dans docs/validation/TURBULENCE_QUALIFICATION_MATRIX.md.
- Bornitude : k, epsilon, omega >= 0 sur tous les cas qualifiés, avant clipping, avec télémétrie.
- Parallèle : parité CPU/MPI/GPU à 1e-12 sur le même maillage (fiche 12).

## 7. Statut d'implémentation CFDX
- Fichiers source concernés : src/cfdx/physics/turbulence.h, turbulence_models.h, turbulence_solver.h, turbulence_transport.h, sst_solver.h, spalart_allmaras.h, wall_functions.h, wall_distance.h, wall_distance_turbulence.h, apps/production_solver/main.cpp.
- Tests exécutables : tests/validation/test_channel_qualification.cpp, tests/validation/test_phase10_turbulence_hardening.cpp et les autres tests test_phase10_* ; cas TUR-CHANNEL, TUR-FLATPLATE, TUR-NACA0012 (docs/validation/TUR-*_QUALIFICATION_CASE.md).
- Audit production (PR #941, base `120070dedebecd70e9f78f30691e9e5172a71925`) : les API `solve_kepsilon_transport`, `solve_sst_transport`/`solve_sst_transport_dynamic_blending` et `solve_spalart_allmaras_transport` existent, mais la recherche des appelants et l'inspection de `apps/production_solver/main.cpp` n'ont trouvé aucun branchement de ces transports dans la boucle de quantité de mouvement de production. Les cas qui déclarent un modèle autre que laminaire sont donc rejetés explicitement par le garde-fou ajouté dans cette PR ; aucun RANS de production n'est revendiqué.
- Correction de performance dans `sst_solver.h` : `cell_gradient_dot(k, omega, mesh)` est calculé une fois par itération externe, au lieu d'être recalculé dans chaque cellule (suppression du travail O(N²) redondant sans changement de formule ni tolérance).
- Écarts connus code <-> fiche : le couplage de la viscosité turbulente à la matrice de quantité de mouvement, l'initialisation des variables transportées et la convergence externe restent à implémenter et qualifier. Les statuts `COMPONENT_READY` du registre C++/JSON ne valent pas `SOLVER_READY`.
- Gaps et prochaines actions : MMS transport indépendantes sur au moins trois maillages ; intégration SST de bout en bout ; TUR-CHANNEL contre DNS Moser–Kim–Mansour, puis TUR-FLATPLATE et TUR-NACA0012 ; qualification MPI des modèles RANS ; GCI et conservation indépendante sur un HEAD exact. Promotion physique toujours BLOCKED selon la gouvernance #118.

## 8. Journal des modifications de la fiche
- 2026-10-12 — création (Phase 3 du Plan Directeur, PR empilée sur governance/constitution-technique).
- 2026-10-12 — approbation du contrat (PR d'approbation #861) ; l'audit du code contre cette fiche reste requis avant toute promotion (Règle d'Or 1).


## 9. Contrat d'itération couplée SST en production (PR #1028)
- `advance_sst_production_iterate_transactionally` orchestre un pas de transport SST sans activer à lui seul le modèle RANS dans le solveur de production.
- Avant le transport, la distance à la paroi et le taux de déformation sont recalculés depuis le maillage et l'itéré courant de vitesse, avec reconstruction tenant compte des conditions aux limites de vitesse fixes.
- Le contrat d'acceptation est atomique pour les champs porteurs `U`, `p`, `phi` et l'état SST (`k`, `omega`, `nu_t`, distance à la paroi et taux de déformation). Un rejet du transport restaure l'état antérieur exact ; une exception restaure l'état avant propagation.
- Le commit n'est autorisé qu'après convergence du transport et validation de l'état SST. Ce helper est une couture d'orchestration, pas encore l'intégration dans la boucle externe de `solve_steady_incompressible` et ne constitue pas une qualification physique.
- Le sélecteur RANS de production doit rester fail-closed jusqu'à l'intégration complète, aux tests de transport MMS sur au moins trois maillages et à la qualification des cas DNS/couche limite/NACA déclarés en section 6.

## 10. Journal des modifications de la fiche
- 2026-10-22 — contrat d'itération SST transactionnelle documenté pour la PR #1028 ; la vérification du code et les tests exact-head restent obligatoires.


## 11. Outer-iteration rollback regression (PR pending)
- A regression now exercises a nested transaction: the inner SST/carrier transaction commits, then a later outer-iteration rejection rolls back `U`, `p`, authoritative `phi`, and all SST fields to the original outer snapshot.
- This verifies the rollback primitive needed by the production outer loop; it does **not** itself wire the transaction into `solve_steady_incompressible`, refresh `mu_eff` per iteration, or qualify SST.


## 12. Production outer-loop SST runtime (PR #1128 merged; exact-HEAD validation pending)
- `IncompressibleSolverControls::sst_runtime` is an explicit opt-in runtime seam. When absent and no cellwise turbulent-viscosity field is supplied, the legacy uniform-viscosity momentum operator is unchanged.
- When present, the caller must provide a validated `SSTProductionState` and SST `TurbulenceTransportControls`; initialization from declared case data or DAT restart remains explicit through the existing initialization/restart helpers. Carrier and SST density/kinematic viscosity must agree exactly. No implicit SST initial values are fabricated.
- Before the first momentum assembly, the solver refreshes wall distance, strain rate and `nu_t` from the actual initialized/restarted carrier field. The outer iteration then advances SST using the pressure-corrected authoritative face mass flux and the explicitly supplied omega face values when configured. A failed transport step raises the existing retryable-iteration path; the enclosing retry restores the SST snapshot together with carrier rollback.
- After the carrier/SST transaction commits, the refreshed `nu_t` is converted to `mu_eff = rho * (nu + nu_t)` for the next momentum assembly. SST convergence is an additional hard gate based on the transport solver's convergence status, finite equation residuals, zero non-finite bound events, and dimensionless relative `nu_t` change no larger than the configured carrier relative tolerance. This prevents declaring the carrier solution converged before momentum has been assembled with the accepted SST closure. Raw dimensional SST residuals are not mixed into the normalized carrier convergence metric; carrier, continuity, and QoI gates are not relaxed.
- This is integration scaffolding, not permission to enable the general RANS selector or a claim of physical qualification. Restart/state lifecycle and production regression coverage must be demonstrated by exact-head CI before merge.

## 13. Fermeture des écarts d'intégration SST — 2026-10-24

Cette section décrit le code du lot local d'intégration ; les constats des sections
8 à 11 restent des états historiques. Le sélecteur RANS général reste fermé.

### Frontières, gradients et état retourné

`SSTProductionRuntime::wall_omega_sst_patches` conserve les obligations physiques
`WALL_OMEGA_SST`, indépendamment des parois utilisées pour la distance minimale.
Le contrôle `require_supported_sst_runtime_boundaries(contract, mesh, geometry, values)`
parcourt les `face_ids` du maillage : chaque face de chaque paroi déclarée doit
avoir une valeur de face globale, finie et strictement positive, avec une
appartenance de patch cohérente. Ce contrôle précède l'initialisation de `U/p`.
L'ancienne surcharge sans maillage refuse désormais un contrat avec wall omega :
la présence d'une seule entrée finie ne permet pas de prouver la couverture.

Les gradients utilisés par `F1` et par la diffusion croisée de l'équation omega
emploient les mêmes états de frontière que le transport scalaire : valeur
imposée, valeur de face prioritaire, gradient normal imposé, ou extrapolation
de la valeur propriétaire si le gradient est nul. Le noyau commun est
`scalar_gradient_with_transport_boundaries`. Il n'ajoute pas de correction de
skewness. `F2` ne dépend pas de la diffusion croisée ; les reconstructions de
`nu_t` seules n'ont donc pas besoin de calculer ce gradient.

Après relaxation puis planchers de positivité, les vecteurs servant aux résidus
sont remis en cohérence avec les champs effectivement retournés. La convergence
conserve les contrôles existants et ajoute

$$e_\phi=\max_i\frac{|(A\phi-b)_i|}{\sum_j|a_{ij}|}\leq\mathrm{tolerance},
\qquad\phi\in\{k,\omega\}.$$

Ce défaut d'équation a les unités du champ et utilise le même seuil absolu que
le changement d'itéré ; il reste défini pour un second membre nul. Les résidus
bruts dimensionnels et le nombre/amplitude des corrections de plancher restent
rapportés. Aucun plancher ne peut masquer un défaut matériel de l'équation.

La tolérance interne relative du solveur linéaire est traduite à partir de ce
seuil absolu, séparément pour k et omega :

$$\mathrm{tol}_{lin}=\mathrm{tolerance}\,\min\left(1,
\frac{\min_i\sum_j|a_{ij}|}{\max(\|b\|_2,10^{-15})}\right).$$

Cette traduction peut seulement resserrer le critère linéaire. Elle évite qu'un
itéré chaud soit rendu inchangé parce que son résidu relatif au RHS satisfait
le solveur linéaire alors que son défaut en unités du champ échoue à la porte
SST. Les seuils externes, budgets et relaxations sont inchangés. Une norme non
finie, une ligne nulle ou une tolérance résultante sous-débordée échouent
explicitement. Le test de reprise DAT a révélé ce désaccord d'échelles ; la
continuation directe du même état sans sérialisation le reproduisait aussi.

### Tenseur visqueux et pression

Pour le runtime SST ou un champ de viscosité turbulente cellulaire explicite,
la quantité de mouvement incompressible emploie

$$\nabla\cdot(\rho\mathbf U\otimes\mathbf U)
=-\nabla p^*+\nabla\cdot\left[\mu_{eff}
(\nabla\mathbf U+\nabla\mathbf U^T)\right]+\rho\mathbf f,
\quad\mu_{eff}=\rho(\nu+\nu_t),\quad p^*=p_{statique}+\tfrac23\rho k.$$

La diffusion de chaque composante demeure implicite. Le terme transposé
complémentaire est un flux conservatif explicite de l'itération externe,

$$F^T_{i,f}=\mu_f\sum_j(\partial_i U_j)_f S_{f,j}.$$

Un même flux orienté propriétaire est ajouté/soustrait aux cellules adjacentes.
La viscosité interne suit l'interpolation harmonique pondérée par les distances
normales de la diffusion scalaire ; en frontière, la viscosité et le gradient
de face utilisent la cellule propriétaire. Les valeurs de vitesse imposées
entrent dans le gradient de Gauss. Le terme est réévalué avec `U` final pour le
résidu non linéaire, et reconstruit comme flux dans le bilan indépendant.
Le bilan additionne flux sortant et `grad(p*) - rho*f` : son signe et le facteur
densité sont testés avec une force volumique non nulle. Le parcours historique
à viscosité uniforme, sans runtime SST ni champ cellulaire, conserve sa
réduction incompressible en laplacien ; l'égalité des assembleurs scalaires à
viscosité uniforme ne signifie pas l'identité de toute itération avec un terme
transposé discret explicite.

Dans ce chemin SST, les valeurs initiales et les conditions de pression portent
sur `p*`. Le noyau ne convertit pas automatiquement une pression statique
imposée et ne certifie pas des sorties `Cp`. Toute utilisation comme pression
statique doit soustraire explicitement `2*rho*k/3` et déclarer le même choix aux
frontières.

### Preuves bornées et limites

`test_sst_integration_gaps` contient les oracles de couverture complète et
d'atomicité avant initialisation, un gradient affine avec BC réelles, le
contre-exemple de faux résidu après plancher, un premier prédicteur à trois
cellules avec flux non nul, un rejet après commit SST suivi d'un retry, et une
réhydratation DAT de l'état primaire suivie d'un premier prédicteur. Le fixture
à parois mobiles vérifie un raccordement logiciel ; il ne valide pas un canal
turbulent ni la convergence RANS globale.

La MMS du terme transposé impose `U=(y,0,0)` et
`mu=1+x^2*(1-x)^2`, donc une force exacte
`(0,2*x*(1-x)*(1-2*x),0)` ; elle compare les erreurs sur 16, 32 et 64 cellules,
le bilan des flux et la limite constante. Sa dérivée de viscosité s'annule aux
frontières : elle ne qualifie pas une loi de paroi, des variations arbitraires
de viscosité en frontière ni les maillages non orthogonaux. Le traitement
explicite doit encore être étudié pour les forts contrastes et les difficultés
de convergence des cas physiques.

DAT v4 conserve `U/p/k/omega`, mais pas le flux de face autoritaire. Le test de
réhydratation ne prouve donc pas la reprise d'une trajectoire couplée générale.
Restent notamment la MMS des deux équations SST sur au moins trois maillages,
les qualifications DNS canal, plaque plane puis NACA0012, les lois de paroi et
`y+`, les reprises complètes avec flux/historique, et les parcours MPI. La
qualification du système turbulence-énergie-rayonnement reste distincte des
tests de raccordement des champs `nu_t` et `lambda_eff`.


## 12. Production outer-loop SST runtime (PR pending)
- `IncompressibleSolverControls::sst_runtime` is an explicit opt-in runtime seam. When absent, the legacy fixed-viscosity path is unchanged.
- When present, the caller must provide a validated `SSTProductionState` and SST `TurbulenceTransportControls`; initialization from declared case data or DAT restart remains explicit through the existing initialization/restart helpers. Carrier and SST density/kinematic viscosity must agree exactly. No implicit SST initial values are fabricated.
- Before the first momentum assembly, the solver refreshes wall distance, strain rate and `nu_t` from the actual initialized/restarted carrier field. The outer iteration then advances SST using the pressure-corrected authoritative face mass flux and the explicitly supplied omega face values when configured. A failed transport step raises the existing retryable-iteration path; the enclosing retry restores the SST snapshot together with carrier rollback.
- After the carrier/SST transaction commits, the refreshed `nu_t` is converted to `mu_eff = rho * (nu + nu_t)` for the next momentum assembly. SST convergence is an additional hard gate based on the transport solver's convergence status, finite equation residuals, and zero non-finite bound events. Raw dimensional SST residuals are not mixed into the normalized carrier convergence metric; carrier, continuity, and QoI gates are not relaxed.
- This is integration scaffolding, not permission to enable the general RANS selector or a claim of physical qualification. Restart/state lifecycle and production regression coverage must be demonstrated by exact-head CI before merge.


## 14. Contrat géométrique SST — projection normale signée (PR #1172)

Les calculs de distance normale aux faces murales ne doivent pas masquer une
orientation incohérente par une valeur absolue. La projection signée entre le
vecteur centre-cellule/centre-face et la normale unitaire doit respecter la
convention sortante et être strictement positive ; une projection nulle,
négative ou non finie est rejetée. Cette validation géométrique est décrite
dans la fiche dédiée `docs/audits/20-distance-geometrique-bvh.md`.

Les gradients WLS contraints aux frontières sont disponibles uniquement par
opt-in explicite dans le chemin SST. Le chemin Green–Gauss historique reste
le défaut. L'exactitude affine locale sur maillage skew n'est pas une
qualification du modèle SST : les campagnes TUR-CHANNEL, TUR-FLATPLATE et
TUR-NACA0012, les bilans et la convergence de la boucle externe restent
indispensables avant toute promotion physique.

- 2026-11-04 — PR #1172 : cohérence du contrat des normales signées et du
  chemin WLS frontière opt-in explicitée ; aucune qualification RANS ajoutée.

## 2026-12-12 — Fixed-mesh SST geometry reuse (experimental)

The steady production solve may reuse its existing `FvGeometry` and a single exact BVH wall-distance vector for the lifetime of that invocation. `SSTFixedMeshGeometry` is bound to the mesh and selected wall patches; it is not a persistent or global cache. Transient and standalone callers retain reconstruction. Gradients, blending and transport are still evaluated on every trial; transactional rollback is unchanged. `CFDX_SST_REBUILD_GEOMETRY=1` selects the independent reconstruction path for A/B comparison. The persisted SST CLI test requires identical cell and face checkpoint values and validates the cache trace. No physical qualification or measured speedup is claimed before exact-head CI and matched benchmarks.
