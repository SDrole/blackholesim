# Lire les chiffres de BlackHoleSim

Cette fiche couvre le solveur de l'axe 5 et ses 18 tests CTest. Les annexes reprennent les valeurs imprimées le 24 novembre 2026, dans la précision d'affichage des exécutables. Elles incluent aussi les calculs longs cités dans le bilan. Ce relevé s'appuie sur les journaux enregistrés lors des essais sur l'Asus.

## Densité, champ du cœur et orbites

Le tore est l'anneau de gaz autour du trou noir. Le **cœur** désigne la partie dense de cet anneau. L'**atmosphère** est du gaz très dilué placé autour du tore pour que le solveur puisse faire évoluer toutes les cellules. Les régions restent dessinées au même endroit pendant toute une comparaison, même si le gaz se déplace.

| Ce que dit le programme | Comment le lire |
|---|---|
| `ρ`, `rho` | Densité du gaz dans son propre référentiel. La densité maximale du tore analytique initial vaut 1. Dans le test S7, l'atmosphère commence à 0,000001 dans cette unité. Pour exprimer une densité en kg/m³, il faudrait choisir une densité physique de référence. |
| `core`, `surface`, `atmosphere` | Masques S7 définis par la densité analytique initiale avant ajout de l'atmosphère. Cœur pour ρ ≥ 0,2, surface pour 0,000001 < ρ < 0,2, atmosphère pour ρ ≤ 0,000001. Le test hydro S4 utilise un découpage différent, avec un seuil de cœur à 0,1. |
| `u`, `p`, `Γ` | Énergie interne par unité de volume, pression et indice du gaz. Pour le tore, Γ = 4/3 et p = u/3. L'atmosphère magnétisée commence à u = 10⁻⁸. |
| `B`, `paired_B_L2` | B est le vecteur champ magnétique. Le second nombre compare les trois composantes du champ dans une région entre deux calculs au même instant. Au cœur, **0,0142365 = 1,42 % d'écart** dans le contre-test à une demi-orbite. Le code affiche ici une différence relative de champ. Une intensité en gauss demanderait une échelle physique. |
| `paired_rho_L1`, `paired_p_L1` | Somme volumique des écarts absolus de densité ou de pression, divisée par la somme volumique correspondante du calcul nominal. **0,218254 = 21,83 % d'écart de densité** dans l'atmosphère entre les deux calculs à T/2. |
| `paired_velocity_rms` | Écart quadratique moyen entre les vecteurs vitesse des deux calculs, pondéré par la densité nominale et le volume propre. 0,033106 dans l'atmosphère correspond à 3,31 % de la vitesse de la lumière. |
| `grid`, `N`, `cells` | Nombre de cellules. 96×64 signifie 96 en rayon et 64 en angle polaire, soit 6 144. Dans ce calcul S7, 446 appartiennent au cœur, 1 346 à la surface et 4 352 à l'atmosphère. |
| `r`, `θ`, `φ`, `a/M` | Rayon en unités GM/c², angle depuis l'axe, angle autour de l'axe et rotation sans dimension du trou noir. Pour le tore, a/M = 0,9375, le bord interne analytique est à 6 et la pression initiale culmine à 12. |
| `orbits`, `t/T`, `steps`, `seconds` | T est la période orbitale de référence **au maximum de pression**, environ 267,08 GM/c³. T/8 vaut un huitième de cette période et T/2 une demi-période. Le gaz à d'autres rayons tourne à d'autres vitesses. `steps` compte les pas d'intégration et `seconds` indique le temps écoulé sur l'ordinateur. |

### Exemple complet à mi-orbite

Deux tores 96×64 partent du même état. Dans l'un on double l'énergie ajoutée chaque fois qu'une inversion échoue et qu'une réparation thermique est possible. La paire a pris 260,103 secondes. Les écarts ci-dessous comparent les deux résultats finaux.

| Région | Densité | Pression | Vitesse RMS, en fraction de c | Champ magnétique |
|---|---:|---:|---:|---:|
| Cœur | 0,0741 % | 0,1121 % | 0,000285 | 1,424 % |
| Surface | 0,1327 % | 0,2694 % | 0,001399 | 5,007 % |
| Atmosphère | 21,825 % | 30,399 % | 0,033106 | 22,580 % |

Cette paire à T/2 se lance séparément. Les deux tests automatiques du tore magnétisé utilisent **48×32 et T/8**. Les annexes donnent les deux branches pour chaque essai.

## Autres colonnes du tore magnétisé

| Affichage | Ce que le nombre mesure |
|---|---|
| `u_min`, `floors` | Borne inférieure de l'énergie interne et nombre d'interventions pour la respecter. Valeur nominale 10⁻⁹, abaissée à 10⁻¹⁰ dans la variante `--compare`. Une cellule peut compter plusieurs fois, y compris aux deux étages d'un pas de temps. |
| `repairs` | Nombre d'inversions impossibles pour lesquelles le solveur a pu construire un état physique en augmentant l'énergie à masse, quantité de mouvement et champ conservés fixés. |
| `rho,W,sigma` | Trois **compteurs**. Ils indiquent les interventions du plancher de densité (10⁻⁷), du plafond de facteur de Lorentz W (50) et du plafond de magnétisation σ (100). W traduit l'effet relativiste de la vitesse. σ = b²/ρ rapporte la force du champ dans le repère du fluide à la densité de masse, en unités du code. |
| `floor_E/M0`, `repair_E/M0` | Énergie de Killing apportée dans la région par le plancher thermique et par la réparation, cumulée avec les poids de l'intégrateur. M₀ est la masse initiale du gaz sur le domaine par radian d'azimut. Les deux colonnes expriment des fractions de M₀c². |
| `added_E/M0`, `boundary_E/M0` | Variation d'énergie due à l'ensemble des corrections et énergie nette entrée par les frontières. Le bilan tient aussi compte d'éventuelles corrections de densité ou de vitesse. |
| `mass_residual`, `energy_residual` | Différence qui subsiste entre la variation mesurée et celle expliquée par les corrections et les bords, rapportée à M₀ ou M₀c². Un petit résidu indique que la comptabilité se ferme. |
| `div`, `peak_div` | Plus grande divergence magnétique discrète relevée aux sommets mesurés sur les pas acceptés, état initial inclus. En Kerr, le diagnostic porte sur le champ densitisé par la métrique. Il détecte si la grille crée des sources magnétiques artificielles. |
| `beta_ratio_max` | Normalisation initiale de la boucle magnétique. Le maximum de pression du gaz divisé par le maximum de pression magnétique vaut 100. Les deux maxima peuvent être dans des cellules différentes. |
| `poloidal_energy/initial` | Énergie du champ dans le plan rayon–angle polaire, rapportée à sa valeur initiale dans la bande équatoriale mesurée. À 96×64 et T/2, 0,479202 indique qu'il en reste environ 48 %. |
| `toroidal_energy/poloidal_initial` | Énergie du champ qui s'enroule autour de l'axe, rapportée à l'énergie **poloïdale** initiale dans la même bande. À 96×64 et T/2, elle atteint 5,13248 fois cette référence. |
| `Qtheta_median` | Nombre médian de cellules polaires par longueur d'onde MRI estimée, au voisinage de l'équateur à l'initialisation. 0,467, 0,846 et 1,676 aux trois grilles. C'est un indicateur de résolution. |
| `growth/Omega`, `peak_gain`, `max_log_error`, `q`, `seed` | Dans le test **distinct** de colonne locale, taux de croissance ajusté du mode rapporté à la rotation Ω, amplification maximale observée, écart maximal en logarithme à la prédiction, cisaillement imposé et amplitude initiale. À 128 cellules le taux vaut 0,74925 pour 0,75 attendu. |

### Ce qui déclenche réellement un échec du test du tore S7

- Le module des résidus de masse et d'énergie et le maximum de divergence doivent chacun rester sous 10⁻¹⁰ dans leurs unités respectives. Les compteurs régionaux doivent retrouver les compteurs globaux. Quand les limites sur ρ, W et σ sont inactives, la somme des énergies thermiques régionales doit retrouver l'énergie ajoutée à 10⁻¹² M₀c² près.
- Dans les simulations appariées, les écarts relatifs de densité et de pression au cœur doivent chacun rester sous 1 %, et l'écart RMS de vitesse sous 0,001 c. Sur le pilote CTest, le cœur doit compter zéro plancher thermique et zéro réparation. Les réparations doivent déposer de l'énergie à la fois en surface et dans l'atmosphère, et l'écart relatif de densité atmosphérique entre les deux branches doit dépasser 10⁻⁵.
- Le calcul exige une énergie poloïdale initiale positive et un rapport final fini. **Le pourcentage d'écart du champ au cœur, la densité comparée de l'atmosphère à T/2 et Qθ sont publiés comme diagnostics.** Le code ne leur applique pas de plafond d'acceptation MRI globale. [Conditions exécutées](../grmhd/tests_s7_loop.cpp)

## Comment lire les autres tests de la campagne

| Tests | Grandeurs et propriétés contrôlées |
|---|---|
| S0/S1, géométrie et consolidation | Grille, changements de coordonnées, métrique et inverse, déterminant, dérivées et symboles de Christoffel, régularité à l'horizon et près de l'axe, trajectoires et invariants des géodésiques. |
| S2, récupération hydro | Aller-retour des densités, énergies et vitesses. D est la densité conservée, Sᵢ la quantité de mouvement, τ l'énergie conservée hors masse au repos. Le test compare des identités indépendantes, mesure la perte de précision pour le gaz froid et vérifie les rejets d'états impossibles. |
| S3, évolution hydro en espace plat | Flux, vitesses d'onde et causalité, conservation de masse et d'énergie, chocs, propagation acoustique, erreurs L1/L2/L∞, ordre de convergence, symétries relativistes, planchers, reprises et annulations de pas, formation du vide, écriture et relecture HDF5. |
| S4, accrétion de Bondi–Michel et contre-test | Rayon sonique, débit de masse Ṁ, temps de transit du gaz, intégrale de Bernoulli, normalisation de la quadrivitesse. Dérives de ρ, p et de la vitesse radiale uʳ, écart maximal du débit à sa référence et dispersion radiale du débit, mesures finales et pires mesures échantillonnées, bilan de masse, minima, compteurs et ordres. Le contre-test retire une contribution de la source du moment. |
| S4, tore hydro et contre-test | Équilibre d'Euler initial, paramètre de rotation, rayon et angle du maximum de pression, déplacement du pic, erreurs de densité et de pression au cœur puis en surface, mouvements radiaux et polaires RMS, flux aux bords, masse injectée et échecs de récupération. Le contre-test affaiblit la contribution centrifuge. |
| S5, conversions magnétisées | Nombre de cas, limite B=0, faible champ, écarts des conservées, des flux et des primitives à une référence indépendante, magnétisation extrême, itérations, états froids et rejets non physiques. |
| S5, induction, chocs et ondes | Erreur du champ transporté, divergence avec et sans transport contraint, écart au profil immobile, erreur de densité des chocs, densité, pression totale, vitesse et champ des plateaux. Onde d'Alfvén, entropie des raréfactions et écarts entre grilles. |
| S5, Kerr | Écart des flux au calcul tensoriel indépendant. Dérive d'une atmosphère magnétisée stationnaire en Schwarzschild sur trois grilles et maximum de divergence. |
| S6, limites et anneau | Facteur de Lorentz et magnétisation après plafonnement, erreur de moment après réparation, compteurs, parité polaire, bilan de masse et divergence. Sur l'anneau, transport à travers la jonction périodique, erreur globale et près du raccord. |

Dans les sorties, une erreur L1 agrège les écarts absolus, une L2 donne davantage de poids aux grands écarts et une L∞ retient le plus grand. RMS signifie racine de la moyenne des carrés. Les pondérations et normalisations dépendent du test. `err` et `tol` désignent l'erreur mesurée et le seuil du contrôle qui figure sur la ligne. `1e-6` se lit « un millionième ». Un contre-test réussit lorsque le diagnostic détecte le défaut introduit.

Pour revoir les chiffres pendant une nouvelle campagne, depuis le terminal configuré pour le build CPU :

~~~powershell
ctest --test-dir build/mhd-cpu -V
.\build\mhd-cpu\grmhd_s7_loop.exe 96 0.5 --repair-control
~~~

Les réglages de compilation et les définitions détaillées des autres critères se trouvent dans les [mesures de Bondi–Michel](S4_BONDI_MICHEL.md), du [tore hydro](S4_FISHBONE_MONCRIEF.md) et de la [campagne magnétisée](S5_S7_VALIDATION.md).

## Annexe A — sorties des 18 tests automatiques

Les blocs suivent la numérotation CTest. Chaque bloc contient la sortie de son exécutable.

### 1. grmhd_s1

Temps CTest : 0.03 s. Test réussi.

~~~text
=====================================================================
  GRMHD S0-S1 : grille MKS + metrique de Kerr-Schild
=====================================================================
  [OK  ] T1 inverse metrique  g*ginv = I                 err = 4.478e-16  (tol 1.0e-10)
  [OK  ] T2 sqrt(-g) vs Sigma*sin(theta)                 err = 6.042e-16  (tol 1.0e-12)
  [OK  ] T3 compatibilite metrique  grad_g = 0           err = 8.468e-16  (tol 1.0e-07)
  [OK  ] T4 symetrie Gamma^l_{mu nu} = Gamma^l_{nu mu}   err = 0.000e+00  (tol 1.0e-14)
  [OK  ] T5 stationnaire + axisymetrique (d_t g = d_phi g = 0)  err = 0.000e+00  (tol 1.0e-16)
  [OK  ] T6 KS regulier a l'horizon (composantes finies)  err = 0.000e+00  (tol 1.0e-15)
       (contraste : en Boyer-Lindquist, g_rr ~ 4.00e+300 a r+)
  [OK  ] T8a conservation p_t (Killing d_t) le long des geodesiques  err = 2.983e-13  (tol 1.0e-08)
  [OK  ] T8b conservation p_phi (Killing d_phi)          err = 2.844e-11  (tol 1.0e-08)
  [OK  ] T8c caractere nul g_munu p^mu p^nu = 0 preserve  err = 5.596e-13  (tol 1.0e-08)
  [OK  ] T7a aller-retour r <-> x1                       err = 4.263e-16  (tol 1.0e-14)
  [OK  ] T7b aller-retour theta <-> x2                   err = 1.665e-16  (tol 1.0e-12)
  [OK  ] T7c jacobien dr/dx1 vs differences finies       err = 2.047e-10  (tol 1.0e-08)
  [OK  ] T7d jacobien dtheta/dx2 vs differences finies   err = 1.036e-10  (tol 1.0e-08)
  [OK  ] T7e maillage theta monotone (dtheta/dx2 > 0)    err = 0.000e+00  (tol 1.0e-15)
  [OK  ] S0 grille MKS (bornes, theta valide, indexation)  err = 0.000e+00  (tol 1.0e-15)
       (r_interne = 1.1895, r+ = 1.4359  -> frontiere DANS l'horizon)

  H1 -- contrat d'echec de christoffel()
  [OK  ] H1a point KS valide -> succes                  
  [OK  ] H1b Gamma non trivial en point valide          
       (singularite annulaire (r=0, th=pi/2) : ECHEC signale)
       (r non fini (NaN) : ECHEC signale)
       (r infini : ECHEC signale)
  [OK  ] H1c aucune entree invalide ne renvoie du bruit fini 
  [OK  ] H1d Gamma remis a zero quand l'echec est signale 
  [OK  ] H1e le chemin d'echec est REELLEMENT atteignable 

  H2 -- domaine des parametres de Kerr
  [OK  ] H2a cas admis acceptes (r+ + r- = 2M, r+ r- = a^2) 
       (extremal a=M : r+ = 1, r- = 1)
  [OK  ] H2b cas extremal |a|=M supporte, r+ = r- = M   
  [OK  ] H2c M<=0 ou |a|>M rejetes explicitement        
  [OK  ] H2d hors domaine -> NaN, pas un horizon plausible 
---------------------------------------------------------------------
  TOUS LES TESTS PASSENT -- S0/S1 valides, S2 peut demarrer.
=====================================================================
~~~

### 2. grmhd_s1_consolidation

Temps CTest : 0.03 s. Test réussi.

~~~text
=====================================================================
  S1 CONSOLIDATION : schema de derivation + croisement KS <-> BL
=====================================================================

  BLOC A -- verification du schema de differentiation
  [OK  ] A1a d_r g : differences finies vs pas complexe        err = 7.616e-11  (tol 1.0e-08)
  [OK  ] A1b d_th g : differences finies vs pas complexe       err = 1.577e-10  (tol 1.0e-08)
       balayage du pas h (derivee d_r g, spin 0.9, r=4, th=1) :
         h = 1e-02  ->  err = 8.395e-08
         h = 1e-03  ->  err = 8.394e-10
         h = 1e-04  ->  err = 8.524e-12
         h = 1e-05  ->  err = 3.786e-11
         h = 1e-06  ->  err = 8.227e-11
         h = 1e-07  ->  err = 5.839e-10
         h = 1e-08  ->  err = 9.265e-09
         h = 1e-09  ->  err = 8.274e-08
         h = 1e-10  ->  err = 3.756e-07
         h = 1e-11  ->  err = 2.596e-06
         h = 1e-12  ->  err = 2.135e-04
       optimum empirique : h = 1e-04 (err 8.52e-12) ; h de production = 1e-6
  [OK  ] A2 h de production dans le plateau du balayage        err = 9.651e+00  (tol 1.0e+03)
  [OK  ] A3a g(-theta) == g(theta) : pas de reflexion a l'axe  err = 0.000e+00  (tol 1.0e-15)
       d_th g pres de l'axe -- trois normalisations :
         theta      |err| abs    rel/|d_th g|   rel/max|g|     max|d_th g_ref|
         1e-07      3.515e-10    1.046e-04      2.091e-11      3.362e-06
         1e-06      9.948e-11    2.959e-06      5.918e-12      3.362e-05
         1e-05      3.744e-10    1.114e-06      2.227e-11      3.362e-04
         1e-04      1.921e-10    5.714e-08      1.143e-11      3.362e-03
         1e-03      5.623e-10    1.673e-08      3.345e-11      3.362e-02
         1e-02      4.825e-10    1.435e-09      2.870e-11      3.362e-01
         1e-01      5.667e-10    1.696e-10      3.373e-11      3.341e+00
  [OK  ] A3b erreur ABSOLUE de d_th g bornee jusqu'a l'axe     err = 5.667e-10  (tol 1.0e-07)
  [OK  ] A3c erreur relative a max|g| (echelle non evanescente)  err = 3.373e-11  (tol 1.0e-09)
       erreur relative sur les Christoffels pres de l'axe :
         theta = 1e-05     err_rel(Gamma) = 6.202e-13   (max|Gamma| = 1.000e+05)
         theta = 1e-04     err_rel(Gamma) = 6.183e-13   (max|Gamma| = 1.000e+04)
         theta = 1e-03     err_rel(Gamma) = 7.077e-13   (max|Gamma| = 1.000e+03)
         theta = 1e-02     err_rel(Gamma) = 2.199e-12   (max|Gamma| = 1.000e+02)
         theta = 1e-01     err_rel(Gamma) = 6.050e-12   (max|Gamma| = 9.969e+00)
         theta = 5e-01     err_rel(Gamma) = 2.876e-11   (max|Gamma| = 2.120e+00)
  [OK  ] A3d Christoffels : erreur relative bornee jusqu'a 1e-5 rad  err = 2.876e-11  (tol 1.0e-08)

  BLOC B -- validation croisee contre l'oracle Boyer-Lindquist
       comparaison KS (Christoffels) vs BL (hamiltonien bhsim) :
         a=0    equatorial        r: 1.329e-14  th: 0.000e+00  p^r: 2.796e-13  | Carter(BL) 0.00e+00
         a=0.5  incline           r: 1.577e-13  th: 2.418e-13  p^r: 3.281e-12  | Carter(BL) 3.19e-15
         a=0.9  equatorial        r: 6.043e-14  th: 0.000e+00  p^r: 1.123e-13  | Carter(BL) 0.00e+00
         a=0.9  incline           r: 1.530e-12  th: 6.692e-13  p^r: 3.705e-12  | Carter(BL) 3.38e-15
         a=0.998 proche horizon   r: 4.095e-14  th: 0.000e+00  p^r: 3.620e-13  | Carter(BL) 0.00e+00
  [OK  ] B1a accord KS vs BL sur (r, theta) a lambda=20        err = 1.530e-12  (tol 1.0e-06)
  [OK  ] B1b invariants KS (E, Lz, nullite) le long du trajet  err = 4.550e-11  (tol 1.0e-08)
  [OK  ] B1c Carter conservee cote BL (sanite de l'oracle)     err = 3.385e-15  (tol 1.0e-08)
       convergence de l'ecart KS<->BL (lambda_final = 10 fixe) :
         dl = 0.80000  ecart = 8.033e-08
         dl = 0.40000  ecart = 4.875e-09   ordre = +4.04 (regime troncature)
         dl = 0.20000  ecart = 3.156e-10   ordre = +3.95 (plancher atteint)
         dl = 0.10000  ecart = 2.724e-11   ordre = +3.53 (plancher atteint)
         dl = 0.05000  ecart = 4.088e-12   ordre = +2.74 (plancher atteint)
         dl = 0.02500  ecart = 1.040e-12   ordre = +1.97 (plancher atteint)
         dl = 0.01250  ecart = 1.444e-12   ordre = -0.47 (plancher atteint)
  [OK  ] B2a mesure effectuee dans le regime de troncature     err = 0.000e+00  (tol 1.0e-15)
  [OK  ] B2b ordre de convergence observe >= 3                 err = 0.000e+00  (tol 1.0e-15)
       (ordre max observe hors plancher : 4.04 ; le plateau final a
        ~1e-12 vient du plancher de differentiation des Christoffels,
        c'est attendu et non un echec)
---------------------------------------------------------------------
  CONSOLIDATION S1 VALIDEE -- la geometrie est verrouillee, S2 peut demarrer.
=====================================================================
~~~

### 3. grmhd_s2

Temps CTest : 0.21 s. Test réussi.

~~~text
=====================================================================
  S2 : primitives <-> conservees, HYDRODYNAMIQUE RELATIVISTE PURE
       (aucun champ magnetique a ce stade)
=====================================================================

  BLOC A -- round-trip massif et conditionnement
       round-trip P->U->P par regime (20000 cas chacun) :
         regime                             err rho    err u      err v      iters  ech.algo cond.
         v faible      (W-1 ~ 1e-8..1e-4)   4.19e-16   8.82e-03   2.65e-15   9      0       0
         moderement rel(W 1.01..2)          2.93e-15   2.46e-02   3.57e-15   58     0       0
         relativiste   (W 2..20)            2.34e-13   1.76e+00   1.96e-13   63     0       25
         ultrarel.     (W 20..1000)         5.22e-10   9.32e+02   5.14e-10   61     0       645
         froid         (u/rho ~ 1e-10)      1.10e-12   8.37e+02   1.04e-12   79     0       2089
         chaud         (u/rho >> 1)         1.77e-12   3.55e-12   1.69e-12   22     0       0
  [OK  ] A1 round-trip : rho et vitesse sur tous les regimes     err = 5.216e-10  (tol 1.0e-09)
  [OK  ] A2a AUCUN echec algorithmique (bracket/convergence)     0 echec algorithmique
       -> 2759 cas signales 'coldAtMachinePrecision' : succes NON FATAL
          (converged=true, failure=None, u=0 = meilleur etat
          representable). Comptabilises pour que S3 decide de sa
          politique de planchers en connaissance de cause.
       conditionnement de u : err(u) selon W et u/rho :
         W            u/rho          err rel u    chiffres perdus
         1            1e-08          6.80e-10     ~9.2 chiffres restants
         1            1e-04          3.34e-13     ~12.5 chiffres restants
         1            1e-01          6.94e-16     ~15.2 chiffres restants
         1            1e+00          2.22e-16     ~15.7 chiffres restants
         1            1e+03          1.14e-16     ~15.9 chiffres restants
         1.1          1e-08          1.23e-08     ~7.9 chiffres restants
         1.1          1e-04          8.91e-13     ~12.1 chiffres restants
         1.1          1e-01          1.11e-15     ~15.0 chiffres restants
         1.1          1e+00          2.22e-16     ~15.7 chiffres restants
         1.1          1e+03          0.00e+00     ~16.0 chiffres restants
         10           1e-08          1.22e-06     ~5.9 chiffres restants
         10           1e-04          4.35e-12     ~11.4 chiffres restants
         10           1e-01          5.13e-14     ~13.3 chiffres restants
         10           1e+00          1.55e-14     ~13.8 chiffres restants
         10           1e+03          5.50e-14     ~13.3 chiffres restants
         100          1e-08          2.12e-04     ~3.7 chiffres restants
         100          1e-04          1.71e-08     ~7.8 chiffres restants
         100          1e-01          5.80e-12     ~11.2 chiffres restants
         100          1e+00          5.96e-12     ~11.2 chiffres restants
         100          1e+03          1.00e-12     ~12.0 chiffres restants
  [OK  ] A3 err(u) dans le regime bien conditionne (u/rho>=1e-4, W<=10)  err = 4.350e-12  (tol 1.0e-10)
       -> DOMAINE MAL CONDITIONNE DOCUMENTE (non masque) : fluide tres
          froid (u/rho <~ 1e-8) a W eleve. Inherent a la formulation
          conservative (u = difference de grands termes), pas un bug.

  BLOC B -- oracles INDEPENDANTS
  [OK  ] B1a identite  D = rho W                                 err = 4.258e-16  (tol 1.0e-12)
  [OK  ] B1b identite  S_i = rho h W utilde_i                    err = 4.483e-15  (tol 1.0e-10)
  [OK  ] B1c identite  tau = rho h W^2 - p - D                   err = 5.766e-14  (tol 1.0e-09)
  [OK  ] B1d coherence du facteur de Lorentz rapporte            err = 3.517e-16  (tol 1.0e-14)
  [OK  ] B2a fluide au repos : D=rho, tau=u (forme close)        err = 0.000e+00  (tol 1.0e-12)
  [OK  ] B2b fluide froid : inversion algebrique explicite       err = 1.660e-11  (tol 1.0e-09)
       5000 cas compares a la reference long double (bisection pure,
       algebre naive conservee pour l'independance)
  [OK  ] B3a rho vs reference long double                        err = 2.770e-12  (tol 1.0e-11)
  [OK  ] B3c W   vs reference long double                        err = 2.770e-12  (tol 1.0e-11)
  [OK  ] B3b u : ecart / borne de conditionnement predite        err = 5.251e+00  (tol 5.0e+01)
       -> rapport max observe/predit = 5.25  (borne 1/2*eps*(kappa+2W^2))
          0 cas a kappa > 1e10 (u sous le plancher numerique de la
          representation conservative), ecart max sur u = 0.00e+00

  BLOC C -- limites physiques et robustesse
       limite newtonienne : tau vs (u + 1/2 rho v^2) :
         v = 1e-04     tau = 1.005000e-06  newtonien = 1.005000e-06  ecart/v^2 = 1.668
         v = 1e-03     tau = 1.500002e-06  newtonien = 1.500000e-06  ecart/v^2 = 1.528
         v = 1e-02     tau = 5.100642e-05  newtonien = 5.100000e-05  ecart/v^2 = 1.258
  [OK  ] C1 limite newtonienne : ecart d'ordre v^2 (rapport borne)  err = 1.668e+00  (tol 5.0e+00)
       rejet des etats conserves inadmissibles :
         densite negative D<0             -> REJETE (D <= 0)
         moment > energie (|S|>E)         -> REJETE (E <= |S| (etat conserve inadmissible))
         entree NaN                       -> REJETE (entree non finie (NaN/Inf))
         energie insuffisante             -> REJETE (resultat hors domaine physique)
  [OK  ] C2 tous les etats inadmissibles sont rejetes, non repares  
       frontiere d'admissibilite : 36 cas, 36 converges, 35 iterations max, residu max 1.33e-08
  [OK  ] C3a aucun etat non physique retourne pres de la frontiere  
  [OK  ] C3b convergence sur toute la frontiere testee           

  BLOC D -- diagnostic de conditionnement (froid a la precision machine)
       U(u=0) vs U(u=delta) : a partir de quel delta les etats
       conserves deviennent-ils IDENTIQUES en double ?
         W        delta/rho    dD (ulp)       dS (ulp)       dtau (ulp)
         10       1e-12        0.0            9335.0         9359.0
         10       1e-14        0.0            93.0           94.0
         10       1e-16        0.0            1.0            1.0
         10       1e-18        0.0            0.0            0.0
         10       1e-20        0.0            0.0            0.0
         100      1e-12        0.0            7330.0         7330.0
         100      1e-14        0.0            73.0           73.0
         100      1e-16        0.0            1.0            2.0
         100      1e-18        0.0            0.0            0.0
         100      1e-20        0.0            0.0            0.0
  [OK  ] D1 existence d'un domaine strictement indistinguable    des etats u>0 donnent un U bit-a-bit identique a u=0
       -> CONCLUSION : pour delta/rho <= 1e-18 (dans la plage testee),
          U(u=delta) est BIT A BIT identique a U(u=0). La distinction
          est donc MATHEMATIQUEMENT IMPOSSIBLE apres conversion en
          double : ce n'est pas une limite de notre inversion. Le
          recovery retourne u=0 (meilleur etat representable) et pose
          coldAtMachinePrecision pour que S3 le sache.
  [OK  ] D2a fluide chaud : drapeau NON pose                     
  [OK  ] D2b fluide froid : succes + u negligeable + drapeau + failure=None  
  [OK  ] D2c etat sous le seuil : succes non fatal, signale      
       -> le drapeau est un DIAGNOSTIC, pas un echec : converged=true,
          failure=None. S3 pourra compter ces cellules et decider.
---------------------------------------------------------------------
  145036 cas testes au total.
  S2 VALIDE -- inversion hydro robuste, S3 peut demarrer.
=====================================================================
~~~

### 4. grmhd_s3

Temps CTest : 4.74 s. Test réussi.

~~~text
=====================================================================
  S3 : solveur SRHD 1D en espace plat (Minkowski)
=====================================================================

  A -- flux physiques (avant toute reconstruction)
  [OK  ] A1 fluide au repos : F = (0, p, 0, 0, 0)              err = 0.000e+00  (tol 1.0e-15)
  [OK  ] A2 advection : F_D = D v exactement                   err = 1.654e-16  (tol 1.0e-15)
  [OK  ] A3 transverse : F_{S_y} = S_y v^x (pas de p hors diagonale)  err = 0.000e+00  (tol 1.0e-15)
  [OK  ] A4 identite F_tau : (tau+p)v == S^x - D v^x           err = 7.243e-16  (tol 1.0e-13)
       limite newtonienne du flux de moment :
         v = 1e-03     F_Sx = 6.76668343e-05  newtonien = 6.76666667e-05  ecart/v^2 = 2.478
         v = 1e-02     F_Sx = 1.66693336e-04  newtonien = 1.66666667e-04  ecart/v^2 = 1.600
         v = 1e-01     F_Sx = 1.01693603e-02  newtonien = 1.00666667e-02  ecart/v^2 = 1.020
  [OK  ] A5 limite newtonienne : ecart d'ordre v^2 (rapport borne)  err = 2.478e+00  (tol 5.0e+01)

  B -- vitesses caracteristiques relativistes
  [OK  ] B1 v->0 : lambda_pm = +/- c_s                         err = 0.000e+00  (tol 1.0e-14)
  [OK  ] B2 c_s->0 : advection pure (lambda = v)               err = 1.110e-16  (tol 1.0e-15)
  [OK  ] B3 sans transverse == addition relativiste (oracle algebrique)  err = 3.331e-16  (tol 1.0e-13)
       causalite verifiee sur 1815 etats (avec vitesse transverse)
  [OK  ] B4 |lambda| < 1 partout (causalite)                   
       contre-exemple (vx=0.9, vt=0.3, c_s=0.5752) :
         naif v+c_s = 1.4752  (SUPERLUMINIQUE !)   |  correct lambda+ = 0.9613

  C -- solveur de Riemann HLLE isole
  [OK  ] C1 consistance : F_HLLE(U,U) == F_phys(U)             err = 2.617e-16  (tol 1.0e-15)
  [OK  ] C2 supersonique droite : flux = amont gauche exact    err = 0.000e+00  (tol 1.0e-15)
  [OK  ] C3 symetrie miroir des flux                           err = 0.000e+00  (tol 1.0e-13)
  [OK  ] C4 flux fini en regimes relativistes extremes         

  D -- conservation globale discrete et contrat sur U
       domaine periodique, 76 pas : dSum(D)=2.198e-16 dSum(Sx)=2.961e-15 dSum(tau)=8.544e-16
       floors: rho=0 u=0 | coldAtMachinePrec=0 | recoveryFail=0
  [OK  ] D1 conservation de sum(D) (periodique)                err = 2.198e-16  (tol 1.0e-12)
  [OK  ] D2 conservation de sum(tau) (periodique)              err = 8.544e-16  (tol 1.0e-12)
  [OK  ] D3 aucun floor necessaire sur un probleme lisse       
  [OK  ] D4 aucun echec de recovery                            
  [OK  ] D5 aucun fallback de reconstruction (instrumente)     
  [OK  ] D6 aucune resynchronisation U<-P (schema reste conservatif)  
       reconstructionFallbacks=0  conservativeResyncs=0
  [OK  ] D7a aucune resynchronisation sur un probleme sain     
  [OK  ] D7b un pas de duree nulle laisse U bit-a-bit identique  
  [OK  ] D7c aucun echec de recovery (politique Abort active)  

  D8/D9/D10 -- chemins d'echec REELLEMENT forces
  [OK  ] D8a un pas sain reussit avant injection               
  [OK  ] D8b le pas est signale en echec                       
  [OK  ] D8c le temps n'a PAS avance                           
  [OK  ] D8d etat intact (echec precoce, etage 1 -- NON discriminant)  
  [OK  ] D8e l'echec est comptabilise (telemetrie rejetee)     
  [OK  ] D8e2 compteurs 'acceptes' restaures par le rollback   
  [OK  ] D8f aucune resynchronisation non conservative sous Abort  
       Abort : failure='E <= |S| (etat conserve inadmissible)' cellule=9 etage=1 | t inchange=0.0062500000000000003
  [OK  ] D8g advanceTo s'arrete immediatement et n'avance pas le temps  
  [OK  ] D8h0 controle : un pas sain modifie bien l'etat       
  [OK  ] D8h1 l'echec est bien detecte a l'ETAGE 2             
  [OK  ] D8h2 le temps n'a pas avance                          
  [OK  ] D8h3 U restaure a l'identique (bit a bit)             
  [OK  ] D8h4 P restaure a l'identique (bit a bit)             
       Rollback etage 2 : max|dU|=0.000e+00  max|dP|=0.000e+00  t inchange=0.0062500000000000003
  [OK  ] D11a controle : l'injection produit bien des floors a l'etage 1  
  [OK  ] D11b echec bien signale a l'etage 2                   
  [OK  ] D11c le temps n'a pas avance                          
  [OK  ] D11d etat restaure a l'identique                      
  [OK  ] D11e diagnostics 'acceptes' restaures par le rollback  
  [OK  ] D11f la tentative rejetee est comptee                 
  [OK  ] D11g les floors de l'etage 1 sont conserves en telemetrie  
  [OK  ] D11h l'echec de recovery est en telemetrie, pas dans 'accepte'  
       Accepte : floors=20 recFail=0 | Rejete : pas=1 floors=1 recFail=1
  [OK  ] D9a sous Fallback, le pas se poursuit                 
  [OK  ] D9b le temps a avance                                 
  [OK  ] D9c l'echec est compte                                
  [OK  ] D9d la non-conservation est comptabilisee             
       Fallback : recoveryFailures=3  conservativeResyncs=2  t=0.0125
  [OK  ] D10a le solveur etait bien en echec avant reinitialisation  
  [OK  ] D10b initialize() remet ok_ a vrai                    
  [OK  ] D10c initialize() remet les compteurs a zero          
  [OK  ] D10c2 initialize() remet la telemetrie rejetee a zero  
  [OK  ] D10d initialize() remet le temps a zero               
  [OK  ] D10e le solveur reinitialise avance normalement       

  E -- convergence sur solution LISSE
       advection d'une perturbation lisse (v=0.20, t=0.50, amp=1e-03) :
         nx     L1           L2           Linf         ordre L1
         50     1.4917e-06   2.2745e-06   7.9709e-06      -  0.00
         100    3.6946e-07   6.4104e-07   2.5714e-06   2.01
         200    8.5536e-08   1.7760e-07   8.9268e-07   2.11
         400    2.0253e-08   5.0471e-08   3.1124e-07   2.08
  [OK  ] E1 mesure effectuee au-dessus du plancher d'arrondi   
  [OK  ] E2 ordre de convergence PLM+SSPRK2 >= 1.7             err = 0.000e+00  (tol 1.0e-15)
       -> ordre max observe : 2.11 (attendu ~2 pour PLM/MC sur solution lisse ;
          le limiteur ecrete les extrema, ce qui degrade legerement l'ordre)

  F -- tubes a choc vs oracle de Riemann EXACT
       verification des relations de saut de l'oracle (RH) :
         p_post=2        Vs=0.780642 Ws^2=2.560e+00  RH: masse 2.84e-16  moment 2.22e-16  energie 3.16e-16
         p_post=10       Vs=0.936353 Ws^2=8.114e+00  RH: masse 9.49e-16  moment 1.78e-16  energie 5.69e-16
         p_post=1000     Vs=0.999393 Ws^2=8.245e+02  RH: masse 2.41e-11  moment 8.27e-12  energie 8.37e-12
  [OK  ] F0 oracle : relations de Rankine-Hugoniot verifiees   err = 2.408e-11  (tol 1.0e-10)
       convergence de la quadrature RK4 vers la forme CLOSE :
         N        |v_RK4 - v_close| ordre
         250      2.0322e-12         -  0.00
         500      1.2779e-13       3.99
         1000     9.2149e-15       3.79
         2000     1.5543e-15       2.57
         4000     5.5511e-15       -1.84
         8000     1.6653e-15       1.74
       -> v (forme close) = 0.7139902662905926
  [OK  ] F0b la quadrature converge vers la forme close (ordre >= 3)  
          ordre max observe : 3.99 — la forme CLOSE est donc la
          limite exacte de l'integration ; c'est elle qu'utilise le
          solveur, sans erreur de quadrature residuelle.
       -> p* = 1.447685806366694e+00   v* = 7.139902528724025e-01   (residu 0.00e+00, 54 iterations)
  [OK  ] F0c le garde-fou de vitesse de l'oracle ne s'est jamais declenche  0 declenchement
       tubes a choc, comparaison a l'oracle EXACT :
         MM1 choc modere        nx=800  t=0.35 CFL=0.40 | L1: rho 1.823e-02  p 7.218e-03  v 1.616e-03
           p*=1.447686e+00 v*=7.139903e-01 | pas=649 | floors=0 coldFlag=0 recFail=0
           reconFallbacks=0  Uresyncs=0  solverOk=oui
           -> L1(rho) decroissante avec la resolution : OUI
         MM2 blast fort         nx=800  t=0.35 CFL=0.40 | L1: rho 7.792e-02  p 6.008e-01  v 6.480e-03
           p*=1.859708e+01 v*=9.604096e-01 | pas=698 | floors=0 coldFlag=0 recFail=0
           reconFallbacks=0  Uresyncs=0  solverOk=oui
           -> L1(rho) decroissante avec la resolution : OUI
         MM3 avec v initial     nx=800  t=0.30 CFL=0.40 | L1: rho 9.380e-03  p 6.159e-03  v 6.339e-04
           p*=6.259321e+00 v*=-1.976005e-01 | pas=485 | floors=0 coldFlag=0 recFail=0
           reconFallbacks=0  Uresyncs=0  solverOk=oui
           -> L1(rho) decroissante avec la resolution : OUI
  [OK  ] F1 tubes a choc : erreurs finies et decroissantes     
  [OK  ] F2 aucun echec de recovery sur les tubes              
  [OK  ] F2b tous les solveurs terminent sans abandon          
       -> cumul sur tous les tubes/resolutions : floors=0  reconFallbacks=0  Uresyncs=0
         PCM (1er ordre)        nx=400  t=0.35 CFL=0.40 | L1: rho 1.797e-01  p 1.450e-01  v 1.977e-02
           p*=1.447686e+00 v*=7.139903e-01 | pas=324 | floors=0 coldFlag=0 recFail=0
           reconFallbacks=0  Uresyncs=0  solverOk=oui
         PLM/MC (2e ordre)      nx=400  t=0.35 CFL=0.40 | L1: rho 3.252e-02  p 1.435e-02  v 3.243e-03
           p*=1.447686e+00 v*=7.139903e-01 | pas=325 | floors=0 coldFlag=0 recFail=0
           reconFallbacks=0  Uresyncs=0  solverOk=oui
  [OK  ] F3 mode 1er ordre disponible et stable                
  [OK  ] F4 PLM plus precis que PCM (L1 rho)                   
       -> L1(rho) : PCM 1.7965e-01  vs  PLM 3.2523e-02  (gain x5.52)

  G -- invariance par boost de Lorentz
       invariance des scalaires du fluide sous boost :
         v_boost=0.00  W=1.0000  err(rho)=0.00e+00 err(u)=1.31e-16 |u.u+1|=0.00e+00
         v_boost=0.30  W=1.0483  err(rho)=0.00e+00 err(u)=1.31e-16 |u.u+1|=1.11e-16
         v_boost=0.70  W=1.4003  err(rho)=0.00e+00 err(u)=0.00e+00 |u.u+1|=0.00e+00
         v_boost=0.95  W=3.2026  err(rho)=1.78e-15 err(u)=5.75e-15 |u.u+1|=0.00e+00
         v_boost=0.99  W=7.0888  err(rho)=2.84e-15 err(u)=6.92e-15 |u.u+1|=0.00e+00
  [OK  ] G1 rho invariant sous boost (scalaire)                err = 2.842e-15  (tol 1.0e-12)
  [OK  ] G2 u invariant sous boost (scalaire)                  err = 6.923e-15  (tol 1.0e-10)
  [OK  ] G3 normalisation u^mu u_mu = -1                       err = 1.110e-16  (tol 1.0e-13)
         boost du probleme (vb=0.40) : p* invariant a 0.00e+00,
           v* suit l'addition relativiste a 1.11e-16
  [OK  ] G4a p* invariant sous boost du probleme               err = 0.000e+00  (tol 1.0e-09)
  [OK  ] G4b v* suit l'addition relativiste                    err = 1.110e-16  (tol 1.0e-09)

  H -- serialisation HDF5
  [OK  ] H1 ecriture HDF5                                      
  [OK  ] H2 relecture HDF5                                     
  [OK  ] H3 dimensions coherentes                              
  [OK  ] H4 aller-retour de TOUS les datasets (RHO,UU,U1,U2,U3,x)  err = 0.000e+00  (tol 1.0e-15)
  [OK  ] H5 temps serialise                                    err = 0.000e+00  (tol 1.0e-15)
  [OK  ] H6 gamma serialise                                    err = 0.000e+00  (tol 1.0e-15)
  [OK  ] H7 attributs de provenance preserves                  
       -> bhsim_stage='S3-SRHD-flat'  metric='minkowski-cartesian-1d'
          absent_fields='B1,B2,B3 (no magnetic field before S5); a,lapse,shift,FMKS grid (flat space, no curved metric)'
       -> NOMS/CONVENTIONS preparant iharm (prims/RHO, UU, U1..U3),
          ce qui n'est PAS une compatibilite snapshot iharm complete :
          il manque B1..B3, la metrique/grille FMKS et le spin, et la
          geometrie est 1D cartesienne. Ces manques sont declares dans
          le fichier lui-meme, pas seulement dans la documentation.

  I -- domaine de l'oracle de Riemann (vide)
  [OK  ] I1 critere de vide -> limite newtonienne de Toro      err = 8.333e-07  (tol 1.0e-06)
  [OK  ] I2 sous le seuil : resolu, v*=0, p* decroissant vers 0  
       (v_crit symetrique = 0.367649 ; p* a 0.99*v_crit = 1.581e-12)
  [OK  ] I3a formation de vide detectee par le critere         
  [OK  ] I3b oracle refuse de resoudre (ok=false)              
  [OK  ] I3c cause explicite = VacuumFormed                    
  [OK  ] I4 entrees invalides -> InvalidInput                  

  J -- symetrie de l'oracle (flux de masse signe)
  [OK  ] J1 toutes les collisions symetriques sont resolues    
  [OK  ] J2 collision symetrique -> v* = 0 et rho*_L = rho*_R  err = 0.000e+00  (tol 1.0e-12)
  [OK  ] J3 branche de choc : symetrie miroir gauche/droite    err = 0.000e+00  (tol 1.0e-14)
  [OK  ] J4 MM1/MM2 inchanges vs valeurs publiees              err = 1.365e-05  (tol 1.0e-04)

  K -- convergence sur un MODE ACOUSTIQUE
  [OK  ] K0 vitesse du son relativiste (c_s > 0.4 c)           
  [OK  ] K1 l'onde s'est propagee (vs profil immobile)         
       (L1 vs solution acoustique = 1.068e-10 ; vs profil immobile = 7.484e-07)
       N= 32 ->  64 : L1 = 6.7562e-09 -> 1.7994e-09   ordre = 1.909
       N= 64 -> 128 : L1 = 1.7994e-09 -> 4.4232e-10   ordre = 2.024
       N=128 -> 256 : L1 = 4.4232e-10 -> 1.0677e-10   ordre = 2.051
  [OK  ] K2 ordre >= 1.8 sur TOUS les raffinements (mode acoustique)  
  [OK  ] K3 aucun clamp caracteristique sur l'onde acoustique  
       (diagnostic : c_s analytique = 0.5163977795, lambda+ solveur = 0.5163977795, ecart = 0.00e+00)

  L -- les garde-fous n'ont pas agi
       cs2Clamped=0 discNegative=0 denomDegenerate=0 lambdaClamped=0
  [OK  ] L1 aucun garde-fou de characteristicSpeeds n'a agi    
       clamp de detente de l'oracle : 0
  [OK  ] L2 aucun clamp de vitesse dans l'oracle de detente    
---------------------------------------------------------------------
  91 tests executes.
  S3 VALIDE -- solveur SRHD de reference etabli.
=====================================================================
~~~

### 5. grmhd_s4_bondi

Temps CTest : 16.51 s. Test réussi.

~~~text
Michel: Mdot=2.01061930e+02 transit=1.13911270e+02 Bernoulli_err=2.22044605e-16 norm_err=6.66133815e-16 Mdot_err=2.22044605e-16
full N=128 t=5.00000000e+02 steps=8700 cells_measured=128
  final L1(rho,p,ur)=2.35154716e-04,3.93136352e-04,6.48647794e-05 Mdot_Linf=5.80956424e-03 Mdot_spread=5.85267519e-03
  peak  L1(rho,p,ur)=2.35313598e-04,3.93353791e-04,6.50003650e-05 Mdot_Linf=5.81248559e-03 Mdot_spread=5.85283927e-03
  mass_budget=8.08601646e-15 min(rho,u)=4.50529255e-01,7.77105287e-02 floors(rho,u)=0,0 (absent) recovery_failures=0 cold=0 reconstruction_fallbacks=0 characteristic_clamps=0
full N=256 t=5.00000000e+02 steps=17400 cells_measured=256
  final L1(rho,p,ur)=6.05361582e-05,1.02547032e-04,1.67700388e-05 Mdot_Linf=1.59548186e-03 Mdot_spread=1.60653053e-03
  peak  L1(rho,p,ur)=6.05755225e-05,1.02600237e-04,1.68030139e-05 Mdot_Linf=1.59620676e-03 Mdot_spread=1.60657050e-03
  mass_budget=8.11010333e-14 min(rho,u)=4.49958828e-01,7.75793653e-02 floors(rho,u)=0,0 (absent) recovery_failures=0 cold=0 reconstruction_fallbacks=0 characteristic_clamps=0
full N=512 t=5.00000000e+02 steps=34800 cells_measured=512
  final L1(rho,p,ur)=1.53776987e-05,2.62379142e-05,4.26493173e-06 Mdot_Linf=4.20202533e-04 Mdot_spread=4.22998587e-04
  peak  L1(rho,p,ur)=1.53875185e-05,2.62510985e-05,4.27307379e-06 Mdot_Linf=4.20382316e-04 Mdot_spread=4.23008502e-04
  mass_budget=2.40966980e-14 min(rho,u)=4.49674427e-01,7.75139921e-02 floors(rho,u)=0,0 (absent) recovery_failures=0 cold=0 reconstruction_fallbacks=0 characteristic_clamps=0
observed orders (rho,p,ur,Mdot_Linf,Mdot_spread)=1.95774124e+00,1.93874404e+00,1.95154930e+00,1.86443774e+00,1.86514782e+00
observed orders (rho,p,ur,Mdot_Linf,Mdot_spread)=1.97695750e+00,1.96656079e+00,1.97529147e+00,1.92483545e+00,1.92522365e+00
Bondi-Michel PASS
~~~

### 6. grmhd_s4_bondi_counter_control

Temps CTest : 2.71 s. Test réussi.

~~~text
Michel: Mdot=2.01061930e+02 transit=1.13911270e+02 Bernoulli_err=2.22044605e-16 norm_err=6.66133815e-16 Mdot_err=2.22044605e-16
omitted N=256 t=5.00000000e+02 steps=17400 cells_measured=256
  final L1(rho,p,ur)=3.32798913e-02,4.44169856e-02,8.51148362e-02 Mdot_Linf=5.78595560e-02 Mdot_spread=4.55205655e-03
  peak  L1(rho,p,ur)=3.36559417e-02,4.50903903e-02,8.55621654e-02 Mdot_Linf=5.83360014e-02 Mdot_spread=4.10139619e-02
  mass_budget=5.67161934e-14 min(rho,u)=4.49958901e-01,7.75793818e-02 floors(rho,u)=0,0 (absent) recovery_failures=0 cold=0 reconstruction_fallbacks=0 characteristic_clamps=0
Momentum source omission detected
~~~

### 7. grmhd_s4_torus

Temps CTest : 91.59 s. Test réussi.

~~~text
analytic r_peak=12 ell=4.28128 Euler_abs=3.25355e-11
N=40x24 orbits=1 faulty=0 steps=1932 seconds=2.99351
  rho p rms_ur rms_polar 0.0274159 0.0311481 0.00446913 0.00323565
  rho p rms_ur rms_polar 0.0643641 0.0805991 0.0129376 0.0149931
  r_peak=12.2767 theta_peak=1.57082 mass_change=1.88984e-05 boundary=1.88976e-05 floor_mass=8.30775e-10 residual=2.35556e-15 floors=97914,131756 core_surface_thermal=0,45716 recovery=0
  initial_peak=12.0941,1.5708 max_peak_displacement=0.337679,2.75706e-05
N=80x48 orbits=1 faulty=0 steps=4004 seconds=20.8952
  rho p rms_ur rms_polar 0.00709545 0.00884047 0.0010025 0.000475997
  rho p rms_ur rms_polar 0.0186185 0.0190931 0.00680352 0.00772417
  r_peak=12.0978 theta_peak=1.57134 mass_change=2.31575e-05 boundary=2.31535e-05 floor_mass=4.03193e-09 residual=1.54505e-15 floors=1398602,857265 core_surface_thermal=0,225889 recovery=0
  initial_peak=12.0237,1.5708 max_peak_displacement=0.220503,0.000543852
N=120x72 orbits=1 faulty=0 steps=6080 seconds=67.6813
  rho p rms_ur rms_polar 0.00359517 0.00430188 0.000354277 0.000287663
  rho p rms_ur rms_polar 0.00992723 0.01031 0.00247106 0.0019361
  r_peak=11.8807 theta_peak=1.57066 mass_change=2.24364e-05 boundary=2.24286e-05 floor_mass=7.81383e-09 residual=-4.45959e-15 floors=2663052,1463983 core_surface_thermal=0,312981 recovery=0
  initial_peak=12.0081,1.5708 max_peak_displacement=0.1506,0.00014116
~~~

### 8. grmhd_s4_torus_counter_control

Temps CTest : 20.68 s. Test réussi.

~~~text
analytic r_peak=12 ell=4.28128 Euler_abs=3.25355e-11
N=80x48 orbits=1 faulty=1 steps=4004 seconds=20.6622
  rho p rms_ur rms_polar 0.681398 0.77228 0.0333812 0.0087746
  rho p rms_ur rms_polar 0.693993 0.819991 0.0409946 0.0150438
  r_peak=10.2623 theta_peak=1.57737 mass_change=2.52248e-05 boundary=2.52129e-05 floor_mass=1.18787e-08 residual=3.2044e-16 floors=530750,207374 core_surface_thermal=234,156656 recovery=0
  initial_peak=12.0237,1.5708 max_peak_displacement=2.08236,0.00657561
~~~

### 9. grmhd_s5_magnetic

Temps CTest : 0.03 s. Test réussi.

~~~text
cases=900 B0=180 U_err=3.68733e-16 flux_err=2.86586e-16 primitive_err=1.96798e-07 max_sigma_at_W70=4.9e+07 iterations=78 cold=0 rejected=5 no_Maxwell_shear=0.923077 weak_field_abs=6.93889e-17
~~~

### 10. grmhd_s5_ct

Temps CTest : 10.76 s. Test réussi.

~~~text
wave nx=12 steps=2048 raw=0 L1_Bx=0.0153046 peak_div=1.9984e-14 stationary_control=0.191326
wave nx=12 steps=2048 raw=1 L1_Bx=0.0131428 peak_div=0.0626783 stationary_control=0.195368
wave nx=16 steps=64 raw=0 L1_Bx=0.00799057 peak_div=1.5099e-14 stationary_control=0.199599
wave nx=32 steps=128 raw=0 L1_Bx=0.00170015 peak_div=4.52971e-14 stationary_control=0.204846
wave nx=64 steps=256 raw=0 L1_Bx=0.000388725 peak_div=1.42109e-13 stationary_control=0.205841
~~~

### 11. grmhd_s5_shocks

Temps CTest : 7.10 s. Test réussi.

~~~text
slow n=128 L1_jump=0.00972559
slow n=256 L1_jump=0.00505701
slow n=512 L1_jump=0.0031489
fast n=128 L1_jump=0.0569816
fast n=256 L1_jump=0.0355172
fast n=512 L1_jump=0.0215412
tube=1 n=512 rho=0.0695473 ptot=29.1125 vx=0.912068 By=0
tube=1 n=1024 rho=0.0696352 ptot=29.1867 vx=0.911737 By=0
tube=2 n=512 rho=0.240495 ptot=16.06 vx=0.850131 By=9.13221
tube=2 n=1024 rho=0.240634 ptot=16.0749 vx=0.850019 By=9.13591
~~~

### 12. grmhd_s5_fans

Temps CTest : 9.62 s. Test réussi.

~~~text
Alfven N=128 L1=0.0111219
Alfven N=256 L1=0.00316652
Alfven N=512 L1=0.000809752
rarefaction N=256 entropy_L1=0.00508525
rarefaction N=512 entropy_L1=0.00280626
rarefaction N=1024 entropy_L1=0.00166149
problem=0 L1_By_grid_difference=0.00154525,0.000822244
rarefaction N=256 entropy_L1=0.00574692
rarefaction N=512 entropy_L1=0.0030578
rarefaction N=1024 entropy_L1=0.00161227
problem=1 L1_By_grid_difference=0.00366376,0.0019608
problem=2 L1_By_grid_difference=0.0332897,0.018311
collision N=256 rho=25.1804 ptot=280.964 vy=-0.681767
collision N=512 rho=26.4615 ptot=280.477 vy=-0.675097
collision N=1024 rho=27.6552 ptot=282.071 vy=-0.679457
problem=3 L1_By_grid_difference=0.186028,0.0768173
~~~

### 13. grmhd_s5_kerr

Temps CTest : 0.63 s. Test réussi.

~~~text
Kerr tensor error=2.84582e-15
shell n=24 mean_sum_errors=0.000885742 div=2.99648e-14
shell n=48 mean_sum_errors=7.15729e-05 div=7.31318e-14
shell n=96 mean_sum_errors=1.04926e-05 div=2.06036e-13
~~~

### 14. grmhd_s6_limits

Temps CTest : 0.09 s. Test réussi.

~~~text
limits W=3 sigma=20 thermal_repair_dS=3.55271e-15 sphere density=576 energy=576 sigma=0 Wcap=0 thermal_repairs=0 boundary/M=0.0635043 mass_residual=1.9525e-16 polar_parity=3.33493e-11 div=1.22671e-15
~~~

### 15. grmhd_s6_ring

Temps CTest : 1.43 s. Test réussi.

~~~text
ring n=48 omega=0.139188 L1=0.00729194 seam_L1=0.00500145 frozen=0.251913 mass_residual=0
ring n=96 omega=0.139188 L1=0.00214513 seam_L1=0.00139758 frozen=0.253094 mass_residual=0
ring n=192 omega=0.139188 L1=0.000608687 seam_L1=0.000357279 frozen=0.253024 mass_residual=0
~~~

### 16. grmhd_s7_loop_smoke

Temps CTest : 6.95 s. Test réussi.

~~~text
grid=48x32 beta_ratio_max=100 Qtheta_median=0.466928
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00583827
t/T=0.03125 poloidal_energy/initial=0.695493 toroidal_energy/poloidal_initial=0.0642713
t/T=0.0625 poloidal_energy/initial=0.565061 toroidal_energy/poloidal_initial=0.14196
t/T=0.09375 poloidal_energy/initial=0.487422 toroidal_energy/poloidal_initial=0.238126
t/T=0.125 poloidal_energy/initial=0.437911 toroidal_energy/poloidal_initial=0.343912
u_min=1e-9
core cells=112 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=2.13037e-05 paired_p_L1=2.52037e-05 paired_velocity_rms=6.31202e-06 paired_B_L2=0.000114248
surface cells=340 floors=19560 repairs=15232 floor_E/M0=6.79379e-08 repair_E/M0=4.44522e-06 paired_rho_L1=2.03036e-05 paired_p_L1=3.02186e-05 paired_velocity_rms=2.39234e-05 paired_B_L2=0.000156747
atmosphere cells=1084 floors=18196 repairs=15050 floor_E/M0=1.89381e-08 repair_E/M0=4.30441e-06 paired_rho_L1=0.000539623 paired_p_L1=0.00185524 paired_velocity_rms=0.000280242 paired_B_L2=0.000880618
div=5.50116e-14 mass_residual=1.16456e-15 energy_residual=1.84321e-17 added_E/M0=8.83651e-06 boundary_E/M0=5.13424e-09 rho,W,sigma=0,0,0
u_min=1e-10
core cells=112 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=340 floors=19460 repairs=18564 floor_E/M0=3.03323e-09 repair_E/M0=4.50876e-06
atmosphere cells=1084 floors=18056 repairs=17768 floor_E/M0=9.57959e-10 repair_E/M0=4.3252e-06
div=5.53793e-14 mass_residual=8.19239e-16 energy_residual=4.06553e-17 added_E/M0=8.83795e-06 boundary_E/M0=5.1775e-09 rho,W,sigma=0,0,0
seconds=6.9191
~~~

### 17. grmhd_s7_repair_control

Temps CTest : 7.04 s. Test réussi.

~~~text
grid=48x32 beta_ratio_max=100 Qtheta_median=0.466928
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00583827
t/T=0.03125 poloidal_energy/initial=0.695493 toroidal_energy/poloidal_initial=0.0642713
t/T=0.0625 poloidal_energy/initial=0.565061 toroidal_energy/poloidal_initial=0.14196
t/T=0.09375 poloidal_energy/initial=0.487422 toroidal_energy/poloidal_initial=0.238126
t/T=0.125 poloidal_energy/initial=0.437911 toroidal_energy/poloidal_initial=0.343912
u_min=1e-9
core cells=112 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=0.000178068 paired_p_L1=0.000228382 paired_velocity_rms=5.85818e-05 paired_B_L2=0.000894164
surface cells=340 floors=19560 repairs=15232 floor_E/M0=6.79379e-08 repair_E/M0=4.44522e-06 paired_rho_L1=0.000168624 paired_p_L1=0.000240392 paired_velocity_rms=0.000199306 paired_B_L2=0.00155499
atmosphere cells=1084 floors=18196 repairs=15050 floor_E/M0=1.89381e-08 repair_E/M0=4.30441e-06 paired_rho_L1=0.0043071 paired_p_L1=0.0106348 paired_velocity_rms=0.00297501 paired_B_L2=0.00926559
div=5.50116e-14 mass_residual=1.16456e-15 energy_residual=1.84321e-17 added_E/M0=8.83651e-06 boundary_E/M0=5.13424e-09 rho,W,sigma=0,0,0
repair heating x2
core cells=112 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=340 floors=9346 repairs=9276 floor_E/M0=5.49465e-08 repair_E/M0=4.47782e-06
atmosphere cells=1084 floors=4250 repairs=13024 floor_E/M0=2.51375e-08 repair_E/M0=4.31872e-06
div=5.57887e-14 mass_residual=4.18689e-17 energy_residual=3.13532e-17 added_E/M0=8.87663e-06 boundary_E/M0=5.01e-09 rho,W,sigma=0,0,0
seconds=7.01636
~~~

### 18. grmhd_s7_mri_column

Temps CTest : 4.74 s. Test réussi.

~~~text
column n=32 q=1.5 seed=1e-06 peak_gain=5.70786 growth/Omega=0.697213 max_log_error=0.133156
column n=64 q=1.5 seed=1e-06 peak_gain=6.41856 growth/Omega=0.7438 max_log_error=0.0158062
column n=128 q=1.5 seed=1e-06 peak_gain=6.5081 growth/Omega=0.74925 max_log_error=0.00195276
column n=128 q=1.5 seed=1e-07 peak_gain=6.5081 growth/Omega=0.74925 max_log_error=0.00195275
column n=64 q=0 seed=1e-06 peak_gain=0.992073
~~~

## Annexe B — sorties des essais complémentaires cités

Chaque sous-titre identifie la grille, la durée et la variante lancée séparément de CTest.

### Tore hydro S4, 80×48, quatre orbites

~~~text
analytic r_peak=12 ell=4.28128 Euler_abs=3.25355e-11
N=80x48 orbits=4 faulty=0 steps=16016 seconds=56.7907
  rho p rms_ur rms_polar 0.0127132 0.0112712 0.00115837 0.000757043
  rho p rms_ur rms_polar 0.0267761 0.0311642 0.00800842 0.00998366
  r_peak=12.1045 theta_peak=1.56868 mass_change=6.6832e-05 boundary=6.68239e-05 floor_mass=8.03221e-09 residual=-1.16716e-15 floors=1688306,1269289 core_surface_thermal=0,598189 recovery=0
  initial_peak=12.0237,1.5708 max_peak_displacement=0.295443,0.0105069
~~~

### Tore S7, 96×64, T/8, plancher divisé par dix

~~~text
grid=96x64 beta_ratio_max=100 Qtheta_median=0.846165
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00580066
t/T=0.03125 poloidal_energy/initial=0.882338 toroidal_energy/poloidal_initial=0.100211
t/T=0.0625 poloidal_energy/initial=0.82903 toroidal_energy/poloidal_initial=0.282856
t/T=0.09375 poloidal_energy/initial=0.789367 toroidal_energy/poloidal_initial=0.534971
t/T=0.125 poloidal_energy/initial=0.758116 toroidal_energy/poloidal_initial=0.844162
u_min=1e-9
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=1.02356e-05 paired_p_L1=1.16249e-05 paired_velocity_rms=1.2593e-05 paired_B_L2=0.000123804
surface cells=1346 floors=90986 repairs=60662 floor_E/M0=2.61775e-08 repair_E/M0=6.91387e-07 paired_rho_L1=3.0352e-05 paired_p_L1=4.11591e-05 paired_velocity_rms=9.13252e-05 paired_B_L2=0.000539179
atmosphere cells=4352 floors=25802 repairs=24392 floor_E/M0=1.5375e-09 repair_E/M0=1.63401e-07 paired_rho_L1=0.0119895 paired_p_L1=0.00484608 paired_velocity_rms=0.00324601 paired_B_L2=0.00406879
div=2.13982e-13 mass_residual=-6.90853e-15 energy_residual=1.06479e-17 added_E/M0=8.82504e-07 boundary_E/M0=8.78288e-09 rho,W,sigma=0,0,0
u_min=1e-10
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=1346 floors=89844 repairs=80898 floor_E/M0=3.48147e-09 repair_E/M0=7.16284e-07
atmosphere cells=4352 floors=25312 repairs=25208 floor_E/M0=1.32071e-10 repair_E/M0=1.66803e-07
div=2.11584e-13 mass_residual=-6.21052e-15 energy_residual=-3.01851e-17 added_E/M0=8.867e-07 boundary_E/M0=8.78377e-09 rho,W,sigma=0,0,0
seconds=77.4239
~~~

### Tore S7, 96×64, T/8, réparation doublée

~~~text
grid=96x64 beta_ratio_max=100 Qtheta_median=0.846165
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00580066
t/T=0.03125 poloidal_energy/initial=0.882338 toroidal_energy/poloidal_initial=0.100211
t/T=0.0625 poloidal_energy/initial=0.82903 toroidal_energy/poloidal_initial=0.282856
t/T=0.09375 poloidal_energy/initial=0.789367 toroidal_energy/poloidal_initial=0.534971
t/T=0.125 poloidal_energy/initial=0.758116 toroidal_energy/poloidal_initial=0.844162
u_min=1e-9
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=2.90461e-05 paired_p_L1=3.54107e-05 paired_velocity_rms=2.31074e-05 paired_B_L2=0.000287677
surface cells=1346 floors=90986 repairs=60662 floor_E/M0=2.61775e-08 repair_E/M0=6.91387e-07 paired_rho_L1=7.31886e-05 paired_p_L1=9.48886e-05 paired_velocity_rms=0.000166112 paired_B_L2=0.00203806
atmosphere cells=4352 floors=25802 repairs=24392 floor_E/M0=1.5375e-09 repair_E/M0=1.63401e-07 paired_rho_L1=0.021962 paired_p_L1=0.00910507 paired_velocity_rms=0.00571527 paired_B_L2=0.0216668
div=2.13982e-13 mass_residual=-6.90853e-15 energy_residual=1.06479e-17 added_E/M0=8.82504e-07 boundary_E/M0=8.78288e-09 rho,W,sigma=0,0,0
repair heating x2
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=1346 floors=55978 repairs=32976 floor_E/M0=3.13617e-08 repair_E/M0=6.69342e-07
atmosphere cells=4352 floors=10162 repairs=14548 floor_E/M0=3.61008e-09 repair_E/M0=1.57901e-07
div=2.13225e-13 mass_residual=-4.06081e-15 energy_residual=5.09608e-17 added_E/M0=8.62215e-07 boundary_E/M0=8.77203e-09 rho,W,sigma=0,0,0
seconds=77.3134
~~~

### Tore S7, 96×64, T/2, réparation doublée

~~~text
grid=96x64 beta_ratio_max=100 Qtheta_median=0.846165
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00580066
t/T=0.125 poloidal_energy/initial=0.758116 toroidal_energy/poloidal_initial=0.844162
t/T=0.25 poloidal_energy/initial=0.652975 toroidal_energy/poloidal_initial=2.38605
t/T=0.375 poloidal_energy/initial=0.552826 toroidal_energy/poloidal_initial=3.906
t/T=0.5 poloidal_energy/initial=0.479202 toroidal_energy/poloidal_initial=5.13248
u_min=1e-9
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=0.000741272 paired_p_L1=0.00112075 paired_velocity_rms=0.000284553 paired_B_L2=0.0142365
surface cells=1346 floors=488858 repairs=226956 floor_E/M0=2.53941e-07 repair_E/M0=4.5703e-06 paired_rho_L1=0.0013266 paired_p_L1=0.00269372 paired_velocity_rms=0.00139886 paired_B_L2=0.050072
atmosphere cells=4352 floors=94584 repairs=91376 floor_E/M0=6.01009e-09 repair_E/M0=1.16937e-06 paired_rho_L1=0.218254 paired_p_L1=0.303989 paired_velocity_rms=0.033106 paired_B_L2=0.225804
div=2.16757e-13 mass_residual=-8.47356e-15 energy_residual=-1.02239e-17 added_E/M0=5.99953e-06 boundary_E/M0=3.9407e-07 rho,W,sigma=55568,0,0
repair heating x2
core cells=446 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=1346 floors=346462 repairs=129732 floor_E/M0=2.7976e-07 repair_E/M0=4.68104e-06
atmosphere cells=4352 floors=21468 repairs=56886 floor_E/M0=6.71273e-09 repair_E/M0=9.93054e-07
div=2.1666e-13 mass_residual=-2.46805e-15 energy_residual=-6.26273e-18 added_E/M0=5.96066e-06 boundary_E/M0=4.81666e-07 rho,W,sigma=58218,0,0
seconds=260.103
~~~

### Tore S7, 192×128, T/32, plancher divisé par dix

~~~text
grid=192x128 beta_ratio_max=100 Qtheta_median=1.67643
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00592436
t/T=0.0078125 poloidal_energy/initial=0.977924 toroidal_energy/poloidal_initial=0.0206161
t/T=0.015625 poloidal_energy/initial=0.968426 toroidal_energy/poloidal_initial=0.0441163
t/T=0.0234375 poloidal_energy/initial=0.961233 toroidal_energy/poloidal_initial=0.0760748
t/T=0.03125 poloidal_energy/initial=0.955067 toroidal_energy/poloidal_initial=0.116252
u_min=1e-9
core cells=1790 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0 paired_rho_L1=3.67993e-08 paired_p_L1=3.64962e-08 paired_velocity_rms=8.85489e-08
surface cells=5334 floors=37412 repairs=23182 floor_E/M0=2.2257e-09 repair_E/M0=7.79559e-09 paired_rho_L1=5.35213e-07 paired_p_L1=5.39178e-07 paired_velocity_rms=6.16542e-06
atmosphere cells=17452 floors=440 repairs=0 floor_E/M0=1.61291e-11 repair_E/M0=0 paired_rho_L1=1.1524e-05 paired_p_L1=0.000106915 paired_velocity_rms=0.000106615
div=9.4038e-13 mass_residual=-2.29179e-15 energy_residual=1.82024e-17 added_E/M0=1.00374e-08 boundary_E/M0=3.14533e-09 rho,W,sigma=0,0,0
u_min=1e-10
core cells=1790 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=5334 floors=37122 repairs=36714 floor_E/M0=7.46393e-11 repair_E/M0=9.7124e-09
atmosphere cells=17452 floors=424 repairs=368 floor_E/M0=1.04335e-12 repair_E/M0=1.2205e-11
div=9.4337e-13 mass_residual=-4.65388e-15 energy_residual=2.11229e-17 added_E/M0=9.80029e-09 boundary_E/M0=3.14532e-09 rho,W,sigma=0,0,0
seconds=106.148
~~~

### Tore S7, 192×128, T/8, nominal

~~~text
grid=192x128 beta_ratio_max=100 Qtheta_median=1.67643
t/T=0 poloidal_energy/initial=1 toroidal_energy/poloidal_initial=0.00592436
t/T=0.03125 poloidal_energy/initial=0.955067 toroidal_energy/poloidal_initial=0.116252
t/T=0.0625 poloidal_energy/initial=0.935548 toroidal_energy/poloidal_initial=0.355659
t/T=0.09375 poloidal_energy/initial=0.920852 toroidal_energy/poloidal_initial=0.714168
t/T=0.125 poloidal_energy/initial=0.908933 toroidal_energy/poloidal_initial=1.18254
u_min=1e-9
core cells=1790 floors=0 repairs=0 floor_E/M0=0 repair_E/M0=0
surface cells=5334 floors=439688 repairs=207734 floor_E/M0=4.23428e-08 repair_E/M0=1.30946e-07
atmosphere cells=17452 floors=49348 repairs=22652 floor_E/M0=1.74776e-09 repair_E/M0=4.88284e-09
div=9.45168e-13 mass_residual=9.66762e-15 energy_residual=1.03135e-16 added_E/M0=1.79872e-07 boundary_E/M0=1.05806e-08 rho,W,sigma=142526,0,0
seconds=258.707
~~~

