# Magnétisme sur CPU — conversions, évolution et tore de Kerr

Mesures locales du 24 novembre 2026 sur l'Asus AMD Ryzen AI 7 445, MSVC x64 Release, double précision, CUDA désactivé. Les solveurs de `grmhd/` évoluent indépendamment du rendu. Les huit régressions S0–S4 passaient avant l'ajout du magnétisme (71,03 s). Le jeu HDF5 de S3 est activé sur cette machine.

## Reproduire

Depuis la racine, dans le PowerShell développeur x64 de Visual Studio avec CMake. Les deux chemins ci-dessous correspondent aux installations HDF5 et Ninja utilisées sur l'Asus. Sur une autre installation, adapter ces deux variables. La configuration doit annoncer les tests de sérialisation S3.

~~~powershell
$hdfPrefix = "$env:USERPROFILE/miniconda3/Library"
$ninjaExe = "$env:LOCALAPPDATA/Microsoft/WinGet/Packages/Ninja-build.Ninja_Microsoft.Winget.Source_8wekyb3d8bbwe/ninja.exe"
$env:Path = "$hdfPrefix/bin;$env:Path"
cmake -S . -B build/mhd-cpu -G Ninja "-DCMAKE_MAKE_PROGRAM=$ninjaExe" -DCMAKE_BUILD_TYPE=Release -DCMAKE_TRY_COMPILE_CONFIGURATION=Release -DBHSIM_CUDA=OFF "-DHDF5_ROOT=$hdfPrefix"
cmake --build build/mhd-cpu --target grmhd_tests grmhd_s1_consolidation grmhd_s2_tests grmhd_s3_tests grmhd_s4_bondi grmhd_s4_torus grmhd_s5_magnetic grmhd_s5_evolution grmhd_s5_fans grmhd_s5_kerr grmhd_s6_limits grmhd_s6_ring grmhd_s7_loop grmhd_s7_mri_column grmhd_s7_mri_torus
ctest --test-dir build/mhd-cpu -j 2 --output-on-failure
ctest --test-dir build/mhd-cpu -V -R 'grmhd_s5_kerr|grmhd_s6_ring|grmhd_s7'
.\build\mhd-cpu\grmhd_s7_loop.exe 96 0.125 --compare
.\build\mhd-cpu\grmhd_s7_loop.exe 96 0.125 --repair-control
.\build\mhd-cpu\grmhd_s7_loop.exe 96 0.5 --repair-control
.\build\mhd-cpu\grmhd_s7_loop.exe 192 0.125
.\build\mhd-cpu\grmhd_s7_loop.exe 96 0.125 --map build/mhd-cpu/thermal96.csv
conda run -n sciences python grmhd/plot_thermal_map.py build/mhd-cpu/thermal96.csv docs/S7_THERMAL_MAP.png
~~~

Les mesures longues du critère A de S7 sont séparées. La cible CTest courte ne
mesure pas de taux : elle vérifie la théorie linéaire, l'ensemencement du
vecteur propre, les bilans et le contre-test de stabilité. L'option `--measure`
active les seuils sur le taux.

~~~powershell
# Quatuor de convergence en theta : 16 / 32 / 48 / 64 cellules par longueur
# d'onde verticale dans la bande mediane r = 16 a 18. Le dernier coute
# environ 97 min sur ce CPU.
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 106 --time 300 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 212 --time 300 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 318 --time 300 --tolerance 0.15 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 424 --time 300 --tolerance 0.15 --verbose
# Independance vis-a-vis de l'amplitude de la graine
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 212 --time 300 --seed 3e-7 --verbose
# Contre-tests : nombre d'onde au-dela de la coupure, puis champ nul
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --kappa 2.4 --nt 212 --time 150 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --kappa 0 --nt 212 --time 150 --verbose
# Temps double a resolution fixe, pour separer la resolution verticale du
# temps ecoule en unites de 1/Omega. Graine abaissee pour rester lineaire.
# ATTENTION : cette commande AVORTE a t = 572,9 M sur le bord radial
# interne et ne rend aucune mesure. Son remplacant a 540 M termine, mais
# quitte le regime lineaire : planchers au coeur et plafonds de
# magnetisation. Il ne mesure rien non plus. Voir la section dediee.
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 212 --time 600 --seed 1e-8 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 212 --time 540 --seed 1e-8 --verbose
# Controles de domaine. Le coin polaire complet exige aussi le domaine
# radial penetrant l'horizon, sinon le tunnel polaire ne peut pas
# s'evacuer : voir la section dediee. Puis la resolution radiale.
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 238 --wedge 1.5708 --rin 1.2 --rout 44 --nr 96 --time 300 --verbose
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --measure --nt 212 --nr 40 --time 300 --verbose
# Table de conception seule, sans evolution
.\build\mhd-cpu\grmhd_s7_mri_torus.exe --design --nt 212
~~~

`--compare` lance deux évolutions avec des planchers thermiques différents. `--repair-control` double l'incrément d'énergie de chaque réparation en conservant le même plancher. `--map` exporte le calcul nominal cellule par cellule. Les résultats détaillés de CTest restent dans `build/mhd-cpu/Testing/Temporary/LastTest.log`. Pour régénérer les 900 lignes de référence, exécuter `python grmhd/magnetic_oracle.py` puis `ctest --test-dir build/mhd-cpu -V -R grmhd_s5_magnetic`. Le test ordinaire lit la table livrée.

**Régression finale : 20/20 en 115,58 s** avec deux tests simultanés, dont écriture et relecture HDF5. Bondi–Michel à 512 cellules retrouve 1,54e−5 sur ρ et 4,20e−4 sur le débit maximal à t=500 M. Le tore hydro à 120×72 retrouve 0,360 % d'erreur de densité au cœur et 0,993 % en surface à T. Les deux contre-tests S4 passent également. Le temps de la suite inclut les pilotes magnétiques courts et la colonne locale. Les essais longs du tore se relancent par les commandes dédiées ci-dessus.

## S5 — variables magnétiques

Dans le repère orthonormé de l'observateur eulérien, les primitives sont la densité propre ρ, la densité d'énergie interne u, la vitesse spatiale projetée Wv et le champ B de cet observateur. On absorbe 4π dans B. Avec p=(Γ−1)u, h=1+(u+p)/ρ et E=B×v, les conservées sont D=ρW, S=ρhW²v+E×B et τ=ρhW²−p−D+(B²+E²)/2. L'inversion encadre Z=ρhW² sur la branche subluminale, impose u≥0 et contrôle le résidu énergétique avant de livrer les primitives. À B=0 elle reprend l'inversion hydro existante. [Noble et al., méthodes d'inversion](https://arxiv.org/abs/astro-ph/0512420)

L'oracle Python construit le quadrivecteur b et le tenseur énergie-impulsion de la théorie idéale en arithmétique décimale à 80 chiffres de précision. Il évalue les composantes contravariantes de T et du tenseur d'induction, puis arrondit les entrées et sorties en binaire64 pour le test C++. La récupération prend les **conservées de l'oracle** en entrée. La grille couvre Γ=4/3, trois densités, trois températures, quatre vitesses propres et cinq directions du champ dont une parallèle, une perpendiculaire et des orientations obliques. Les 180 lignes à champ nul comprennent les répétitions dues aux orientations. Le plus grand W vaut √4901, avec σ=b²/ρ jusqu'à 4,9×10⁷.

| Mesure | Maximum mesuré | Critère |
|---|---:|---:|
| Erreur des conservées / (D+τ) | 3,69e−16 | <2e−14 |
| Erreur du flux x / (D+τ) | 2,87e−16 | <2e−14 |
| Erreurs relatives ρ, u et erreur de Wv divisée par W | 1,97e−7 | <2e−6 |
| Cisaillement sans Maxwell / (D+τ), contre-test | 0,923 | >0,1 |
| Entrées non physiques rejetées avec sortie préservée | 5/5 | 5/5 |

La tolérance sur u inclut la perte de chiffres lors de la soustraction de l'énergie électromagnétique. Z demande jusqu'à 78 itérations. Aucun état oracle signalé froid à la précision machine. Un balayage complémentaire de l'amplitude de B jusqu'à 1e−7 teste la décroissance quadratique de l'excès de τ.

## S5 — évolution avec flux, induction et gravité

Volumes finis, limiteur MC, HLL borné par les cônes de lumière et deux étages SSPRK2. En Kerr–Schild entrant, la grille stocke √γ D, √γ Sᵢ, −√(−g)Tᵗₜ−√γ D et √γ Bⁱ. La co-base orthonormée inclut gᵣφ. Les sources de moment utilisent (√(−g)/2) Tᵅᵝ∂ᵢgᵅᵝ. FLUX-CT partage une force électromotrice par sommet. Le diagnostic mesure la divergence discrète des champs densitisés, à tous les sommets périodiques et aux sommets intérieurs du domaine courbe, à l'initialisation et après chaque pas accepté. [Tóth, 2000](https://doi.org/10.1006/jcph.2000.6519)

| Solution et norme | Résolutions | Erreurs successives |
|---|---|---|
| Profil oblique en équilibre de pression totale, translation exacte, L1(Bˣ) | 16×32, 32×64, 64×128 | 7,99e−3 → 1,70e−3 → 3,89e−4 |
| Choc rapide, L1(ρ) / saut | 128, 256, 512 | 5,70e−2 → 3,55e−2 → 2,15e−2 |
| Choc lent, même norme | 128, 256, 512 | 9,73e−3 → 5,06e−3 → 3,15e−3 |
| Onde d'Alfvén continue, L1 combinée des champs transverses / 10 | 128, 256, 512 | 1,11e−2 → 3,17e−3 → 8,10e−4 |
| Raréfactions switch-on / switch-off, L1 du défaut relatif d'entropie polytropique | 256, 512, 1024 | 5,09e−3 → 2,81e−3 → 1,66e−3 / 5,75e−3 → 3,06e−3 → 1,61e−3 |
| Atmosphère magnétisée stationnaire Schwarzschild, moyenne de la somme des erreurs relatives ρ,u,Bʳ | 24×12, 48×24, 96×48 | 8,86e−4 → 7,16e−5 → 1,05e−5 |

Sur 2 048 pas du profil oblique à 12×24, le maximum de divergence passe de **2,00e−14 à 6,27e−2** lorsqu'on désactive CT. Le test exige <2e−11 en nominal et >1e−4 en contre-test. Le profil figé donne 0,191 d'erreur contre 0,0153 pour la translation numérique. Les ordres L1 sur les deux raffinements du profil lisse valent 2,23 et 2,13. Les chocs présentent davantage de diffusion avec les bornes lumineuses HLL.

Les deux tubes à 1024 cellules donnent p_total=29,1867 et 16,0749 aux plateaux exacts 29,27 et 16,11, tandis que vˣ=0,911737 et 0,850019 pour 0,9115 et 0,8497. Les prélèvements à t=0,35 sont à ξ=(x−0,5)/t=0,81 et 0,66. La collision donne 282,071 et vʸ=−0,67946, références 281,9 et −0,6811. L'onde composée est contrôlée par admissibilité et par différences intergrilles L1(Bʸ) de 0,03329 puis 0,01831. Cette dernière mesure laisse ouverte la décomposition exacte de ses ondes. [Komissarov, états corrigés](https://arxiv.org/abs/astro-ph/0209213) et [Giacomazzo & Rezzolla, plateaux de Riemann](https://arxiv.org/abs/gr-qc/0507102)

En Schwarzschild, h√(1−2/r)=1,2 et le champ radial sans courant donne B orthonormé=15/r². L'évolution va jusqu'à t=0,6 M sur un domaine de 4 à 12 M en r et de 0,6 à 2,5 radians en θ. La mesure intérieure couvre r de 5,5 à 10,5 et θ de 0,9 à 2,2. La plus forte divergence atteint 2,06e−13. Une contraction tensorielle indépendante vérifie aussi les flux en Kerr à a=0,94 et r=1,2, 2 et 6 M. Les essais S5 évoluent avec les planchers désactivés et échouent à la première inversion impossible.

## S6 — corrections et frontières

La politique agit sur W, ρ, σ=b²/ρ et u. Si l'énergie conservée est insuffisante, une réparation explicite résout un état à u/ρ prescrit, D, S et B fixés. Elle exige des entrées finies et une augmentation de τ. En dehors des essais qui activent cette politique, l'inversion retourne son échec. Le test unitaire force les quatre limites et retrouve W=3, σ=20 et un écart maximal de moment de 3,55e−15 après réparation.

Le domaine Kerr 24×24 couvre les deux pôles et excise à r=1,4 pour a=0,6. La sortie radiale prolonge les primitives à gradient nul, ce qui autorise une entrée par le bord externe. L'axe impose la parité des composantes polaires et un flux normal nul. À t=1 M, 576 interventions sur ρ et 576 sur u, zéro réparation, flux net de masse +6,35 % de M₀, résidu de masse 1,95e−16, défaut de parité 3,33e−11 et divergence 1,23e−15. Le flux en φ utilise la normale métrique de la face, avec sa composante radiale dans la base locale. Un anneau à r=3 M, θ=1,1, a=0,94 isole le transport périodique en φ sur 1,25 tour. Le raccord est inclus dans la norme. Le couplage simultané des trois directions et le CT 3D restent à développer.

Sur 48, 96 et 192 cellules d'anneau, les erreurs L1 de densité sont 7,29e−3, 2,15e−3 et 6,09e−4. Sur les cellules à moins de π/8 de la jonction elles valent 5,00e−3, 1,40e−3 et 3,57e−4. La comparaison à un profil figé donne 0,253 à la résolution fine. Le défaut maximal de la projection tensorielle S5, flux φ inclus, vaut 2,85e−15.

## S7 — localisation des corrections du tore

Même tore hydrodynamique de Fishbone–Moncrief que S4, a=0,9375, r_in=6 M, r_max=12 M, Γ=4/3. Le potentiel Aφ est proportionnel à max(ρ_FM−0,2,0). Son rotationnel discret initialise la boucle. La normalisation donne max(p)/max(b²/2)=100. Une perturbation relative déterministe de u d'amplitude 0,001 ensemence le tore. Domaine r de 1,2 à 44 M, θ de 0 à π. Atmosphère initiale eulérienne au repos avec ρ=1e−6, u=1e−8. Les bornes nominales sont ρ_min=1e−7, u_min=1e−9, σ_max=100 et W_max=50. T=2π(12³ᐟ²+a) M au maximum de pression. [Tore hydro et paramètres](S4_FISHBONE_MONCRIEF.md)

Les trois masques sont **eulériens, fixes et exhaustifs**. Ils utilisent ρ_FM analytique au centre initial de chaque cellule, en unités de densité maximale. Cœur si ρ_FM≥0,2, surface si 1e−6<ρ_FM<0,2, atmosphère si ρ_FM≤1e−6. De la matière peut traverser ces régions au cours du temps. Les compteurs incluent chaque intervention aux deux étages RK. Les énergies sont les différences signées de l'énergie de Killing conservée hors masse au repos, intégrées en dr dθ par radian en φ, avec poids RK effectifs 1/2 et 1. L'énergie d'une réparation est mesurée avant les autres corrections. L'incrément du plancher de u est isolé à densité, vitesse et champ fixés. Toutes les énergies du tableau sont divisées par la masse initiale M₀c². L'énergie des flux de bord est comptée indépendamment.

| Grille et durée | Région (cellules) | Planchers u | Réparations | Énergie du plancher / M₀ | Énergie des réparations / M₀ |
|---|---|---:|---:|---:|---:|
| 48×32, T/8 | Cœur (112) | 0 | 0 | 0 | 0 |
| | Surface (340) | 19 560 | 15 232 | 6,79e−8 | 4,45e−6 |
| | Atmosphère (1084) | 18 196 | 15 050 | 1,89e−8 | 4,30e−6 |
| 96×64, T/8 | Cœur (446) | 0 | 0 | 0 | 0 |
| | Surface (1346) | 90 986 | 60 662 | 2,62e−8 | 6,91e−7 |
| | Atmosphère (4352) | 25 802 | 24 392 | 1,54e−9 | 1,63e−7 |
| 192×128, T/32 | Cœur (1790) | 0 | 0 | 0 | 0 |
| | Surface (5334) | 37 412 | 23 182 | 2,23e−9 | 7,80e−9 |
| | Atmosphère (17452) | 440 | 0 | 1,61e−11 | 0 |
| 192×128, T/8 | Cœur (1790) | 0 | 0 | 0 | 0 |
| | Surface (5334) | 439 688 | 207 734 | 4,23e−8 | 1,31e−7 |
| | Atmosphère (17452) | 49 348 | 22 652 | 1,75e−9 | 4,88e−9 |

À 96×64, la partition régionale somme à 8,83e−7 M₀c² et le flux net d'énergie entrant à 8,78e−9 M₀c². Le résidu global vaut 1,06e−17 M₀c². Les activations de ρ, W et σ sont nulles. L'énergie déposée diminue d'un facteur dix entre 48 et 96 cellules radiales à durée égale, alors que le nombre d'interventions augmente. Les cellules et pas deviennent plus petits.

À 192×128 et T/8, le solveur active aussi 142 526 fois le plancher de densité, avec zéro activation des plafonds de W et σ. L'incrément de toutes les corrections vaut 1,799e−7 M₀c², le flux net aux bords +1,058e−8 et le résidu de fermeture +1,03e−16. Les deux colonnes d'énergie du tableau isolent les contributions thermiques.

![Énergie thermique ajoutée au tore à 96×64 après un huitième d'orbite](S7_THERMAL_MAP.png)

Les dépôts se concentrent le long de la face interne du tore initial, jusqu'aux couches de latitude élevée. Les deux panneaux emploient la même échelle. Le gris correspond à une énergie ajoutée nulle. Le trait plein suit la limite avec l'atmosphère, le pointillé le bord du cœur. Le CSV contient les énergies signées intégrées dans chaque cellule et son volume propre. Les sorties numériques et CTest fonctionnent sans Matplotlib.

Un recomptage du CSV à 96×64 donne **112 cellules distinctes** avec un dépôt thermique mesurable sur 6144. Il s'agit de 84 des 1346 cellules de surface et de 28 des 4352 cellules d'atmosphère. Respectivement 46 et 26 de ces cellules reçoivent une réparation d'inversion. La surface reçoit 81,3 % de l'énergie thermique ajoutée, l'atmosphère 18,7 %. Le grand nombre d'événements vient donc de corrections répétées dans une couche étroite.

### Effet dynamique à 96×64 après T/8

Chaque comparaison repart des mêmes primitives, avec le même pas et les mêmes frontières. Pour ρ et p, le diagnostic est ∫|alt−nom|dV/∫nom dV sur le masque fixe, avec dV=√γ dr dθ. La vitesse est l'écart RMS du vecteur eulérien orthonormé v, pondéré par ρ nominale dV, en unités de c. Le champ est l'écart L2 relatif du vecteur B orthonormé. Ces normes mesurent aussi la propagation des différences vers des cellules où aucune correction locale n'a eu lieu.

| Perturbation | Région | Δρ | Δp | RMS Δv/c | ΔB |
|---|---|---:|---:|---:|---:|
| u_min divisé par dix | Cœur | 1,02e−5 | 1,16e−5 | 1,26e−5 | 1,24e−4 |
| | Surface | 3,04e−5 | 4,12e−5 | 9,13e−5 | 5,39e−4 |
| | Atmosphère | 1,20e−2 | 4,85e−3 | 3,25e−3 | 4,07e−3 |
| Incrément d'énergie doublé à chaque réparation | Cœur | 2,90e−5 | 3,54e−5 | 2,31e−5 | 2,88e−4 |
| | Surface | 7,32e−5 | 9,49e−5 | 1,66e−4 | 2,04e−3 |
| | Atmosphère | 2,20e−2 | 9,11e−3 | 5,72e−3 | 2,17e−2 |

Le contre-test réduit le nombre de réparations ultérieures (32 976 en surface, 14 548 dans l'atmosphère). L'énergie totale déposée devient 8,62e−7 M₀c². La sensibilité de l'atmosphère atteint quelques pourcents et celle du cœur reste bien en dessous de 1 % sur cet intervalle. Une extrapolation à plusieurs orbites demanderait d'autres mesures. Les deux paires à 96 cellules ont pris 77 s chacune en exécution concurrente. Le seuil de régression sur la paire nominale est 1 % sur ρ et p au cœur, 1e−3 c sur la vitesse. Les bilans globaux doivent fermer à 1e−10 de M₀ et la partition des corrections thermiques à 1e−12 lorsque les autres limites restent inactives.

### Contre-test prolongé à une demi-orbite

La paire 96×64 avec incrément de réparation doublé a pris **260,1 s** à T/2. La mesure utilise les mêmes cellules et les mêmes normes. Les deux énergies de chaque ligne sont celles de la politique nominale, en unités de M₀c².

| Région | Planchers u / réparations | Énergie plancher / réparation | Δρ | Δp | RMS Δv/c | ΔB |
|---|---:|---:|---:|---:|---:|---:|
| Cœur | 0 / 0 | 0 / 0 | 7,41e−4 | 1,12e−3 | 2,85e−4 | 1,42e−2 |
| Surface | 488 858 / 226 956 | 2,54e−7 / 4,57e−6 | 1,33e−3 | 2,69e−3 | 1,40e−3 | 5,01e−2 |
| Atmosphère | 94 584 / 91 376 | 6,01e−9 / 1,17e−6 | 2,18e−1 | 3,04e−1 | 3,31e−2 | 2,26e−1 |

À T/2, la couche atmosphérique dépend fortement du traitement des énergies invalides. Même sans dépôt thermique direct au cœur, son champ change de 1,42 % entre politiques. Le plancher de densité intervient 55 568 fois en nominal et 58 218 fois dans le contre-test. Le bilan de la branche nominale donne 6,00e−6 M₀c² d'énergie ajoutée toutes corrections confondues, 3,94e−7 aux frontières et −1,02e−17 de résidu. Une fermeture de bilan à l'arrondi coexiste ici avec une incertitude dynamique mesurable.

## Résolution et croissance de la MRI

Le diagnostic initial Qθ=2π |b^hatθ| / [√(ρh+b²) Ωuᵗ √gθθ Δθ] estime le nombre de cellules par longueur d'onde caractéristique. La médiane porte sur la rangée la plus proche de l'équateur côté θ>π/2, entre 8 et 18 M. Les énergies du tableau sont les intégrales eulériennes de B̂r²+B̂θ² et B̂φ² sur ce même intervalle radial et |θ−π/2|≤0,3, pondérées par le volume propre. La composante torique orthonormée inclut le terme gᵣφ dès l'initialisation. [Hawley, Guan & Krolik, résolution des disques](https://arxiv.org/abs/1103.5987)

| Grille | Qθ initial médian | E_poloïdale(T/8) / E_pol(0) | E_torique(T/8) / E_pol(0) | max de la divergence | Temps pour une évolution nominale |
|---|---:|---:|---:|---:|---:|
| 48×32 | 0,467 | 0,438 | 0,344 | 5,50e−14 | 2,7 s |
| 96×64 | 0,846 | 0,758 | 0,844 | 2,14e−13 | 31,9 s |
| 192×128 | 1,676 | 0,909 | 1,183 | 9,45e−13 | 258,7 s |

Le raffinement réduit la perte d'énergie poloïdale. La rotation différentielle peut enrouler le champ et augmenter B̂φ même sans amplification exponentielle d'un mode MRI. Le tore montre une forte dépendance à la résolution et aucune pente globale validée. À maillage uniforme et boucle identique, extrapoler Qθ≈10 donne environ 1152×768 cellules. En supposant un coût proportionnel à N³ en 2D explicite et le temps mesuré à 192, **une orbite coûterait environ cinq jours sur ce CPU**. C'est une extrapolation avant effets de cache et de mémoire. Qθ est un indicateur local et le passage à dix cellules ne suffit pas à établir la convergence d'un taux. Une grille concentrée sur le disque et la projection d'un mode identifié permettraient une mesure plus économique. La comparaison turbulente de Porth demande un solveur 3D, le débit et le flux magnétique à l'horizon, et des séries sur des temps beaucoup plus longs. [Porth et al., 2019](https://arxiv.org/abs/1904.04923)

### Mesure indépendante en colonne locale

`grmhd_s7_mri_column` isole le mode canal dans une colonne verticale périodique de longueur unité, sans stratification. Le flux magnétique, la reconstruction, l'intégrateur et la récupération sont les mêmes que pour S5. Le test ajoute au second membre les forces de rotation du modèle local linéarisé sur le fond uniforme et l'induction par le cisaillement. Il garde les termes de travail jusqu'à l'ordre quadratique. Domaine de cette approximation : perturbations de 1e−6 ou 1e−7, ρ₀=1, u₀=0,01, Bz=0,02. Elle exclut les gradients radiaux, la courbure et la saturation non linéaire.

Pour q=−d ln Ω/d ln r=3/2, κ²=Ω². La relation de dispersion indépendante est s⁴+(κ²+2K²)s²+K²(K²−2qΩ²)=0 avec K=k v_A, k=2π et v_A=Bz/√(ρh+Bz²). Le choix K/Ω=√15/4 prédit s/Ω=3/4. Le test initialise le vecteur propre puis ajuste par moindres carrés le logarithme de la projection de v_radial sur cos(kz), à cinq temps entre Ωt=0,5 et 2,5. [Hawley & Balbus, simulations locales et test du régime linéaire](https://adsabs.harvard.edu/pdf/1991ApJ...376..223H)

| Cellules par longueur d'onde | s/Ω mesuré | Écart à 0,75 | Gain maximal mesuré |
|---:|---:|---:|---:|
| 32 | 0,697213 | 0,052787 | 5,708 |
| 64 | 0,743800 | 0,006200 | 6,419 |
| 128 | 0,749250 | 0,000750 | 6,508 |

Diviser la graine par dix donne encore 0,749250 à 128 cellules. Le contrôle à rotation rigide q=0, avec la même graine à 64 cellules, donne un gain maximal de 0,992 aux instants de mesure. Le test exige une décroissance de l'erreur, un écart final <0,015 Ω et un changement <1e−4 Ω avec la graine plus faible. La tolérance sur le taux sépare la grille fine du résultat sous-résolu à 32 cellules. La colonne valide le taux dans le modèle local, pas sur le tore. La section suivante attaque le critère A sur le tore lui-même.

## Critère A — taux de croissance d'un mode identifié sur le tore de Kerr

Mesures du 27 novembre 2026, même machine et même build. Cible
`grmhd_s7_mri_torus`. Le montage de la boucle poloidale β≈100 subit son champ,
donc sa longueur d'onde MRI, donc son coût de maillage. Ici le champ **et** le
mode sont choisis.

### Montage

Tore de Fishbone–Moncrief inchangé (a=0,9375, r_in=6, r_max=12, Γ=4/3), auquel
on ajoute un **champ vertical confiné en bande radiale**, construit à partir du
potentiel azimutal Aφ = F(r)·sin²θ·S(ρ_FM) :

* `F'(r)` est intégré numériquement pour que la composante θ orthonormée
  équatoriale vaille exactement −B₀(r) avec v_A = κ·Ω(r)/k. Le rapport
  **K/Ω = k v_A/Ω est donc constant sur toute la bande** : tous les anneaux
  mesurés partagent le même point de la relation de dispersion. Vérification sur
  le maillage : v_A réalisé contre v_A conçu à 0,3–1,8 %, et K/Ω mesuré entre
  1,003 et 1,019 pour une cible de 1.
* `S(ρ_FM)` est un raccord régulier entre ρ_FM = 0,03 et 0,12, pair autour de
  l'équateur. Il laisse donc le champ **exactement vertical à l'équateur** et
  vide l'atmosphère de tout champ : sans lui, σ = b²/ρ atteint 185 là où ρ
  tombe à 1e−6 et le plafond σ_max = 100 se déclenche.
* Le rotationnel est discret, donc ∇·B est nul à l'arrondi par construction, au
  même titre que la boucle de `grmhd_s7_loop`.

La graine est le **vecteur propre exact du mode canal local**, dont la partie
magnétique passe elle aussi par un potentiel. Avec les amplitudes complexes
à e^{st+ikz} et V = δv_r :

    U/V = Ω s (q K²/s² − (2−q)) / (s² + K²)
    δB_r   = − V (k B_z / s) sin(kz)
    δB_φ   = − V (k B_z / s) (U/V − qΩ/s) sin(kz)

Cette dérivation est **croisée avec la colonne locale déjà validée** : à q=3/2
et K/Ω=√15/4 elle rend s = 0,75 Ω et U/V = 1 exactement, c'est-à-dire le
vecteur propre et le taux de `grmhd_s7_mri_column`. Résidu de la quartique
à l'exécution : 2,22e−16. Le test refuse de démarrer sinon.

### Deux choix de méthode imposés par la mesure

**Runs appariés.** Ajouter un champ vertical à un équilibre de Fishbone–
Moncrief laisse un gradient de pression magnétique radial d'ordre 1/β, et le
tore répond par un réajustement à δv ≈ c_s/β ≈ 8e−4. C'est 250 fois la graine
utilisable et ce n'est pas une exponentielle : soustraire l'état initial ne
suffit pas, et un ajustement construit ainsi ajuste du bruit (résidus
logarithmiques jusqu'à 1,4 dans une première version). Deux évolutions
identiques sont donc menées, l'une ensemencée et l'autre non, **avec les mêmes
pas de temps**, et tous les diagnostics utilisent leur différence cellule par
cellule au même instant.

**Ajustement anneau par anneau.** Ω varie de 12 % sur deux unités de masse en
rayon. Une bande radiale large mélange donc des taux différents et sa pente
tardive dérive vers l'anneau le plus rapide au lieu de mesurer quoi que ce
soit. Chaque anneau porte son propre ajustement, sa propre prédiction locale et
sa propre fenêtre. À l'intérieur d'un anneau, la dispersion du taux prédit due
à la stratification verticale de v_A ne vaut que **±0,1 %**, parce que K/Ω = 1
est placé au maximum de s(K) où ds/dK = 0.

### Vecteur propre réellement écrit sur le maillage

Les quatre projections mesurées à t=0 contre le vecteur propre analytique, à
nt=212, anneau r=13,1 :

| Composante | mesuré / attendu | écart relatif |
|---|---:|---:|
| δv_r | 3,000e−6 / 3,000e−6 | 4,0e−8 |
| δv_φ | 3,0308e−6 / 3,0308e−6 | 5,0e−8 |
| δB_r | −3,60391e−6 / −3,60241e−6 | 4,1e−4 |
| δB_φ | 3,57468e−6 / 3,56992e−6 | 1,3e−3 |

L'écart sur δB_r vaut 1,8e−2 à nt=46, 2,6e−3 à nt=106 et 8,7e−4 à nt=318 :
c'est la discrétisation du rotationnel. Le test échoue au-delà de 3 %.

Ce contrôle a sorti **trois erreurs réelles** qu'un test ne regardant que
« est-ce que ça croît » n'aurait pas vues :

1. La perturbation était écrite sur `ũ` alors que le vecteur propre porte sur
   la vitesse orthonormée v. L'inversion exacte au premier ordre est
   δũ = W(δv + ũ(ũ·δv)) ; sans le second terme, δv_r est faux de 11 % et
   δv_φ de 16 % à ces rayons.
2. La cobase du solveur a e_φ avec une jambe radiale H (terme g_rφ), donc le
   δB_r semé injecte déjà (H/A)·δB_r dans la composante azimutale orthonormée,
   soit 7,7 % à r=13. Ce terme est maintenant retiré explicitement.
3. Soustraire l'état initial annulait la graine, le gain maximal valant
   exactement 1. D'où les runs appariés.

### Référence analytique par bande

Relation de dispersion locale s⁴ + s²(κ² + 2K²) + K²(K² − 2qΩ²) = 0, avec la
loi de rotation du tore lui-même : Ω(r) de la solution à ℓ constant,
q = −dlnΩ/dlnr par différences centrées, et κ² = (4−2q)Ω². Le tore est à
ℓ constant, donc q tend vers 2 au loin et ne vaut que 1,73 à r=13.
[Balbus & Hawley, analyse locale](https://doi.org/10.1103/RevModPhys.70.1)

| Bande | Ω | q | κ²/Ω² | β | kH | v_φ² | Ω·t_end | s_prédit/Ω |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| r = 13 à 15 | 0,0202 → 0,0157 | 1,733 → 1,776 | 0,533 → 0,448 | 56 → 77 | 11,0 | 0,064 | 5,43 | 0,866 → 0,885 |
| r = 16 à 18 | 0,0140 → 0,0116 | 1,794 → 1,819 | 0,413 → 0,362 | 88 → 118 | 14,7 | 0,048 | 3,84 | 0,897 → 0,908 |
| r = 19 à 21 | 0,0102 → 0,0087 | 1,836 → 1,854 | 0,328 → 0,293 | 145 → 190 | 18,2 | 0,036 | 2,85 | 0,918 → 0,927 |

### Convergence du taux mesuré

Domaine r de 10 à 26, nr=64, coin θ = π/2 ± 0,7 rad, λ = 3,6 M (k = 1,74533),
graine 3e−6, t_end = 300 M, 24 échantillons. Le rapport est la **médiane sur
les anneaux de la bande** de s_mesuré/s_prédit. La fenêtre d'ajustement est
fixée avant mesure : gain entre e^0,6 et e^3,0, au moins 5 échantillons.

| nt | cellules par λ interne / médiane / externe | interne | médiane | externe |
|---:|---|---:|---:|---:|
| 106 | 19,5 / 16,1 / 13,6 | **0,8325** (8/8) | non mesurable (2/8) | aucune croissance (0/8) |
| 212 | 39,0 / 32,1 / 27,3 | **1,0376** (8/8) | **0,7022** (8/8) | non mesurable (4/8) |
| 318 | 58,5 / 48,2 / 40,9 | **1,0525** (8/8) | **0,8473** (8/8) | **0,2748** (8/8) |
| 424 | 78,0 / 64,2 / 54,6 | **1,0594** (8/8) | **0,8919** (8/8) | **0,3984** (8/8) |

Le nombre entre parenthèses est le nombre d'anneaux ayant produit un
ajustement exploitable sur le nombre d'anneaux instables. **Un groupe
incomplet n'est pas une mesure** : à nt=106 la bande médiane affichait un
rapport médian de 1,08, mais sur 2 anneaux sur 8, les six autres oscillant.
C'est un artefact de sélection par la fenêtre de gain, et le test le rejette
par la condition `missing = 0`. Ce 1,08 ne figure pas comme résultat.

Qualité des ajustements, mesurée par le résidu logarithmique maximal. À nt=318 :
0,034 à 0,081 dans la bande interne, 0,068 à 0,124 dans la médiane, jusqu'à 0,249
dans l'externe. À nt=424 : 0,033 à 0,082, puis 0,067 à 0,128, puis **0,123 à
0,417**. **Le résidu diagnostique lui-même le problème** : dans la bande externe
les séries ne sont pas des exponentielles, et raffiner le maillage ne les y
ramène pas — il **dégrade** le résidu externe de 0,249 à 0,417, le transitoire
non exponentiel y étant désormais résolu au lieu d'être amorti numériquement.
Deux anneaux externes rendent même une pente négative, −0,116 Ω à r = 20,625 à
nt=424 comme −0,150 Ω à nt=318 : la projection n'y suit aucun mode croissant
unique, et leur médiane de bande ne décrit aucun taux.

Vérification indépendante de l'identification du mode, à nt=424 : le rapport
δB/δv réellement mesuré dans la fenêtre d'ajustement, comparé au −k·b_z/s
qu'impose le vecteur propre. Il tombe à **0,2 à 1,9 %** de la valeur prédite
dans la bande médiane, contre 12 à 17 % dans l'interne et 11 à 73 % dans
l'externe. Le déficit de taux de 10,8 % de la bande médiane n'est donc **pas**
une erreur d'identification : c'est bien le mode canal local qui y croît, avec
la structure propre attendue à 2 % près. Que la bande interne, dont le taux
est le mieux accordé, porte une structure propre **moins** bonne que celle de
la médiane n'est pas expliqué ici et reste un point ouvert.

### Ordre de convergence observé

Les trois grilles exploitables de la bande médiane, 0,7022 puis 0,8473 puis
0,8919, donnent des incréments de 0,1451 puis 0,0445. En posant
rapport(h) = A − B·h^p avec h = 1/nt, ces trois points fixent **p = 2,36** et
une limite **A = 0,938**, soit un écart résiduel de 0,062. La bande interne,
1,0376 puis 1,0525 puis 1,0594, donne p = 1,19 et A = 1,077, soit 0,077.

Ces deux extrapolations sont **indicatives et non mesurées** : trois points
pour trois paramètres, donc zéro degré de liberté et aucun résidu à examiner.
L'ordre de 1,19 de la bande interne est de plus trop bas pour un schéma
d'ordre deux sur un problème lisse, ce qui suggère que sa dérive résiduelle
n'obéit pas à une seule loi de puissance. Les tester exige une cinquième
grille : nt=530 prédit 0,911 dans la bande médiane et 1,063 dans l'interne,
pour environ trois heures de CPU. **Rien dans le verdict ne repose sur cette
extrapolation.**

### Ce que la résolution contrôle et ce qu'elle ne contrôle pas

Un test d'effondrement sur tous les anneaux de tous les runs **échoue** : à
résolution comparable, environ 40 cellules par longueur d'onde, la bande
interne donne 1,04 et la bande externe 0,27. La résolution verticale n'est donc
pas la seule variable de contrôle. La seconde est le **temps écoulé en unités
de Ω⁻¹** : 5,43 dans la bande interne, 3,84 dans la médiane, 2,85 dans
l'externe. La bande externe n'a pas eu le temps de s'installer en croissance
exponentielle, ce que son résidu logarithmique de 0,25 confirme indépendamment.

La quatrième grille le confirme de la manière la plus directe : à nt=424 la
bande externe dispose de 54,6 cellules par longueur d'onde, **plus que la
bande interne n'en avait à nt=212** où elle rendait déjà 1,0376 avec 39,0, et
son rapport ne vaut toujours que 0,398 pour un résidu de 0,417. Ce n'est donc
pas la résolution qui lui manque.

Contrôle de résolution radiale à nt=212 : nr=40 donne 1,1142 dans la bande
interne contre 1,0376 à nr=64, et 0,6804 contre 0,7022 dans la médiane. La
direction radiale compte donc au niveau de 7 % dans la bande interne, bien que
le mode soit axisymétrique à k_r nul : c'est le fond, gradient de Ω et de
champ, qui demande cette résolution. nr=64 est retenu, nr=40 est insuffisant.

### Contrôle du coin polaire complet — échec instructif

Le contrôle à `--wedge 1.5708`, c'est-à-dire le coin pôle à pôle avec les
conditions d'axe, **ne survit pas** sur le domaine radial par défaut : à
t = 255,7 M l'inversion échoue avec D ≤ 0 dans la cellule (i=5, j=0), soit
r ≈ 11,4 et θ ≈ 0,007, au ras de l'axe nord. La cause est identifiable : le
tunnel polaire s'évacue, et avec un bord radial interne à r=10, **hors
horizon**, il n'a nulle part où se vider. `grmhd_s7_loop` y survit parce que
son bord interne est à r=1,2, à l'intérieur de l'horizon.

Le coin θ réduit du montage par défaut n'est donc pas seulement une économie :
c'est aussi ce qui rend la mesure robuste, puisque le raccord en ρ_FM vide le
champ bien avant les bords θ et qu'aucun tunnel polaire n'est simulé. Le
contrôle correct combine les deux domaines, `--wedge 1.5708 --rin 1.2
--rout 44 --nr 96`, et coûte environ deux heures à résolution utile sur ce
CPU : **il reste à faire**.

### Temps allongé — deux échecs instructifs, une seule cause

Le run à temps doublé, `--nt 212 --time 600 --seed 1e-8`, devait séparer la
résolution verticale du temps écoulé en Ω⁻¹ en portant la bande externe de
2,85 à 5,7 Ω⁻¹. Il **avorte à t = 572,9 M**, à 95 % du parcours, sans rendre
aucune mesure : `MHD recovery cell 11392 t=572.890213 D <= 0`.

Avec l'indexation `j·nr + i` de `FiniteVolumeMHD`, la cellule 11392 vaut
i = 0, j = 178 : le **premier anneau radial**, r ≈ 10,125, à θ ≈ 2,05 rad, soit
0,48 rad sous l'équateur et près du bord θ sud. C'est l'atmosphère ténue du
bord radial interne, là où le raccord en ρ_FM a déjà annulé le champ, à plus
de trois unités de masse des anneaux mesurés.

La cause est la même que pour le coin polaire : **le bord radial interne est à
r = 10, hors horizon et non causalement exclu.** À t = 300 M il tient ; à
t = 573 M l'atmosphère y a assez dérivé pour que l'inversion échoue. Le contrat
`RecoveryFailurePolicy::Abort` fait alors tomber tout le run, bandes saines
comprises. C'est le comportement voulu : la mesure n'est pas sauvée par le
fait que la défaillance soit loin du cœur.

Le remplaçant, `--time 540`, placé sous le temps de défaillance, **termine
sans avorter en 53,6 min et ne mesure rien.** Les invariants surveillés le
condamnent, et c'est leur rôle.

| Diagnostic | t = 300 M | t = 540 M |
|---|---:|---:|
| planchers au cœur | 0 | 266 660 |
| réparations au cœur | 0 | 266 652 |
| plafonds W puis σ | 0 puis 0 | 12 147 puis 741 090 |
| énergie ajoutée / M₀ | 2,9e−7 | **1,98** |
| gain maximal, bande interne | 214 | **1,2e7** |

Même grille, même domaine, même coin θ, même longueur d'onde ; seules changent
la durée et la graine, laquelle est 300 fois **plus petite**, donc plus
linéaire. La théorie linéaire prédit des gains de e^9,43, e^6,79 et e^5,10
selon la bande ; le run en rend 1,2e7, 3,4e6 et 1,3e6, soit trois à quatre
ordres de grandeur de trop **dans les trois bandes à la fois**. Ce n'est donc
pas une saturation locale du mode canal, c'est une contamination globale, et
à r = 14,875 le rapport δB/δv vaut −33,4 pour −1,08 attendu.

La fenêtre d'ajustement étant bornée en gain, chaque anneau la traverse dans
un intervalle de temps différent, ce qui **date la bascule**. Avec les pentes
mesurées :

| Anneau | fenêtre fermée vers | résidu log | état |
|---|---:|---:|---|
| r = 13,125 | 163 M | 0,030 | propre, rapport 1,057 |
| r = 16,125 | 306 M | 0,120 | dégradé |
| r = 17,875 | 306 M | 0,293 | dégradé |
| r = 19,125 | 461 M | 0,483 | détruit |
| r = 20,625 | au-delà | 1,013 | détruit |

Le dommage est **monotone dans l'instant de fermeture de la fenêtre** :
l'anneau interne, dont la mesure est finie vers 163 M, reste impeccable. La
contamination apparaît donc **entre 300 et 460 M**, ce qui est cohérent avec
l'échec dur à 572,9 M.

Un piège à signaler, parce qu'il est tentant. La bande externe passe de 0,398
à t = 300 M et nt=424 à 0,702 à t = 540 M et nt=212, ce qui ressemble à la
confirmation cherchée : le temps écoulé l'aiderait plus que la résolution.
C'est **inutilisable, et pas seulement incertain.** La croissance parasite
remonte les pentes mesurées vers la prédiction, donc cette amélioration
apparente est exactement ce qu'une contamination fabriquerait, et la fenêtre
de cette bande se ferme en pleine zone polluée. Ce chiffre ne figure pas
comme résultat.

**Conséquence : la question « résolution ou temps écoulé » n'est pas tranchée
directement, et ne peut pas l'être sur ce domaine.** Elle ne l'est que par
les deux arguments indirects déjà établis, l'échec du test d'effondrement à
résolution égale et le résidu logarithmique externe qui empire avec le
raffinement. Les deux échecs ont la même racine unique, le bord radial
interne hors horizon, et le montage par défaut est désormais borné :
**300 M tenus, dégradation entre 300 et 460 M, échec dur à 573 M.** Toute
mesure plus longue exige le domaine pénétrant l'horizon.

Ce domaine porte sa propre difficulté, qu'il faut énoncer avant de l'employer.
Le contrôle annoncé ailleurs dans ce document, `--rin 1.2 --rout 44 --nr 96`,
donne dr = 0,446, soit **plus grossier que le contrôle à `--nr 40` du domaine
par défaut**, dr = 0,400, que la section sur la résolution radiale déclare
insuffisant au niveau de 7 % dans la bande interne. Tel quel, ce contrôle
confondrait donc le changement de domaine avec une sous-résolution radiale
déjà connue pour compter. Retrouver dr = 0,25 sur [1,2 ; 44] demande nr=172.

### Contre-tests

| Contre-test | Attendu | Mesuré |
|---|---|---|
| K/Ω = 2,4, au-delà de la coupure √(2q)Ω ≈ 1,86 Ω | aucune croissance | **gain maximal 1,000** dans les trois bandes |
| Champ nul, même graine de vitesse | aucune croissance | gain maximal 1,005 |
| Graine divisée par dix | même taux | 1,0384 contre 1,0376 (interne), 0,7082 contre 0,7022 (médiane) |

La coupure est une prédiction nette de la relation de dispersion, obtenue en
changeant **seulement** l'intensité du champ : même maillage, même graine, même
chemin de code. K/Ω réalisé entre 2,42 et 2,45, s_prédit nul partout.
L'écart de taux avec la graine divisée par dix vaut 7e−4 Ω, pour un seuil fixé
à 0,02 Ω.

### Invariants et bilans

Mesurés sur la branche ensemencée, mêmes masques de région que
`grmhd_s7_loop`.

| Grille | résidu de masse / M₀ | résidu d'énergie / M₀ | ∇·B relatif | planchers au cœur | plancher ρ, plafonds W, σ |
|---|---:|---:|---:|---:|---:|
| 64×106 | 2,04e−15 | 4,10e−17 | 3,50e−13 | 0 | 0, 0, 0 |
| 64×212 | −1,32e−15 | −1,40e−16 | 5,12e−13 | 0 | 0, 0, 0 |
| 64×318 | −2,65e−15 | 1,06e−16 | 7,09e−13 | 0 | 0, 0, 0 |
| 64×424 | −4,21e−16 | 1,39e−16 | 5,11e−13 | 0 | 0, 0, 0 |

Le cœur du tore ne subit **aucune** intervention de plancher sur ces durées, et
ni le plancher de densité, ni le plafond de facteur de Lorentz, ni celui de
magnétisation ne se déclenchent nulle part.

Le libellé de la dernière colonne est à lire avec soin, et une version
antérieure de ce document l'annonçait à tort comme trois plafonds. Dans
`MHDLimits.cpp`, le compteur `density` est incrémenté par
`if (f.rho < l.minDensity)` : c'est un **plancher** de densité à 1e−9, donc il
ne peut se déclencher que dans le quasi-vide. Le compteur `sigma` est bien un
plafond de magnétisation, σ_max = 100, mais il est **mis en œuvre comme un
plancher de densité**, en relevant ρ jusqu'à (B²+(B·u)²)/(W²σ_max). Seul
`lorentz` est un plafond direct, W_max = 50. La distinction compte pour
interpréter un compteur non nul : un plancher de densité qui se déclenche
désigne l'atmosphère ténue, pas le tore, dont la densité est sept ordres de
grandeur au-dessus du plancher.

Le critère sur ∇·B est **normalisé**, et c'est un changement délibéré par
rapport à `grmhd_s7_loop`. Le diagnostic de `FiniteVolumeMHD` différencie le
champ densitisé et divise par le pas de maillage : sa valeur absolue croît
comme 1/(dr·dθ) à champ fixé. La borne de 1e−10 héritée de la boucle est donc
dépendante de la résolution et ne peut pas être transportée telle quelle sur un
maillage plus fin : elle serait franchie à nt=318 pour une raison purement
arithmétique. La version normalisée divise par max(√γ|B^r|/dr, √γ|B^θ|/dθ) et
exige moins de 1e−12, ce qui teste bien ce qu'elle prétend tester : que la
divergence reste à l'arrondi accumulé. Les valeurs absolues correspondantes
sont 1,94e−11, 3,65e−11, 7,58e−11 et 7,28e−11 ; la quatrième
ne poursuit pas la croissance des trois premières, ce qui ne change rien à
l'argument puisque le critère est la version normalisée.

### Verdict

Le seuil avait été fixé **avant mesure** à 0,15 sur la médiane de la bande
r = 16 à 18 à la grille la plus fine, avec un budget d'erreur annoncé de
l'ordre de v_φ² et de 1/kH.

* **Bande déclarée, r = 16 à 18, nt=424 : écart 0,1081 pour une tolérance de
  0,15. Le seuil est tenu.** Ni le seuil ni la bande n'ont été déplacés :
  c'est la grille qui a été affinée d'un cran, de 48,2 à 64,2 cellules par
  longueur d'onde, après l'écart de 0,1527 constaté à nt=318.
* **Cette quatrième grille était annoncée avant d'être calculée.** La version
  précédente de ce document, au commit `ed9239c`, la nommait déjà dans ses
  limites restantes : « Une grille à nt=424 coûterait environ deux heures sur
  ce CPU et n'a pas été faite. » Elle n'a donc pas été choisie après coup pour
  franchir la ligne, et le point est vérifiable dans l'historique git. Il
  importe, parce que la suite des rapports est monotone croissante vers 1 :
  raffiner améliore mécaniquement le chiffre, et sans cet engagement préalable
  le franchissement ne vaudrait rien.
* **La limite extrapolée tient le seuil elle aussi**, à 0,062 pour l'ordre
  observé de 2,36. C'est une confirmation, pas une mesure, et le verdict ne
  s'y appuie pas.
* **Mais `grmhd_s7_mri_torus --measure` rend toujours `fail` à nt=424**, sur
  une garde différente et elle aussi pré-déclarée : le résidu logarithmique
  maximal doit rester sous 0,25 dans chaque bande mesurée, et la bande externe
  donne 0,4166. Cette garde ne porte pas sur l'accord des taux mais sur la
  qualité des ajustements. Elle n'est pas déplacée non plus, et sa portée sur
  les trois bandes n'est pas restreinte après coup à la seule bande déclarée.
  À nt=318 cette même garde passait de justesse, à 0,2489 pour 0,25.
* **Bande interne, r = 13 à 15 : 1,0376 puis 1,0525 puis 1,0594** à 39, 58 et
  78 cellules par longueur d'onde. **Correction par rapport à la version
  précédente de ce document**, qui la déclarait « convergée en résolution » :
  elle dérive encore, de +0,7 % au dernier raffinement après +1,5 % au
  précédent. L'écart à retenir est donc **5,9 % à la grille la plus fine**, et
  non 5,3 %, et le mot « convergée » est retiré. Les ajustements y restent des
  exponentielles propres, résidu 0,033 à 0,082, et le temps écoulé y vaut
  5,4 Ω⁻¹. Cette bande satisfait la tolérance de 0,15 avec de la marge.

Le taux mesuré **excède** la prédiction newtonienne locale de 5,9 % dans la
bande interne et lui est **inférieur** de 10,8 % dans la médiane. Les deux
écarts sont bornés en module par les deux approximations assumées de la
référence — dynamique locale non relativiste, d'ordre v_φ², et localité WKB,
d'ordre 1/kH, soit 6,4 % et 9,1 % à l'intérieur, 4,8 % et 6,8 % au milieu —
mais **ils sont de signes opposés**, et ce budget ne prédit aucun signe. Il
borne l'écart, il ne l'explique pas. La dérive résiduelle en résolution des
deux bandes, de signes opposés elle aussi, interdit d'attribuer la différence
à la seule physique.

Donc : **le seuil pré-déclaré de 0,15 sur la bande pré-déclarée est tenu à la
quatrième grille, à 0,1081, mais la cible `grmhd_s7_mri_torus --measure` rend
`fail` sur la garde de résidu de la bande externe.** S7 n'est pas déclaré
validé. L'obstacle a changé de nature : ce n'est plus l'accord des taux dans
la bande déclarée, c'est le fait que la bande externe ne soit pas, à 300 M, en
croissance exponentielle — ce qui demande du temps d'évolution et non du
maillage, et ce que le run à temps doublé devait établir avant d'avorter.

### Limites restantes de cette mesure

* La bande médiane n'est pas convergée à 64,2 cellules par longueur d'onde
  verticale : 0,8919 à nt=424 après 0,8473 à nt=318, la montée se poursuit.
  Tester l'extrapolation à 0,938 demande une cinquième grille, nt=530, soit
  environ trois heures sur ce CPU. Elle n'a pas été faite.
* La bande externe demande davantage de temps, pas de résolution : elle dispose
  à nt=424 de 54,6 cellules par longueur d'onde, plus que la bande interne à
  nt=212, et reste à 0,398 avec un résidu de 0,417. À 2,85 Ω⁻¹ la série n'est
  pas exponentielle, et c'est cette bande qui fait échouer la cible.
* Le test direct du temps écoulé est **impossible sur le domaine par
  défaut**. `--time 600` avorte à t = 572,9 M sur le bord radial interne ;
  `--time 540` termine mais quitte le régime linéaire, avec 266 660
  planchers au cœur contre zéro à 300 M. Le montage tient 300 M et se
  dégrade entre 300 et 460 M. Le test exige le domaine pénétrant l'horizon,
  où nr=172 est nécessaire pour ne pas dégrader dr au passage, et dont le
  coût réel reste à mesurer.
* La référence analytique est **newtonienne locale** avec la loi de rotation
  relativiste. La relation de dispersion relativiste complète dans le repère
  comobile n'est pas dérivée ici, et les écarts de +5,9 % et −10,8 % ne sont donc
  pas décomposés entre leurs causes, seulement bornés en module par elles.
  Leurs signes opposés restent inexpliqués.
* Le domaine par défaut est un morceau méridien : bord radial interne à r=10,
  donc **hors horizon et non causalement exclu**, et bords θ à ±0,7 rad où le
  champ est nul par le raccord en ρ_FM. La différence appariée annule le fond,
  réajustement et transitoires de bord compris, au premier ordre en la graine,
  mais pas au-delà.
* β descend à 56 dans la bande interne : l'équilibre initial est perturbé de
  l'ordre de 2 %, et c'est précisément ce que les runs appariés neutralisent.
* Rien de tout ceci ne concerne la phase non linéaire. La saturation du mode
  canal et la turbulence entretenue restent **interdites en 2D par le théorème
  de Cowling** et exigent le 3D.
