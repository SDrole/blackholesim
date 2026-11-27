# S4 · Validation de l’accrétion de Bondi–Michel

## Point de départ

Le 24 novembre 2026, `main` pointe sur `7fef0ab` (durcissement pré-S4),
aligné avec la référence locale `origin/main`. Il n’y avait aucun changement
suivi ni aucune évolution GRHD dans `grmhd/`. Le fichier local non suivi a été
préservé. Le journal de session retrace le projet de rendu initial. La feuille
de route à cinq axes fait référence pour le solveur maison.

Une copie isolée de `7fef0ab` a été compilée avec MSVC 19.51, Ninja et HDF5
en Release. Les exécutables ont reproduit les comptes annoncés dans la
roadmap pour S0/S1 (24 assertions), la consolidation S1 (12), S2 (20,
145 036 cas) et S3 (91). L’écriture, la relecture et l’aller-retour HDF5 S3
ont été exécutés, avec un écart de 0 sur les données sérialisées. Le chiffre
de Carter du rendu 640×360 est historique. Le test de consolidation S1
recompile et exerce bien son oracle géodésique Boyer–Lindquist.

Pour Bondi–Michel, la disponibilité du backend HDF5 S3 est acquise et la
géométrie doit être valide partout où les flux et sources sont calculés.
`RadialGRHD` vérifie le domaine de la métrique, propage l’échec de
`metricAt` et contrôle les dérivées radiales dont dépendent les sources.
La contraction avec `∂ᵣg` suffit dans ce cas, donc le solveur
n’appelle pas `christoffel()`. Une inversion inadmissible interrompt le pas
sans avancer l’état ni le temps. Le vide, laissé ouvert dans l’oracle de
Riemann exact, ne conditionne pas cet essai de fluide positif. HLLE et le
limiteur MC suffisent pour ce profil lisse. HLLC concerne surtout la
résolution des contacts. Le writer S3 reste un backend plat 1D.

## Évolution radiale

`grmhd_radial` assemble `KerrSchild`, l’EOS Γ-law et la récupération S2,
le flux SRHD et HLLE de S3, et le limiteur MC partagé. La grille est uniforme
en rayon aréal (r), avec une quadrature au point milieu pour les états et
sources. Le flux de chaque face est partagé par les deux cellules voisines.
Le schéma utilise PLM-MC et SSPRK2. Avec `CFL = 0,4`, le pas est borné
par les vitesses radiales des cônes de lumière `−βʳ ± α/√γᵣᵣ`, ce qui
vaut `Δt ≤ 0,4 Δr` pour Schwarzschild en Kerr–Schild entrant. Seule
l’évolution acceptée contribue au bilan de masse et au temps simulé.
Le solveur est autonome et ne lie aucun fichier du ray tracer.

En unités `G = c = M = 1`, les primitives sont `(ρ, u, ũʳ)`, où `u`
est la densité d’énergie interne et `ũʳ = W vʳ` est la composante radiale
de la vitesse primitive HARM. On note `u^μ` la quadrivitesse et
`V = uʳ/uᵗ` la vitesse de transport en coordonnées. Les relations sont
`W = √(1 + γᵣᵣ (ũʳ)²)`, `uᵗ = W/α` et `uʳ = ũʳ − βʳ uᵗ`.
Pour `b = 2M/r`, `γᵣᵣ = 1+b`, `α = 1/√(1+b)` et
`βʳ = b/(1+b)`.

Les conservées Valencia sont `D = ρ W`, `Sᵣ = ρ h W² γᵣᵣ vʳ` et
`τ = ρ h W² − p − D`. Le schéma évolue ces trois quantités multipliées
par le volume `w = √γ/sinθ = r²/α` par unité d’angle solide.
À l’inversion, il divise par `w` et passe au repère spatial orthonormé
radial, avec `Ŝᵣ = Sᵣ/√γᵣᵣ` et `ũ̂ʳ = √γᵣᵣ ũʳ`. Aux faces, le même
repère sert aux deux états HLLE. Les flux locaux et leurs vitesses
caractéristiques passent en coordonnées par le facteur `α/√γᵣᵣ` et
le décalage `−βʳ`. Le flux de moment est ramené à la composante
covariante `Sᵣ` avant multiplication des trois flux par `w`.

La source densitisée du moment radial est
`Qᵣ = (r²/2) T^{ab} ∂ᵣg_ab`, avec
`T^{ab} = ρ h uᵃ uᵇ + p g^{ab}`. La pression contribue aussi via les
deux composantes angulaires. En notant `E = τ+D` et `F_E`, `F_S` les
flux physiques déjà densitisés, la combinaison de Killing `αE−βʳSᵣ`
a un flux `αF_E−βʳF_S` et une source nulle sur la métrique stationnaire.
La règle du produit donne la source de `τ`,
`(βʳQᵣ − (∂ᵣα)F_E + (∂ᵣβʳ)F_S)/α`, avec une source de masse nulle.
Le flux de masse aux centres vaut `w D V = r²ρuʳ`. On rapporte le
débit d’accrétion positif `Ṁ = −4πr²ρuʳ`.

## Référence indépendante et protocole

La référence emploie les intégrales stationnaires de Michel. Pour
`q = −uʳ > 0`, elle résout `J = r²ρq` et
`B² = h²(1−2M/r+q²)`, avec `p = Kρ^Γ` et
`h = 1 + ΓKρ^(Γ−1)/(Γ−1)`. On fixe `Γ = 4/3`, `rₛ = 8M`
et `ρₛ = 1`. Les conditions critiques donnent `qₛ² = M/(2rₛ)`
et `cₛ² = qₛ²/(1−3qₛ²) = 1/13`, donc `J = 16` et
`Ṁ = 64π ≈ 201,06193`. La métrique de production et les fonctions
numériques de flux, EOS, source et récupération n’entrent pas dans ce calcul.
[Richards, Baumgarte et Shapiro, équations 2–7 et annexe A](https://pmc.ncbi.nlm.nih.gov/articles/PMC8477202/)

Au rayon sonique, les racines se rejoignent et on prend directement l’état
critique. À l’extérieur de l’horizon, la dichotomie isole d’abord le minimum
de `h²(1−2M/r+q²)` à rayon fixé. Elle prend la racine de densité
inférieure au minimum pour la branche supersonique interne et la racine de
densité supérieure pour la branche subsonique externe. À l’horizon et en
dessous, on cherche l’unique racine admissible du côté où
`1−2M/r+q² > 0`. La forme rationalisée de `uᵗ` reste régulière à
`r = 2M`. Le test vérifie le changement de signe de
`q²/(1−2M/r+q²) − cₛ²` de part et d’autre de `8M` et contrôle
la normalisation de la quadrivitesse et la constante de Bernoulli, y compris
à l’horizon. Les résidus mesurés sont au plus `6,7e-16`.

La grille couvre `[1,6M, 20M]`. À la face interne, située sous l’horizon,
toutes les caractéristiques sortent du domaine. La pente du premier état
physique est calculée à partir des deux premiers centres pour extrapoler à
cette face. L’état fantôme interne est une copie du premier état physique,
et seul l’état amont physique fournit le flux. Les deux cellules fantômes
externes gardent les primitives analytiques du réservoir pendant les deux
sous-étages. Aucun état physique n’est réinjecté après l’initialisation.
La forme analytique prescrit donc le réservoir externe de ce test.

Le calcul dure `500M` pour un temps de traversée advectif de `113,911M`
obtenu en intégrant `uᵗ/q` du rayon interne au rayon externe. Les
mesures sont faites tous les `25M`, de l’état initial jusqu’au temps final.
Toutes les cellules physiques contribuent, y compris les premières et
dernières, celles sous l’horizon et celles autour du rayon sonique.
Les cellules fantômes sont exclues. La première reconstruction à gradient
nul à la sortie produisait localement une erreur de débit de premier
ordre. La pente unilatérale permet d’évaluer le maillage entier.

## Résultats MSVC Release

Valeurs finales adimensionnées à `t = 500M`. Les trois L1 sont des
moyennes sur les rayons des erreurs relatives absolues par rapport aux
points analytiques aux centres. `EṀ` est le maximum de
`|Ṁ/Ṁ_Michel − 1|`, et `ΔṀ` l’écart entre les débits maximal et
minimal, divisé par `Ṁ_Michel`. Le bilan de masse retranche à la
variation de masse discrète l’intégrale des flux numériques des deux faces
de bord, avec les poids SSPRK2, puis divise le résidu par la masse initiale.

| Cellules | Pas | L1 ρ | L1 p | L1 uʳ | EṀ | ΔṀ | Bilan masse |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 128 | 8 700 | 2,35e-4 | 3,93e-4 | 6,49e-5 | 5,81e-3 | 5,85e-3 | 8,09e-15 |
| 256 | 17 400 | 6,05e-5 | 1,03e-4 | 1,68e-5 | 1,60e-3 | 1,61e-3 | 8,11e-14 |
| 512 | 34 800 | 1,54e-5 | 2,62e-5 | 4,26e-6 | 4,20e-4 | 4,23e-4 | 2,41e-14 |
| 256, terme omis | 17 400 | 3,33e-2 | 4,44e-2 | 8,51e-2 | 5,79e-2 | 4,55e-3 | 5,67e-14 |

Ordres pour `ρ, p, uʳ, EṀ, ΔṀ` sur 128 → 256
(`1,96 / 1,94 / 1,95 / 1,86 / 1,87`) et 256 → 512
(`1,98 / 1,97 / 1,98 / 1,92 / 1,93`). À 512 cellules, les pics
échantillonnés de `EṀ` et `ΔṀ` sont `4,204e-4` et `4,230e-4`.
Sur les quatre essais, les minima échantillonnés sont au moins `0,44967`
pour `ρ` et `0,07751` pour `u`. Zéro échec d’inversion, zéro retour
froid à la précision machine, zéro repli de reconstruction et zéro
activation des garde-fous caractéristiques. Les activations de planchers
sont nulles dans les deux variables, car le solveur radial n’applique aucun
plancher correctif.

Le contre-contrôle retire uniquement `(r²/2) T^{rr} ∂ᵣg_rr` de la
source du moment et conserve la source d’énergie complète. Il atteint le
temps final avec un bilan de masse à l’arrondi. L’écart radial atteint
4,10 % pendant le transitoire puis revient à 0,46 % au dernier échantillon.
Au même instant le débit reste éloigné de la valeur Michel de 5,79 % au
maximum, soit 36 fois l’erreur du calcul sain à la même résolution. La
constance finale du débit et le bilan de masse sont donc insuffisants
pour détecter cette erreur sans comparaison à la valeur analytique.

Les bornes de régression portent sur les pics des échantillons. Chaque L1
doit rester sous `1e-3` et les deux métriques de débit sous `1e-2`.
Cela laisse respectivement un facteur d’environ 2,5 et 1,7 sur la grille
grossière tout en rejetant le contre-contrôle. Celui-ci doit franchir le
seuil de débit final et le seuil d’écart radial transitoire avec les mêmes
exigences de durée, de bilan et de diagnostics. L’ordre final est exigé
au-dessus de 1,5 pour chacune des cinq erreurs sur les deux raffinements.
Cette marge par rapport à l’ordre 2 laisse la troncature de bord et le
limiteur modifier l’ordre mesuré. Le bilan de masse final doit rester
sous `1e-11`, au-dessus du niveau d’arrondi cumulé mesuré.

## Reproduction

Depuis un terminal développeur x64 MSVC avec CMake, Ninja et la DLL HDF5
accessibles. Si HDF5 est fourni par Conda, activer l’environnement concerné
et ajouter `$env:CONDA_PREFIX/Library/bin` au `PATH` si nécessaire.
On peut omettre `HDF5_ROOT` si CMake trouve déjà la bibliothèque. Le calcul
S4 n’utilise pas HDF5, qui sert ici à reproduire le test de sérialisation S3.

```powershell
cmake -S . -B build/bondi-msvc -G Ninja -DBHSIM_CUDA=OFF -DCMAKE_BUILD_TYPE=Release -DCMAKE_TRY_COMPILE_CONFIGURATION=Release "-DHDF5_ROOT=$env:CONDA_PREFIX/Library"
cmake --build build/bondi-msvc --target grmhd_tests grmhd_s1_consolidation grmhd_s2_tests grmhd_s3_tests grmhd_s4_bondi
ctest --test-dir build/bondi-msvc -R '^grmhd_' --output-on-failure
ctest --test-dir build/bondi-msvc -R '^grmhd_s4_bondi' -V
```

Le périmètre validé est l’accrétion sphérique 1D sur Schwarzschild avec
réservoir analytique. Le calcul utilise un maillage linéaire et n’exporte
pas encore de snapshot courbe. Le tore de Fishbone–Moncrief, la géométrie
hydrodynamique avec spin et l’évolution au moins axisymétrique restent à
valider avant de clore S4.
