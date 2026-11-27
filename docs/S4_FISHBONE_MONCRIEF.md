# S4 · Équilibre de Fishbone–Moncrief en Kerr

## Cas de référence

Le deuxième essai S4 reprend l’état hydro prograde de McKinney (2006), §4.3. En unités G = c = M = 1, a = 0,9375, r_in = 6, r_max = 12, Γ = 4/3 et ρ_max = 1. B = 0 et l’amplitude de la perturbation initiale est nulle. Le domaine couvre le tore entier, dont le bord équatorial externe est proche de 42 M. La période de coordonnées au maximum de pression est T = 2π(12^(3/2) + a) ≈ 267,08 M. [McKinney, 2006, paramètres du modèle](https://arxiv.org/pdf/astro-ph/0603045)

Le mouvement circulaire initial satisfait uʳ = uᶿ = 0 et Ω = uᵠ/uᵗ. La constante de rotation est ℓ = uᵗu_φ. Au maximum de pression on prend l’orbite géodésique prograde de fréquence Ω_K = 1/(r_max^(3/2) + a), d’où ℓ = 4,28128. En chaque point, on résout ℓ = (g_tφ + Ω g_φφ)(uᵗ)² avec (uᵗ)⁻² = −g_tt − 2Ωg_tφ − Ω²g_φφ. L’intégrale d’Euler donne ln h = [ln uᵗ − ℓΩ] − [ln uᵗ − ℓΩ]_bord. Le lobe physique occupe r ≥ 6 et h > 1. On fixe ρ = [(h−1)/(h_max−1)]^(1/(Γ−1)), puis u = ρ(h−1)/Γ et p = (Γ−1)u. [Ressler et al., annexe D, convention de rotation et enthalpie](https://academic.oup.com/mnras/article/454/2/1848/2892599)

L’initialiseur utilise le bloc circulaire analytique (t,φ) de Kerr. Le rayon, l’angle polaire et les composantes de la quadrivitesse circulaire ont les mêmes valeurs en Boyer–Lindquist et en Kerr–Schild entrant, car la transformation de t et φ ne dépend que de r. Le test recherche numériquement le maximum équatorial entre 8 et 18 M et retrouve 12 M. Sur neuf points intérieurs (trois rayons, trois angles), il différentie directement la pression et compare ∂ᵢp/(ρh) à (uᵗ)²(∂ᵢg_tt + 2Ω∂ᵢg_tφ + Ω²∂ᵢg_φφ)/2 pour i = r,θ. La seconde expression utilise les dérivées de KerrSchild de production. Le résidu absolu maximal vaut 3,26e−11, pour une tolérance de 1e−8.

## Chemin numérique et frontières

AxisGRHD évolue des profils axisymétriques arbitraires sur une grille uniforme (r,θ). Le test fournit le profil initial au constructeur. Pendant l’évolution, seules les primitives récupérées alimentent le schéma. La reconstruction PLM-MC, le solveur HLLE et l’inversion de pression viennent du chemin hydro de production utilisé par Bondi–Michel. L’intégrateur 2D utilise SSPRK2, deux flux par direction et un flux unique partagé à chaque face. Le pas vaut au plus 0,45 divisé par la somme des deux vitesses causales maximales divisées par les pas spatiaux correspondants.

Les primitives de vitesse sont les composantes contravariantes ũⁱ = uⁱ + βⁱuᵗ, avec W = αuᵗ. En Kerr–Schild sphérique le shift est radial. Pour tenir compte de γ_rφ on écrit la distance spatiale comme (A dr)² + (B dθ)² + (C dφ + H dr)², où C = √γ_φφ, H = γ_rφ/C, B = √γ_θθ et A = √(γ_rr−H²). Ce repère sert aux deux familles de faces ainsi qu’à la récupération. Les moments covariants sont transformés par la transposée du changement de base. Les vitesses d’onde et les flux incluent le lapse et le shift de chaque face.

Avec w = √γ, les cinq variables évoluées sont w(D, S_r, S_θ, S_φ, αE − βʳS_r − D), E = τ + D. Le choix de l’énergie de Killing permet d’évoluer l’énergie sur cette métrique stationnaire avec source nulle. Les sources de moment méridien sont √(−g) T^μν ∂ᵢg_μν/2, pression et pression centrifuge comprises. Le moment azimutal a une source nulle par axisymétrie.

Le domaine extérieur couvre 4 ≤ r ≤ 46 et 0,6 ≤ θ ≤ π−0,6, en coordonnées de Kerr–Schild. Chaque face externe copie la primitive de la cellule de bord (gradient nul). Ces conditions autorisent un flux entrant ou sortant. La tranche mesurée inclut les deux côtés de l’équateur et l’atmosphère entre la surface et les frontières. L’horizon et l’axe sont extérieurs au domaine de ce test.

L’atmosphère corote initialement avec la même loi Ω. L’initialisation applique ρ ≥ 1e−6 et u ≥ 1e−8 partout. Le contact avec le gaz ténu est traité par les flux. À chaque étage, avant l’inversion, un plancher spécifique u/ρ ≥ 1e−7 borne l’énergie minimale à D et Sᵢ fixés. Cette limite vient de h_min = 1 + Γε_min et de W_min² = 1 + Ŝ²/(D h_min)². Après l’inversion les bornes absolues sont ρ ≥ 1e−9 et u ≥ 1e−11. Toute correction est comptabilisée. Le premier pilote sans la borne spécifique a produit un état trop froid pour la récupération près du bord interne du tore. Les essais retenus incluent cette borne. Un échec d’inversion interrompt le calcul avant de valider le pas.

## Mesures sur CPU

Les masques sont fixés à t = 0 à partir de la densité du tore analytique, avant ajout de l’atmosphère. Le cœur comprend ρ_FM ≥ 0,1 et la couche de surface comprend 0 < ρ_FM < 0,1. Les cellules initialement extérieures sont exclues des normes du tore et incluses dans le bilan global. Pour X = ρ ou p, l’erreur est Σw|X−X₀|/ΣwX₀ dans le masque. Les mouvements parasites sont les RMS de uʳ et √γ_θθ uᶿ, pondérées par wρ₀. Le mouvement orbital azimutal est présent à t = 0. Le pic de pression est localisé par l’argmax 2D puis par une interpolation parabolique à trois points dans chaque direction. Son déplacement est mesuré depuis le pic interpolé de la grille initiale, tous les quarts d’orbite.

Mesures finales en MSVC Release, CUDA désactivé, sur l’Asus. Les temps muraux des essais individuels incluent l’initialisation et les mesures. Plusieurs exécutables indépendants ont partagé le CPU. Le pilote 40×24 sur T/8 a demandé 0,23 s.

| Grille | Durée | Temps | ρ cœur | p cœur | ρ surface | p surface | RMS r, θ cœur | RMS r, θ surface |
|---|---:|---:|---:|---:|---:|---:|---|---|
| 40×24 | T | 2,1 s | 2,742 % | 3,115 % | 6,436 % | 8,060 % | 0,00447 / 0,00324 | 0,0129 / 0,0150 |
| 80×48 | T | 15,3 s | 0,710 % | 0,884 % | 1,862 % | 1,909 % | 0,00100 / 0,000476 | 0,00680 / 0,00772 |
| 120×72 | T | 47,5 s | 0,360 % | 0,430 % | 0,993 % | 1,031 % | 0,000354 / 0,000288 | 0,00247 / 0,00194 |
| 80×48 | 4T | 56,8 s | 1,271 % | 1,127 % | 2,678 % | 3,116 % | 0,00116 / 0,000757 | 0,00801 / 0,00998 |
| 80×48, source réduite | T | 15,5 s | 68,14 % | 77,23 % | 69,40 % | 82,00 % | 0,0334 / 0,00877 | 0,0410 / 0,0150 |

| Essai | r du pic final | Déplacement maximal du pic (M, rad) | Δmasse / M₀ | Masse injectée / M₀ | Résidu du bilan / M₀ | Planchers ρ / énergie | Énergie au cœur / surface |
|---|---:|---|---:|---:|---:|---:|---:|
| 40×24 | 12,277 | 0,338 / 2,76e−5 | +1,89e−5 | 8,31e−10 | +2,36e−15 | 97 914 / 131 756 | 0 / 45 716 |
| 80×48 | 12,098 | 0,221 / 5,44e−4 | +2,32e−5 | 4,03e−9 | +1,55e−15 | 1 398 602 / 857 265 | 0 / 225 889 |
| 120×72 | 11,881 | 0,151 / 1,41e−4 | +2,24e−5 | 7,81e−9 | −4,46e−15 | 2 663 052 / 1 463 983 | 0 / 312 981 |
| 80×48, 4T | 12,105 | 0,295 / 0,0105 | +6,68e−5 | 8,03e−9 | −1,17e−15 | 1 688 306 / 1 269 289 | 0 / 598 189 |
| Source réduite | 10,262 | 2,082 / 0,00658 | +2,52e−5 | 1,19e−8 | +3,20e−16 | 530 750 / 207 374 | 234 / 156 656 |

Le résidu retranche à Δmasse les flux nets des quatre bords et les corrections des planchers, pondérés par les poids effectifs de SSPRK2. La masse est intégrée par radian en φ. Les compteurs dénombrent les interventions aux sous-étages, y compris les répétitions dans la même cellule. Les échecs de récupération sont nuls sur tous les essais du tableau. La faible masse injectée coexiste avec des corrections thermiques répétées dans la couche diluée.

Le contre-test multiplie par 0,9 la seule contribution cinétique (ρh/2)(uᵠ)² ∂ᵣg_φφ à la source radiale, sur le même maillage et la même durée. Le bilan de masse reste fermé. Le déplacement radial du pic dépasse 2 M et la RMS radiale au cœur est multipliée par 33. Le contre-test exige une erreur de densité au cœur supérieure à 5 % et une RMS radiale supérieure à 0,003.

À une orbite les quatre erreurs intégrées sur ρ et p diminuent à chaque raffinement. Pour ρ, les ordres observés sont environ 1,95 et 1,68 au cœur, 1,79 et 1,55 en surface. L’interpolation du pic et son écart signé à 12 M fluctuent avec l’échantillonnage du sommet lisse. La surface traverse les cellules différemment à chaque résolution, et ρ tend vers zéro au bord. La carte montre des erreurs relatives locales d’ordre unité à cet endroit, même lorsque la norme intégrée dans le masque passe sous 1 %. La validation porte sur les normes indiquées, avec atmosphère et planchers.

![Variation de densité et contour du tore initial](S4_TORUS_DENSITY.png)

Le test de régression impose à la grille fine des budgets de 1 % et 1,5 % sur ρ et p au cœur, 3 % sur p en surface et une décroissance des quatre erreurs intégrées sur les trois grilles. Les limites RMS sont de 0,003 au cœur et 0,01 en surface. Elles laissent une marge sur les valeurs mesurées et séparent le cas sain du défaut centrifuge. Sur chaque grille nominale, le pic doit rester à moins d’une cellule de sa position initiale dans chaque direction aux instants échantillonnés, avec zéro intervention thermique au cœur. Le budget de masse doit se fermer à 1e−10. L’essai à quatre orbites contrôle aussi la dérive à moyen terme à résolution intermédiaire.

## Relancer sur l’Asus

Dans le terminal développeur x64, avec Ninja, CMake et l’environnement Conda HDF5 actif pour la régression S3, depuis la racine du dépôt.

~~~powershell
cmake -S . -B build/bondi-msvc -G Ninja -DBHSIM_CUDA=OFF -DCMAKE_BUILD_TYPE=Release -DCMAKE_TRY_COMPILE_CONFIGURATION=Release "-DHDF5_ROOT=$env:CONDA_PREFIX/Library"
cmake --build build/bondi-msvc --target grmhd_tests grmhd_s1_consolidation grmhd_s2_tests grmhd_s3_tests grmhd_s4_bondi grmhd_s4_torus
ctest --test-dir build/bondi-msvc -j 3 --output-on-failure
.\build\bondi-msvc\grmhd_s4_torus.exe --pilot
.\build\bondi-msvc\grmhd_s4_torus.exe --long
.\build\bondi-msvc\grmhd_s4_torus.exe --control
.\build\bondi-msvc\grmhd_s4_torus.exe --map build/bondi-msvc/torus.csv
conda run -n sciences python grmhd/plot_torus.py build/bondi-msvc/torus.csv docs/S4_TORUS_DENSITY.png
~~~

Les huit tests CTest passent en 86,14 s lors de la dernière relance, dont les six régressions préexistantes avec Bondi–Michel et la sérialisation HDF5 S3. Le test CTest nominal du tore exécute les trois grilles sur une orbite et le second exécute le contre-contrôle. Le CSV et la figure sont optionnels. Le tracé utilise NumPy et Matplotlib dans l’environnement local sciences. La couleur représente (ρ−ρ₀)/ρ₀ par cellule, avec une échelle linéaire autour de zéro et une saturation à ±100 %. Le contour plein est la frontière du masque initial échantillonné sur la grille.

**Verdict.** Les deux cas hydro de S4 passent sur CPU. Le second valide l’équilibre du tore dans un domaine extérieur axisymétrique de Kerr aux précisions mesurées. La surface libre dans le vide, le traitement des axes et l’évolution magnétisée sortent du périmètre testé. Le writer de snapshots courbes reste à développer.
