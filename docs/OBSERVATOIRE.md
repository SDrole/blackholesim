# Observatoire des tests BlackHoleSim

Sur l’Asus, double-cliquer sur **Observatoire.cmd** à la racine du dépôt. Le premier essai proposé fait évoluer deux tores magnétisés à 48×32 jusqu’à un huitième d’orbite. Cliquer sur **Lancer**. Les courbes, la carte et les compteurs proviennent des exécutables du build CPU sélectionné.

L'application utilise Python 3, Tk et CTest. Tous les traitements se font sur la machine. Elle découvre les tests par `ctest --show-only=json-v1` et lance la sélection avec `ctest -j 1 -V`. Le mode séquentiel permet de suivre une simulation à la fois et de lire son verdict. Les quatre préréglages longs S7 utilisent directement le même exécutable que CTest avec les arguments indiqués dans leur libellé. Le chemin du build, la commande lancée et son code de sortie sont accessibles dans l'application ou son export.

![Observatoire pendant une évolution du tore magnétisé sur une grille de 96 × 64 cellules](OBSERVATOIRE_APERCU.png)

## Lire la fenêtre

| Vue | Usage |
|---|---|
| Campagne | Choisir toute la suite, un seul test ou une variante longue. La colonne de gauche montre les essais en attente, en cours, réussis, échoués et interrompus. Sélectionner une ligne permet de revoir le résultat pendant que la suite continue. « Suivre le test actif » revient à la simulation en cours. |
| Évolution | Choisir une grandeur et une grille. Survoler un point pour lire la valeur. Le temps physique, le temps mural et la résolution apparaissent séparément. Après deux temps physiques distincts, l'estimation du temps restant utilise le rythme mesuré sur la grille courante. Les séries régionales partagent un axe, avec une couleur par région. |
| Carte du tore S7 | Afficher la densité nominale ou le cumul des planchers thermiques et réparations par cellule. Le rayon augmente vers la droite et θ vers le bas. La grille d'affichage échantillonne au plus 64×42 centres. Les moyennes et compteurs utilisent toute la grille physique. Les deux palettes ont une échelle logarithmique fixe pour que la même couleur conserve son sens au cours de la simulation. |
| Mesures | Chercher un libellé français, le nom technique d'une variable ou une région. Double-cliquer sur une grandeur pour tracer les observations correspondantes. Les densités et pressions moyennes du tore utilisent le volume propre. Le champ RMS utilise les trois composantes orthonormées. Les écarts appariés comparent les deux politiques au même instant. |
| Contrôles | Lire les assertions publiées par les tests, les premiers compteurs de corrections observés et les seuils du tore S7. Un seuil franchi en cours de calcul reste une observation intermédiaire. Le verdict final est celui de l'exécutable et de CTest. Un contre-test réussi indique que le défaut volontaire a bien été détecté. |
| Journal | Lire l'ordre d'émission des données et les tableaux numériques originaux. Chaque ligne de carte est condensée à ses dimensions dans cette vue. « Exporter le journal » enregistre les sorties de toute la sélection, y compris les cartes complètes et les mesures intermédiaires. Exporter avant de changer de campagne pour garder la trace de la précédente. |

## Cadence des données

- **Tore S7** : les diagnostics utilisent les pas CFL acceptés et les points de contrôle de l'essai. L'observatoire publie une mesure après environ 0,5 s murale, ou au prochain point de contrôle, avec les deux variantes synchronisées. La cadence varie avec le temps d'un pas et le coût des mesures. Les cartes et moyennes ajoutent du travail CPU. La durée mesurée avec l'interface inclut ce coût.
- **Bondi–Michel** : un point toutes les 25 unités de temps M. **Tore hydro S4** : un point à chaque contrôle existant du maximum de pression, normalement tous les quarts d'orbite. **Induction S5** : seize échantillons par évolution du profil oblique. **Colonne MRI** : cinq mesures par résolution et par graine. Le mode en croissance peut être comparé à sa prédiction analytique.
- **Autres contrôles** : lignes, cas tests et bilans apparaissent dès leur émission. Les grandeurs numériques nommées sont consultables par ordre de publication. Les tableaux positionnels et les assertions textuelles sont conservés dans le journal. Une mesure absente reste vide. L'application ne génère aucun point intermédiaire fictif.

## Build et lancement manuel

Utiliser la configuration Release CPU et les commandes de compilation de la [campagne S5–S7](S5_S7_VALIDATION.md). **Recompiler les exécutables** après l'ajout de la télémétrie. L'observatoire active `BHSIM_LIVE` dans les seuls processus qu'il lance. Sur Windows il ajoute le dossier DLL de HDF5 au PATH des tests si `HDF5_ROOT` est renseigné dans CMake. L'environnement Python de l'Asus contient Tk. Les dépendances graphiques se limitent à la bibliothèque standard.

~~~powershell
python tools/observatoire/app.py --build build/mhd-cpu
~~~

Le bouton **Arrêter** interrompt la campagne de cette fenêtre et son processus de calcul. Fermer une fenêtre pendant un essai effectue le même arrêt. Pour surveiller un essai, le démarrer depuis l'observatoire. Un test lancé dans un terminal distinct conserve ses propres sorties. Les résultats scientifiques et la signification des colonnes sont détaillés dans le [guide des mesures](LECTURE_DES_MESURES_GRMHD.md).

Chaque campagne laisse également un journal horodaté dans `build/mhd-cpu/observatoire/`, avec la commande, les mesures et les changements d'état. Les lignes de carte contiennent les valeurs de densité et les compteurs de chaque échantillon affiché. Le survol de la carte permet de les lire directement. Pour démarrer immédiatement le pilote magnétisé ou vérifier la transmission en direct, l'arrêt et l'identité des résultats du pilote avec et sans télémétrie :

~~~powershell
python tools/observatoire/app.py --run grmhd_s7_loop_smoke
python tools/observatoire/test_live.py -v
~~~
