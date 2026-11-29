# blackholesim — Roadmap complète (5 axes de réalisme scientifique)

Document de référence de la feuille de route. Décidé le 2026-08-25.
Complète `SESSION_LOG_AND_ROADMAP.md` (qui garde l'historique de session et
l'audit d'architecture polarisation/ingestion).

**Changement de périmètre majeur (2026-08-25)** : le point 5 passe de
« ingestion de snapshots publics » à « **développer notre propre solveur
GRMHD auto-cohérent** », séparé du ray tracer, en s'appuyant sur les méthodes
et références open source existantes. L'ingestion iharm HDF5 reste développée
— elle devient le format d'échange entre notre solveur et blackholesim, ET le
moyen de valider notre solveur contre des codes établis.

---

## Les 5 axes

| # | Axe | Dépendances | Effort |
|---|---|---|---|
| 1 | Variabilité temporelle + diffusion interstellaire | aucune | faible |
| 2 | Température électronique (R-high/R-low) | PlasmaState ✅ | faible |
| 3 | Synchrotron réel à 230 GHz | axe 2 | moyen |
| 4 | Polarisation complète I,Q,U,V + Faraday | axe 3 + vrai champ B | élevé |
| 5 | Solveur GRMHD maison auto-cohérent | — (piste longue parallèle) | très élevé |

## Briques transversales

| Brique | Rôle | État |
|---|---|---|
| `PlasmaState` | interface unique plasma → rendu (CPU + CUDA) | ✅ fait |
| Lecteur iharm HDF5 | snapshots publics + sortie de notre solveur | à faire |
| Écrivain iharm HDF5 | sortie de notre solveur GRMHD | à faire (axe 5) |
| Validation vs `ipole` | valide le transfert radiatif polarisé | à faire (axe 4) |
| Validation GRMHD | valide notre solveur (cas-tests + Porth 2019) | à faire (axe 5) |

---

## Ordre d'exécution recommandé

Principe : l'axe 5 est la piste longue (mois) ; les axes 1-4 sont des gains
en semaines. On avance les deux **en parallèle** plutôt qu'en série, et on
place tôt les briques qui débloquent la validation des autres.

**Phase A — gains rendu rapides (indépendants du GRMHD)**
1. Axe 1 : variabilité + diffusion interstellaire (le moins cher, autonome).
2. Axe 2 : `Theta_e` via prescription R-high/R-low (peuple le champ déjà
   réservé dans `PlasmaState`).
3. Axe 3 : synchrotron 230 GHz, Stokes I seul, coefficients Pandya.

**Phase B — vrai champ magnétique (débloque la polarisation)**
4. Lecteur iharm HDF5 + backend `sampleGRMHDSnapshot` → charger des
   snapshots **publics** : premier vrai champ B, et référence pour valider
   plus tard notre propre solveur.
5. Axe 4 : polarisation complète sur ces snapshots publics, validée contre
   `ipole` sur la **même** source physique.

**Phase C — solveur GRMHD maison (démarrable en parallèle dès maintenant)**
6. Axe 5 : voir la stratégie détaillée ci-dessous. Nos snapshots remplacent
   progressivement les snapshots publics une fois validés.

Rationale : la Phase B donne un champ B réel bien avant que notre solveur
soit prêt — donc l'axe 4 n'attend pas l'axe 5. Et disposer de snapshots
publics **avant** de finir notre solveur est ce qui rend sa validation
possible (comparaison directe sur le même problème).

---

## AXE 5 — Stratégie du solveur GRMHD

### Contrainte d'architecture (fixée)

```
[ grmhd/ solveur séparé ]  →  snapshots HDF5 (format iharm)  →  [ blackholesim ]
   exécutable autonome          format d'échange standard        ray tracer + transfert
```

Aucun couplage direct : le solveur ne connaît pas le ray tracer, le ray
tracer ne connaît que le format de fichier. Cela permet de valider chacun
indépendamment, et de continuer à consommer des snapshots publics.

### Stratégie de licence (vérifiée 2026-08-25)

| Code | Licence | Utilisation possible |
|---|---|---|
| Athena++ | BSD-3 | adaptation de code OK (avec attribution) |
| KHARMA | BSD-3 | adaptation de code OK (avec attribution) |
| iharm3D | BSD-3 (org AFD-Illinois ; **à reconfirmer fichier LICENSE**) | probablement OK |
| BHAC | **GPL v3** | ⚠️ copier son code rendrait blackholesim GPL |

**Principe clé** : les *équations et méthodes numériques* publiées dans les
articles ne sont pas soumises au droit d'auteur — s'en inspirer n'impose
aucune obligation. Seule la *copie de code source* est concernée. Donc :
lire BHAC pour comprendre = libre ; copier ses lignes = contamination GPL.
Privilégier Athena++/KHARMA/iharm3D si on veut adapter du code réel.

### Briques à construire, dans l'ordre

> **Découpage révisé le 2026-08-25.** La version initiale mélangeait hydro et
> MHD : elle testait l'inversion « en forte magnétisation » (S2) alors que le
> champ B n'arrivait qu'en S5, et proposait les tubes à choc de Komissarov
> (qui sont **SRMHD**) pour un cœur annoncé hydro (S3). Le découpage ci-dessous
> sépare proprement hydro → GR hydro → MHD → GRMHD.
>
> Précision importante : l'inversion U→P **hydro** (S2) et l'inversion
> **magnétisée** (S5) ne sont PAS la même brique à un terme près — ce sont deux
> algorithmes différents, le second nettement plus dur (c'est celui de Noble et
> al. 2006, là où les codes cassent réellement).

**S0 ✅ FAIT + S1 ✅ FAIT & CONSOLIDÉ (2026-08-25)** — `grmhd/` : `Grid.hpp`,
`Coordinates.hpp` (MKS), `KerrSchild.hpp/.cpp`, `LinAlg.hpp`, `tests_s1.cpp`,
`tests_s1_consolidation.cpp`. Cibles CMake `grmhd_tests` et
`grmhd_s1_consolidation`. Reste ouvert : backend HDF5 (contrainte ferme
ci-dessus), écriture d'état fluide (rien à écrire tant qu'il n'y a pas de
fluide).

**Résultats de consolidation S1 — la géométrie est verrouillée :**

*Bloc A — schéma de différentiation des Christoffels (validé contre un oracle
indépendant : différentiation par PAS COMPLEXE `Im[f(x+ih)]/h`, exacte à la
précision machine car sans soustraction donc sans annulation catastrophique).*
- Différences centrées vs pas complexe : `∂_r g` 7,6e-11, `∂_θ g` 1,6e-10.
- Balayage du pas `h` sur 10 décades : courbe en V classique, optimum
  empirique à `h≈1e-4` (8,5e-12). Le `h=1e-6` de production est ~10× au-dessus
  de l'optimum, donc **dans le plateau** — validé, pas sur un flanc.
- **Proximité de l'axe polaire — AUCUNE contrainte de maillage.**
  ⚠️ Voir ci-dessous : les deux versions précédentes de ce diagnostic étaient
  fausses, corrigées après peer review externe.

*Bloc B — validation croisée contre le ray tracer Boyer-Lindquist* (oracle
INDÉPENDANT : formalisme hamiltonien canonique, code de production déjà
validé par la conservation de Carter). `src/Metric.cpp` et `src/Geodesic.cpp`
sont liés directement dans la cible de test.
- Accord KS↔BL sur `(r, θ)` à λ=20 : **1,5e-12** sur 5 géodésiques
  (spins 0 / 0,5 / 0,9 / 0,998 ; équatoriales et inclinées ; dont une proche
  horizon). `r` et `θ` étant des coordonnées PARTAGÉES entre BL et KS, la
  comparaison est directe — aucune transformation dans le test, donc aucun
  risque d'erreur introduite par le test lui-même.
- Invariants KS (E, Lz, nullité) : 4,6e-11. Carter côté BL : 3,4e-15.
- **Convergence : ordre observé +4,04** dans le régime de troncature
  (dl 0,8 → 0,4), puis dégradation vers le plancher ~1e-12 imposé par la
  différentiation numérique des Christoffels. Conforme à RK4.

> ⚠️ **Second piège méthodologique (même famille que la tautologie T3).** Le
> test de convergence a d'abord été dimensionné à partir de dl=0,02 : l'écart
> y valait déjà ~1e-12, c'est-à-dire le plancher numérique. Les « ordres »
> mesurés oscillaient (+2,7 / −2,2 / +2,3) — **on mesurait du bruit d'arrondi
> en croyant mesurer une convergence**. Corrigé en partant de pas nettement
> plus grossiers et en n'évaluant l'ordre que sur les paires dont les deux
> erreurs dépassent franchement le plancher.
>
> Règle à appliquer systématiquement : **un test de convergence n'est valide
> que dans le régime où l'erreur de troncature domine** — il faut le vérifier
> explicitement, pas le supposer.

> ⚠️⚠️ **Troisième piège, le plus instructif — diagnostic A3 faux DEUX FOIS,
> corrigé par peer review externe du commit `5cb2915`.**
>
> J'avais affirmé qu'une « réflexion non analytique » de `|sinθ|` en
> franchissant l'axe dégradait `∂_θ g`, et j'en avais tiré une contrainte de
> maillage `θ ≥ 1e-2 rad`. **Les deux affirmations sont fausses.**
>
> *Réfutation analytique* : dans `metricFromTrig`, `st` n'intervient QUE par
> `s2 = st*st` et `ct` que par `ct*ct`. Le carré efface la valeur absolue —
> `(|sinθ|)² = sin²θ` exactement. Les composantes de g sont donc des fonctions
> de `sin²θ`/`cos²θ`, **paires et analytiques** autour de θ=0 : `g(-θ)=g(θ)`
> est la bonne prolongation, pas une réflexion parasite. (Le plancher `1e-14`
> ne s'active que pour θ<1e-14, jamais dans la plage testée.)
> Vérifié numériquement : `A3a` donne **exactement 0,000e+00**.
>
> *Origine réelle de l'artefact* : g étant paire, `∂_θ g` est IMPAIRE donc
> `→ 0` sur l'axe. Mon test normalisait une erreur d'arrondi qui NE s'annule
> pas par une référence qui s'annule ∝θ. Mesures à r=4, a=0,9 :
>
> | θ | err absolue | rel/\|∂_θg\| | rel/max\|g\| | \|∂_θg_ref\| |
> |---|---|---|---|---|
> | 1e-7 | 3,5e-10 | **1,05e-4** | 2,1e-11 | 3,4e-6 |
> | 1e-3 | 5,6e-10 | 1,67e-8 | 3,3e-11 | 3,4e-2 |
> | 1e-1 | 5,7e-10 | **1,70e-10** | 3,4e-11 | 3,34 |
>
> L'erreur absolue et l'erreur relative à `max|g|` (échelle non évanescente,
> dimensionnellement homogène) sont **plates sur 6 décades**. Seul le ratio
> mal conditionné explose, exactement ∝1/θ.
>
> *Ce qui compte réellement* — les Christoffels, seuls utilisés par le
> solveur : erreur relative **6,2e-13 à θ=1e-5**, meilleure que loin de l'axe
> (2,9e-11 à θ=0,5), car `max|Γ|` croît en 1/θ et les grandes composantes sont
> calculées avec une bonne précision relative.
>
> **Conclusion : aucune contrainte de maillage polaire. Le schéma est fiable
> jusqu'à au moins 1e-5 rad de l'axe.**
>
> Règle ajoutée : **choisir une échelle de normalisation qui ne s'annule pas
> là où l'on mesure** — sinon on diagnostique le conditionnement de sa propre
> métrique d'erreur, pas le code. Et corollaire méthodologique : deux erreurs
> successives sur le même point sont passées à travers mes propres tests ; la
> revue externe reste indispensable.

**S0 — Infrastructure & sortie**
Répertoire `grmhd/`, cible CMake séparée, structures de grille, interface
d'écriture d'état. *Fait en premier volontairement* : pouvoir dumper et
inspecter est l'outil de debug principal de tout ce qui suit.
*Note dépendance* : HDF5 n'est pas installé en local (absent de winget ;
conda est la voie). À S0-S1 il n'y a aucun état fluide à écrire — backend
binaire/CSV sans dépendance d'abord.

> 🔒 **CONTRAINTE FERME (décidée 2026-08-25)** — le writer **iharm HDF5 doit
> être opérationnel au plus tard PENDANT S3**, avant qu'on accumule des états
> fluides significatifs, et **obligatoirement avant de commencer S4**.
> Raison : ne pas repousser cette dette technique au moment où le solveur
> sera déjà complexe — changer de format de sortie sur un code mûr coûte
> beaucoup plus cher, et sans écriture standard on ne peut ni inspecter
> sérieusement, ni comparer aux codes de référence, ni alimenter
> blackholesim. Cette contrainte prime sur toute tentation de « on verra à
> S5 ».

**S1 — Métrique & coordonnées (Kerr-Schild)**
⚠️ Différence importante avec l'existant : le ray tracer utilise
Boyer-Lindquist (singulier à l'horizon). Un solveur GRMHD a besoin de
**Kerr-Schild** (pénétrant l'horizon) + transformation MKS (maillage log en
r, concentration en θ vers le plan équatorial).
Livrables : `g_μν`, `g^μν`, `√-g`, symboles de Christoffel.
*Tests* : `g·g⁻¹ = I` ; `√-g` vs formule analytique `Σ sinθ` (validation
indépendante de la métrique covariante) ; symétrie de Γ ; stationnarité +
axisymétrie ; régularité à l'horizon (composantes finies en `r₊`,
contrairement à BL) ; **conservation des quantités de Killing `p_t`, `p_φ` et
du caractère nul le long de géodésiques intégrées** (le vrai test de la
connexion).

> ⚠️ **Piège méthodologique rencontré et corrigé (2026-08-25).** La version
> initiale annonçait la compatibilité métrique `∇_λ g_μν = 0` comme « le vrai
> test de la connexion ». C'est **faux** : en substituant la définition de Γ,
> on obtient identiquement `∂_λ g_μν - ∂_λ g_μν = 0` — la relation est une
> **tautologie algébrique**, vraie même avec des dérivées de métrique
> complètement fausses. Elle ne détecte qu'une faute de transcription dans la
> formule de Γ elle-même.
>
> Le symptôme qui a trahi le problème : le test rendait 8e-16 (précision
> machine) là où la différentiation numérique impose un plancher ~1e-9.
> **Un test meilleur que sa limite théorique ne teste pas ce qu'on croit.**
> Conservé comme T3 (il garde une valeur : détection de faute de frappe dans
> Γ), mais le test réel est désormais T8 (géodésiques), qui rend 1e-13…1e-11
> — dominé par de vraies erreurs numériques, signature d'un test authentique.
>
> Règle générale à appliquer aux étapes suivantes : **se méfier d'un test qui
> passe trop bien**, et vérifier algébriquement qu'il n'est pas satisfait par
> construction.

**S2 ✅ FAIT & VALIDÉ (2026-08-25)** — `grmhd/EOS.hpp`, `grmhd/Fluid.hpp/.cpp`,
`grmhd/tests_s2.cpp`, cible `grmhd_s2_tests`. **145 036 cas testés, 0 échec.**

*Conventions verrouillées* (pensées pour survivre à S4/S5) :
- Primitives `P = (ρ, u, ũ^i)` — convention HARM : `u` = densité d'énergie
  interne (pas la pression) ; `ũ^i` = vitesse relative à l'observateur normal.
  **Choix décisif** : `ũ^i` est SANS contrainte, donc `W = √(1+γ_ij ũ^i ũ^j)`
  rend une vitesse superluminique structurellement impossible. Espace plat :
  `ũ^i = W v^i`.
- Conservées `U = (D, S_i, τ)` (Valencia) : `D = ρW`, `S_i = ρhW²v_i`,
  `τ = ρhW² − p − D`. Le `−D` préserve la précision en limite newtonienne.
- **Densitisation NON stockée** : facteur commun qui se simplifie exactement
  dans l'inversion ; appliquée par le solveur de flux (S3/S4).
  `ConservedState` n'aura pas à changer.
  ⚠️ **Deux conventions coexistent, ne pas les confondre** (vérifié) :
  Valencia — celle de nos définitions — densitise par **√γ** (déterminant de
  la 3-métrique) : `D = √γ ρW`, `S_i = √γ ρhW²v_i`, `τ = √γ(ρhW²−p) − D` ;
  HARM utilise les projections de coordonnées `T^t_ν` et densitise par
  **√-g = α√γ**. Les deux coïncident pour `D`, mais écrire « √-g » pour la
  forme Valencia est une erreur.
- **Lapse et shift n'apparaissent PAS dans les définitions de `D`, `S_i`, `τ`**
  (correction post-peer-review) : ce sont des projections eulériennes locales
  du tenseur énergie-impulsion, de forme algébrique inchangée en espace
  courbe. α et β^i entrent dans les **flux** (`F^i = α(...) − β^i U`), les
  **termes sources** (dérivées de la métrique), et la relation primitive ↔
  quadrivitesse (`u^t = W/α`, `u^i = ũ^i − W β^i/α`).
- EOS Γ-law isolée derrière `IdealGasEOS` (pression, enthalpie, c_s²).
- *Changera en S4* : `W = 1/√(1 − γ_ij v^i v^j)` (la 3-métrique remplace
  `δ_ij`), indices montés/baissés par `γ_ij`, et α/β^i dans flux + sources —
  structures inchangées. *En S5* : ajout de `B^i` + termes de Maxwell (ajout
  de champs) ; l'inversion magnétisée est un algorithme DIFFÉRENT, pas une
  retouche.

*Inversion* : 1D en pression, encadrement explicite vérifié AVANT itération,
Newton sécurisé (rtsafe : bascule en bisection si sortie du bracket ou
progrès insuffisant → convergence garantie par la bisection, vitesse par
Newton). Statut complet retourné (convergence, itérations, résidu, raison
d'échec, W, recours à la bisection). **Aucun plancher correctif** : les états
inadmissibles sont signalés, jamais réparés — la politique de planchers est
une décision explicite de S3.

*Trois bugs numériques trouvés et corrigés pendant la validation* :
1. **Échelle du critère de convergence.** Le résidu `f` est une PRESSION ;
   je le normalisais par `max(|p|, τ, D)`. Pour ρ=1e6 et u=1e-8 cela tolérait
   `|f| ≤ 1e-8` alors que la racine vaut `p ≈ 3,3e-9` — l'erreur admise
   dépassait la quantité cherchée. Le fluide au repos, pourtant exactement
   soluble, sortait à 8e-4 d'erreur. → critère RELATIF à `p`.
2. **Annulation catastrophique dans `u`.** La forme naïve
   `u = ρ(h−1−p/ρ)` soustrait des termes contenant tous la masse au repos.
   Réécriture algébriquement exacte : `u = [τ − D(W−1)]/W² − p(1−1/W²)`.
   Au repos (W=1) : `u = τ` EXACTEMENT, `D` n'intervient plus. Le test
   « fluide au repos » est passé de 8e-4 à **0,000e+00**.
3. **Modèle d'arrondi du seuil « froid ».** L'erreur sur `D(W−1)` n'est pas
   `eps·D(W−1)` : comme `1−v² ~ 1/W²`, l'arrondi ABSOLU de `v²` devient une
   erreur relative `~eps·W²` sur `W`, d'où une contribution `~½·eps·D·W` qui
   DOMINE. L'ignorer sous-estimait le seuil d'un facteur ~80 et faisait
   rejeter 438 états valides.

*Domaine mal conditionné — DOCUMENTÉ, non masqué* : la borne d'erreur dérivée
est `δu/u ≈ ½·eps·(κ + 2W²)` avec `κ ≡ ρW²/u`. Vérifiée sur 5000 cas contre
un oracle `long double` : rapport observé/prédit **max 5,25**. Conséquence
pratique : `u` perd des chiffres quand `u/ρ` est petit ET `W` grand
(ex. `u/ρ=1e-8`, `W=100` → ~4 chiffres restants). **Inhérent à la
formulation conservative** (u est une différence de grands termes), pas un
défaut d'algorithme — à garder en tête pour la politique de planchers de S3.

*Diagnostic non fatal `coldAtMachinePrecision`* (ajouté après peer review de
`0eb4627`) : quand `u` tombe sous le plancher de résolution, le recovery
**réussit** (`converged=true`, `failure=None`, `u=0` = meilleur état
représentable) mais pose ce drapeau, DISTINCT de `RecoveryFailure`. Sans lui,
S3 ne pourrait pas distinguer un vrai fluide froid d'un état dont l'énergie
interne est passée sous le plancher — ce qui contredirait la règle « les
limites de conditionnement se signalent, ne se masquent pas ». 2759 cas
signalés sur les 145 036 testés. Le critère porte sur le RÉSULTAT (`u` sous le
plancher) et non sur la branche de code empruntée : un fluide réellement froid
dont l'arrondi rend `f(0)` légèrement positif passe par l'itération normale et
ressort avec `u ~ 1e-17` — même perte d'information, donc même signalement.

*Indistinguabilité DÉMONTRÉE, pas supposée* (bloc D des tests) : pour
`δ/ρ ≲ 1e-18`, l'état conservé `U(u=δ)` est **bit à bit identique** à `U(u=0)`
(écarts mesurés en ULP : 9335 → 93 → 1 → 0 quand δ/ρ passe de 1e-12 à 1e-18).
Aucun algorithme ne peut donc récupérer lequel des deux était l'état initial :
c'est une limite d'INFORMATION dans la représentation conservative, pas une
limite de notre inversion. Documenté comme tel plutôt que de prétendre trancher.

> ⚠️ **Quatrième piège méthodologique** : mon premier modèle de conditionnement
> (`½·eps·κ` seul) prédisait des bornes SOUS l'epsilon machine pour les fluides
> chauds (κ→0) — une borne qu'aucun calcul ne peut respecter, d'où des rapports
> observé/prédit de 3,6e6 sur des cas parfaitement sains. Il manquait le terme
> `2W²`, qui subsiste quand κ→0. **Une borne d'erreur théorique doit toujours
> être confrontée au plancher machine avant d'être utilisée comme critère.**

**S2 — Primitives ↔ conservées, HYDRO relativiste (sans champ B) — spécification**
`P→U` analytique ; `U→P` par recherche de racine 1D — docile comparé au cas
magnétisé.
*Test* : aller-retour `P→U→P` sur un large domaine, **facteurs de Lorentz
élevés** (pas de magnétisation ici : elle n'existe pas encore). Test
unitaire pur, aucune simulation.

**S3 ✅ FAIT & VALIDÉ (2026-08-25)** — `grmhd/Flux.hpp/.cpp`,
`Riemann.hpp/.cpp`, `Solver1D.hpp/.cpp`, `ExactRiemannSRHD.hpp/.cpp`,
`Hdf5Writer.hpp/.cpp`, `tests_s3.cpp`, cible `grmhd_s3_tests`.
**44 tests, 0 échec.**

*Briques indépendamment remplaçables* : flux | reconstruction (PCM / PLM-minmod
/ PLM-MC) | Riemann (HLLE) | CFL | mise à jour | floors | CL. Changer de
reconstruction ou de solveur = changer un enum.

*Résultats clés* :
- **Flux** dérivés du tenseur énergie-impulsion (pas recopiés) ; l'identité
  `F_τ = (τ+p)v == S^x − D v^x`, issue de deux dérivations distinctes, est
  vérifiée à 7,2e-16.
- **Caractéristiques relativistes** : formule complète avec vitesses
  transverses, validée contre l'oracle algébrique `(v±c_s)/(1±v c_s)` à
  3,3e-16 dans le cas sans transverse, causalité `|λ|<1` sur 1815 états.
  Contre-exemple explicite : à `vx=0,9, vt=0,3`, le naïf `v+c_s = 1,4752` est
  **superluminique** alors que `λ⁺ = 0,9613`.
- **Conservation globale** (périodique, 76 pas) : `Δ∑D = 2,2e-16`,
  `Δ∑τ = 0,0`, `Δ∑S_x = 2,7e-15` — télescopage exact, un flux de face unique
  partagé par les deux cellules adjacentes.
- **Convergence lisse** (PLM-MC + SSPRK2) : L1 = 1,49e-6 → 3,69e-7 → 8,55e-8
  → 2,03e-8 pour nx = 50→400, **ordre observé 2,01 / 2,11 / 2,08**.
- **Oracle de Riemann EXACT** indépendant (ondes exactes + racine sur p*,
  aucune algèbre partagée avec le solveur numérique). Validé par les relations
  de Rankine-Hugoniot (2,4e-11 au choc le plus fort) ET par comparaison à la
  littérature : MM1 `p*=1,4477 v*=0,7140`, MM2 `p*=18,597 v*=0,9604`.
- **Tubes à choc** : L1 décroissante avec la résolution sur les 3 problèmes ;
  PLM 5,5× plus précis que PCM (1,80e-1 → 3,25e-2).
- **Boost de Lorentz** : scalaires `ρ`, `u` invariants (2,8e-15 / 6,9e-15),
  `u^μu_μ = −1` à 1,1e-16, `p*` invariant sous boost du problème (5,1e-15) et
  `v*` suivant l'addition relativiste (2,2e-16).
- **Floors : 0 sur TOUS les tests** (lisse et tubes à choc), 0 échec de
  recovery, 0 `coldAtMachinePrecision`. Aucun test ne passe grâce à des
  réparations.
- **HDF5 opérationnel** (dette de roadmap soldée) : écriture + relecture
  vérifiées, aller-retour exact à 0,0.

> ⚠️ **Cinquième piège — j'ai reproduit exactement l'erreur de S1-A3.**
> Le contrôle des relations de Rankine-Hugoniot normalisait le résidu par
> `|mom1|`. Or au choc fort, `mom = ρhW²v(v−Vs) + p` est la somme de deux
> termes ~900 et ~1000 qui se compensent pour valoir ~1 : trois chiffres
> perdus par annulation, et diviser par ce résultat minuscule amplifiait
> l'arrondi d'un facteur ~1000 (8,3e-9 affiché).
> Test discriminant décisif : recalculer le contrôle en `long double` n'a
> **rien changé** (8,27e-9 identique) — donc le problème n'était pas
> l'arithmétique du test mais sa NORMALISATION. En normalisant par l'échelle
> des termes réellement sommés : 8,3e-12. La règle « ne pas normaliser par une
> quantité qui s'effondre là où l'on mesure » doit être appliquée
> systématiquement, y compris quand on croit l'avoir déjà intégrée.

*Bug réel trouvé dans l'oracle* : le signe de la branche de détente était
inversé sur LES DEUX familles d'ondes (`p*` sortait à 1e8 au lieu de ~1,45).
Corrigé en repartant des invariants de Riemann : famille gauche `(u−c)`
⟹ `dv/dp < 0`, famille droite `(u+c)` ⟹ `dv/dp > 0`. La concordance avec les
valeurs publiées de MM1/MM2 confirme la correction.

*Corrections post-peer-review du commit `c0e028c`* (5 points) :
1. **Contrat de conservation sur `U`.** `recoverPrimitives` resynchronisait
   systématiquement `cons[i] = P→U`, injectant à chaque sous-étage l'arrondi
   d'un aller-retour dans la variable ÉVOLUÉE. Désormais `U` n'est réécrit que
   si `P` a été **réellement modifié** par une politique explicite ; compteur
   `conservativeResyncs` à l'appui. Tests D6/D7 : **0 resynchronisation** sur
   tous les problèmes sains, `U` bit-à-bit intact.
   *Contrat en cas d'échec de recovery* : politique explicite `Abort` par
   défaut (le pas est marqué en échec, `solver.ok()` devient faux et
   `advanceTo` s'arrête) — un échec sur un problème SRHD propre signale un vrai
   défaut, continuer sur une ancienne primitive produirait un résultat
   plausible et faux. `FallbackToPrevious` reste disponible, explicitement
   étiquetée NON CONSERVATIVE, pour l'usage GRMHD futur où quelques échecs en
   zone de jet sont inévitables.
2. **Oracle : le terme « exact » est maintenant justifié.** La quadrature RK4
   (N=2000 fixe) a été remplacée par la **forme close**, obtenue en intégrant
   analytiquement l'invariant de détente pour une Γ-law — dérivation faite
   dans le code (`h = (Γ−1)/(Γ−1−c_s²)` puis `dp/(ρhc_s) = 2dc_s/(Γ−1−c_s²)`,
   d'où `(1+v)/(1−v) = [(1+v_K)/(1−v_K)]·exp(2·sign·[g(c_s)−g(c_K)])`).
   La quadrature est conservée comme **contre-vérification indépendante** :
   elle converge vers la forme close à l'**ordre 3,99** puis plafonne à ~1e-15
   (précision machine), ce qui établit que la forme close EST la limite exacte
   de l'intégration. Le garde-fou de vitesse est instrumenté :
   **0 déclenchement**.
3. **Round-trip HDF5 complet** : relecture de TOUS les datasets écrits
   (`RHO, UU, U1, U2, U3, x`) + attributs (`t, gam, nx`) **et** des attributs
   de provenance (`bhsim_stage, metric, absent_fields`), qui portent
   l'information « ce n'est pas un snapshot iharm complet ». Écart **0,0**.
4. **HDF5 portable** : plus aucun chemin utilisateur dans le dépôt.
   `find_package(HDF5)` d'abord, puis indices dérivés de l'ENVIRONNEMENT
   (`CONDA_PREFIX`, répertoire du `python` du PATH), override
   `-DHDF5_ROOT=<prefix>` toujours possible. Si HDF5 est absent, la cible se
   construit sans les tests de sérialisation (`BHSIM_HAVE_HDF5` non défini,
   stubs qui échouent explicitement) plutôt que de bloquer tout le projet.
5. **`reconstructionFallbacks` instrumenté**, distinct des floors ρ/u, des
   échecs de recovery et de `coldAtMachinePrecision`. Affiché sur les tubes à
   choc : **0** partout — le chiffre vient de l'instrumentation, pas d'une
   affirmation.

*Corrections post-peer-review du commit `757cb7b`* (contrat `Abort`) :
La revue a relevé que la politique `Abort` **ne tenait pas son contrat**. Vérifié
sur le code : (a) `step()` posait `ok_ = false` mais poursuivait jusqu'au second
étage SSPRK2 et exécutait `t_ += dt` ; (b) `computeRHS()` n'appliquait pas du
tout la politique — il repartait de `prim_[i]`, une primitive **périmée**, donc
bâtissait des flux sur un état non récupéré, exactement ce que `Abort` prétend
interdire ; (c) `initialize()` ne remettait à zéro ni `ok_` ni les compteurs,
si bien qu'un solveur ayant échoué contaminait le test suivant.

Corrections :
1. **Point unique de politique** : `recoverWithPolicy()`. Toute conversion U→P
   du solveur y passe — il ne peut plus exister deux variantes du contrat.
2. **Étape transactionnelle**. `step()` photographie `(U, P)` en entrée et
   **restaure ce couple exact** en cas d'abandon. Le rollback plutôt qu'un état
   à moitié avancé, pour trois raisons : un état partiellement mis à jour avec
   `t_` inchangé ne correspond à aucun temps physique ; le rollback rend
   possible la réponse standard (réessayer avec un `dt` plus petit) ; c'est la
   sémantique même d'« Abort » — le pas a eu lieu, ou pas.
3. **`StepResult` retourné** (`ok`, `failure`, `failedCell`, `failedStage`) :
   l'appelant décide sans inspecter l'état interne.
4. **`initialize()` remet à neuf** `t_`, `ok_` et les compteurs.
5. **Conversion complète avant tout flux** dans `computeRHS()` : sous `Abort`,
   l'échec interrompt avant qu'un seul flux ne soit construit.

*Discriminance des nouveaux tests — mesurée, pas postulée.* L'ancien
comportement a été **réintroduit temporairement** et la suite relancée :
- `D8c`, `D8g` (avance du temps) → **FAIL**, comme attendu.
- `D8d` (« état restauré ») → **passait quand même**. Il ne testait rien : un
  état conservé inadmissible injecté avant le pas est rejeté dès l'étage 1,
  donc **avant** toute mutation de `cons_` ; « l'état est intact » y est vrai
  par accident. Le test a été renommé pour dire ce qu'il couvre réellement
  (échec précoce) et **ne plus prétendre** tester le rollback.
- D'où **`D8h`**, qui injecte une **faute** (et non un état) à l'**étage 2**,
  seul endroit où le rollback a un effet observable — l'étage 1 ayant déjà
  écrit dans toutes les cellules physiques. Cet état est inatteignable par
  injection d'état, puisque l'étage 1 le rejetterait : d'où une couture de
  test explicite `injectRecoveryFaultForTest(stage, cell)`, passant par le
  **même** chemin de politique qu'un échec réel. `D8h` inclut un
  contre-contrôle (`D8h0`) prouvant qu'un pas sain modifie bien l'état, sans
  quoi « état identique » serait trivialement vrai.
  Mesures : ancien code `max|dU| = 7.889e-04`, `max|dP| = 7.850e-04` → **FAIL** ;
  code courant `max|dU| = max|dP| = 0.000e+00` (égalité **bit à bit**).

*Résultat des chemins d'échec forcés* : `Abort` → pas signalé en échec, cause
`E ≤ |S|`, cellule et étage rapportés, `t` inchangé, **0** resynchronisation
non conservative, `advanceTo` renvoie **0 pas**. `FallbackToPrevious` → le pas
se poursuit, `recoveryFailures = 3` et `conservativeResyncs = 2` **comptés**,
jamais silencieux.

---

### Passe de durcissement pré-S4 (après red-team Fable 5 sur `baf73d8`)

**1. `KerrSchild::christoffel()` — échec silencieux (BLOCKER pré-S4).**
La fonction remplissait Γ de zéros et retournait `void` : l'appelant ne pouvait
pas distinguer « espace plat » d'« inversion impossible ». Inoffensif en S1 (Γ
n'y sert qu'à des tests), **dangereux en S4** où Γ alimentera les termes source
GRHD — Γ = 0 y produirait une évolution plausible et fausse, sans symptôme.
Signature devenue `[[nodiscard]] bool`, les 5 call sites audités et corrigés.
Dans les deux intégrateurs géodésiques, un échec **interrompt** l'intégration :
poursuivre avec Γ = 0 donnerait une droite d'espace plat, donc des invariants
parfaitement conservés — un test qui passerait pour la mauvaise raison.
Tests H1a–H1e : point valide inchangé ; singularité annulaire (r=0, θ=π/2),
r = NaN et r = ∞ → **échec signalé** ; Γ remis à zéro ; chemin d'échec prouvé
atteignable.

**2. Sémantique des diagnostics — deux significations, jamais mélangées.**
`step()` restaurait U et P mais pas `FloorCounters`. Décision : les compteurs
décrivent l'**évolution acceptée**, donc ils font partie de la transaction et
sont restaurés avec l'état — c'est la seule sémantique qui rende vérifiable une
assertion du type « 0 floor sur ce problème ». L'information n'est pas perdue :
elle part dans `rejectedTelemetry()`, **jamais annulée**, qui répond à « pourquoi
ce pas a-t-il échoué ? ». Les deux ensembles sont disjoints par construction.
Test D11 (faute à l'étage 2 **après** un floor réel à l'étage 1) — avec un
contre-contrôle prouvant que l'injection produit bien ce floor.
*Première version du test défectueuse* : après un pas sain, toutes les densités
étaient déjà plafonnées, donc aucun floor ne se déclenchait plus au pas rejeté ;
le contrôle vérifiait le mauvais pas. Corrigé par injection explicite d'une
cellule de faible densité. Discriminance mesurée : sans restauration des
compteurs, **D8e2 et D11e échouent**.

**3. Domaine de l'oracle de Riemann — deux défauts, dont un non signalé.**

*(a) Formation de vide (signalé).* Critère exact dérivé de l'invariant de Riemann
déjà utilisé par la branche détente, donc cohérent par construction :
`artanh(v_R) − artanh(v_L) ≥ g(c_L) + g(c_R)`, avec
`g(c) = (2/√(Γ−1))·artanh(c/√(Γ−1))`. **Contrôle indépendant** : quand `c → 0`,
`g(c) → 2c/(Γ−1)` et le critère redonne `v_R − v_L ≥ 2(c_L+c_R)/(Γ−1)`, la
condition classique de Toro §4.6 — vérifié numériquement (I1, écart 8.3e-07).
Avant durcissement l'oracle renvoyait `ok=true` avec un **résidu ~1e-15** et un
`p*` supérieur de deux ordres aux pressions initiales pour deux états qui
s'**éloignent**. Désormais `ok=false`, `VacuumFormed`. Le seuil est net et
mesuré : `p*` décroît continûment jusqu'à **1.58e-12** à 0,99·v_crit.
Le vide est **détecté et rejeté, pas résolu** — un solveur vacuum complet reste
à décider (proposition ci-dessous).

*(b) Flux de masse non signé — défaut manqué par la red-team.* `shockBranch`
calculait `j = √[(p₂−p₁)/(h₁/ρ₁ − h₂/ρ₂)]`, donc le **module** du flux de masse
propre, et l'employait tel quel dans la relation de saut du moment. Le signe de
la famille n'entrait jamais : la formule de l'onde **droite** était appliquée aux
deux. Conséquence : **tout problème à deux chocs était faux**, avec l'apparence
de la justesse. Oracle de détection libre de convention : une collision frontale
symétrique impose `v* = 0` exactement — l'oracle renvoyait **`v* ≈ +0,60`** avec
un résidu 1e-16. Invisible jusqu'ici parce que MM1/MM2 et Sod ont une onde
gauche qui est une **détente** : la branche de choc gauche n'était jamais
exercée. Correctif : `js = sign·j`. Après correction, les quatre collisions
symétriques donnent `v* = +0.000e+00` **exactement**, la branche de choc est
symétrique **au bit près** (J3 : 0.000e+00), et MM1/MM2 sont **inchangés**.
Effet secondaire : un **faux négatif** disparaît aussi (double détente non
vacuum `L=(1,1,−0.5)`, `R=(1,1,+0.5)`, que l'oracle refusait de résoudre).
Ajout d'un garde-fou d'encadrement : une borne où l'évaluation a **échoué** ne
constitue plus un changement de signe (le sentinelle 1e300 fabriquait un faux
encadrement).

**4. Convergence sur un mode ACOUSTIQUE.** Le test lisse existant transporte un
mode **contact** (p et v uniformes) : il ne sollicite ni la pression ni le
couplage acoustique. Ajout d'une onde sonore relativiste de faible amplitude sur
fond au repos, avec solution linéarisée dérivée sur place. **Indépendance** :
`c_s = √(Γp₀/(ρ₀h₀))` est écrit dans le test, `characteristicSpeeds()` n'est
jamais l'oracle de sa propre vitesse (leur accord est rapporté séparément comme
simple diagnostic : écart **0.00e+00**). Choix d'amplitude **justifié, pas
empirique** : l'erreur de linéarisation croît comme `A²·k·c_s·t` (raidissement),
celle de discrétisation comme `A/N²` ; leur rapport vaut `~A·N²`, d'où `A = 1e-6`
pour `N ≤ 256` — le régime asymptotique est bien celui de la discrétisation.
Contre-contrôle K1 : l'erreur contre un profil **immobile** est 7000× plus
grande, donc l'onde s'est réellement propagée à `c_s`.
Ordres mesurés : **1.909 / 2.024 / 2.051**.

**5. Garde-fous instrumentés.** `characteristicSpeeds()` compte désormais ses
quatre clamps (`cs2Clamped`, `discNegative`, `denomDegenerate`, `lambdaClamped`).
Ils restent en place comme protection de release, mais on peut maintenant
**démontrer** — et non affirmer — qu'ils n'agissent jamais en validation :
**0 / 0 / 0 / 0** sur toute la suite S3, et 0 pour le clamp de détente de
l'oracle.

**6. Domaine des paramètres de Kerr.** `horizonOuter/Inner` appliquaient
`d > 0 ? d : 0`, transformant silencieusement une **singularité nue** (|a| > M)
en cas extrémal — c'est-à-dire renvoyant un horizon qui n'existe pas. Domaine
explicite : `M > 0` et `|a| ≤ M`. Le cas **extrémal |a| = M reste supporté**
(`r+ = r- = M` exactement, vérifié). Forme à préférer : `horizons(rPlus, rMinus)`
qui renvoie un statut ; les formes commodes renvoient **NaN** hors domaine —
un sentinel qui se propage, plutôt qu'une valeur plausible. Vérification
analytique `r+ + r- = 2M` et `r+·r- = a²`.

**7. `initialize()` remet aussi à neuf** `rejected_`, `faultStage_`,
`faultCell_`, `curStage_` : « simulation neuve » est littéralement vrai.

*Non-régression* : S0/S1 24, consolidation S1 12, S2 20 (145 036 cas), S3 91 —
**147 assertions, 0 échec**. Ray tracer 640×360 : dérive de Carter
**1.95819e-07**, identique au bit près à `baf73d8`.

*Décision en attente — solveur de vide.* Implémenter la solution vacuum est
faisable et bien sourcé (détente gauche jusqu'à p=0, région de vide, détente
droite ; pas de discontinuité de contact) mais ce n'est pas une simple
extension : l'échantillonnage change de structure. **Non implémenté
délibérément** — à décider avant S4 selon que les tests GRHD en auront besoin.

---

*Faiblesses assumées et documentées* :
- HLLE est **diffusif sur les discontinuités de contact** (pas d'onde
  intermédiaire) — visible sur les tubes à choc, choix délibéré de baseline.
  HLLC s'ajoutera sans toucher au reste (interface prévue).
- MM3 (avec vitesse initiale) a des L1 nettement plus élevées : le contact y
  est mal résolu par HLLE, et la solution comporte une structure fine que
  800 cellules ne capturent pas.
- Le writer HDF5 est **1D et minimal** ; champs absents documentés comme tels
  (`B1..B3`, métrique/FMKS/spin), attribut `bhsim_stage="S3-SRHD-flat"` pour
  qu'un lecteur ne le confonde jamais avec un snapshot GRMHD.
- Un garde-fou de positivité existe dans la RECONSTRUCTION (retour local au
  1er ordre si l'extrapolation rend ρ ou u négatif) — c'est une décision de
  la brique reconstruction, distincte des floors physiques, et il ne s'est
  déclenché sur aucun test.

**S3 — Solveur SRHD en espace plat + tubes à choc — spécification**
Reconstruction PLM (minmod/MC), solveur de Riemann HLL, intégrateur RK2/RK3
SSP. Hydro pur, métrique plate.
*Tests* : problèmes de Riemann relativistes de **Martí & Müller 1994**
(solution analytique exacte — PAS Komissarov, qui est magnétisé).
⚠️ *Point d'architecture* : écrire le solveur **agnostique de la métrique**
dès ici (l'espace plat = un choix de métrique parmi d'autres). Sinon les
tests SRMHD de S5 exigeront un second chemin de code.
⚠️ *Planchers* : des planchers de positivité minimaux (ρ, p > 0) apparaîtront
naturellement dès ce stade dans les raréfactions fortes. C'est normal et
inévitable — S6 reste la brique *systématique*, pas le premier plancher.

**S4 — DEUX CRITÈRES HYDRO VALIDÉS SUR CPU (2026-11-24) — GRHD en Kerr-Schild, sans champ B**

- **Bondi–Michel validé en symétrie sphérique** sur Schwarzschild en
  Kerr–Schild entrant. La cible CTest fait évoluer l'accrétion transsonique
  à travers l'horizon jusqu'à `t = 500 M`, soit 4,39 temps de traversée
  du fluide. À 512 cellules, erreurs L1 relatives de `ρ, p, u^r` de
  `1,54e-5 / 2,62e-5 / 4,26e-6` et erreur maximale du débit de `4,20e-4`
  sur toutes les cellules. Les cinq mesures convergent aux ordres 1,86 à
  1,98 sur 128 → 256 → 512 cellules. Supprimer une contribution à la
  source du moment porte l'erreur de débit à 5,79 % à 256 cellules.
  [Conventions, résultats et commandes](S4_BONDI_MICHEL.md)
- **Tore de Fishbone–Moncrief validé en axisymétrie** autour de Kerr à
  `a/M = 0,9375`. Les erreurs de densité et de pression diminuent au cœur et
  près de la surface sur trois grilles. À 120×72, après une orbite, la dérive
  de densité vaut 0,36 % au cœur et 0,99 % dans la couche de surface. À
  80×48, elle atteint respectivement 1,27 % et 2,68 % après quatre orbites.
  Une réduction de 10 % du terme centrifuge radial porte l’erreur de densité
  au cœur à 68 % en une orbite. Les mesures couvrent un tore entouré d’une
  atmosphère numérique dans un domaine extérieur aux axes et à l’horizon.
  Les corrections thermiques touchent la couche diluée. L’export HDF5
  d’états courbes reste ouvert.
  [Protocole, planchers, figure et commandes CPU](S4_FISHBONE_MONCRIEF.md)

**S5 — Ajout complet du magnétisme (SRMHD → GRMHD)**
Quatre sous-briques distinctes :
1. Variables GRMHD (ajout de `B^i` aux primitives, du terme de Maxwell au
   tenseur énergie-impulsion).
2. **Inversion magnétisée** `U→P` — la brique difficile (Noble et al. 2006).
   *Test* : aller-retour à **forte magnétisation** ET facteur de Lorentz
   élevé (c'est ici que ce test a sa place, pas en S2).
3. Équation d'induction + **transport contraint** FLUX-CT (Tóth 2000).
   *Test* : `∇·B` reste au niveau de la précision machine sur des milliers
   de pas. Invariant non négociable, monitoré en permanence.
4. *Tests d'ensemble* : suite de tubes à choc **SRMHD de Komissarov** (en
   espace plat — gratuit si S3 est bien métrique-agnostique).

**État vérifié sur CPU le 24 novembre 2026.** Les quatre sous-briques passent.
La table indépendante de 900 états atteint σ=4,9×10⁷ à W≈70. L'erreur maximale
des primitives vaut 1,97e−7. Couper FLUX-CT porte la divergence discrète de
2,00e−14 à 6,27e−2 en 2 048 pas. La translation oblique converge aux ordres
2,23 et 2,13. Les tubes utilisent les états corrigés de Komissarov et plusieurs
plateaux publiés. L'onde composée garde une validation par auto-convergence.
L'équilibre magnétisé de Schwarzschild évolue sur trois grilles et la projection
tensorielle en Kerr est testée de part et d'autre de l'horizon.
[Oracles, seuils, limites et commandes](S5_S7_VALIDATION.md)

**S6 — Planchers, plafonds, conditions aux limites (traitement systématique)**
Planchers de densité/énergie interne, plafond de magnétisation σ et de
facteur de Lorentz ; sorties libres en r, axe polaire, périodicité en φ.
Ce n'est pas de la physique mais c'est **indispensable** : sans ça, NaN
garantis dans la région du jet/funnel. Tous les codes du domaine en ont.
*Diagnostic* : compteurs d'activation des planchers — un plancher qui se
déclenche massivement signale un problème physique en amont.

**État vérifié sur CPU.** Les quatre limites sont exercées, avec compteurs et
bilan des corrections. Le domaine axisymétrique couvre les axes et l'excision.
Le raccord périodique en φ passe séparément un transport sur anneau de Kerr
pendant 1,25 tour. L'erreur L1 de densité passe de 7,29e−3 à 2,15e−3 puis
6,09e−4 sur 48, 96 et 192 cellules. Le domaine global 3D avec CT et
traversée des pôles par des modes non axisymétriques reste ouvert.
[Tests de frontières et de récupération](S5_S7_VALIDATION.md)

**S7 — Tore magnétisé + MRI, puis validation communautaire**
Tore de Fishbone-Moncrief + boucle poloïdale faible → turbulence MRI.
*Tests* :
- **Taux de croissance linéaire de la MRI vs prédiction analytique**
  (quantitatif, pas visuel).
- Puis métriques de **Porth et al. 2019** (comparaison de 9 codes :
  Athena++, BHAC, iharm3D, KORAL, H-AMR…) : taux d'accrétion, flux
  magnétique à l'horizon, séries temporelles. Standard de validation le plus
  élevé accessible.

**S7 en cours.** Le tore de Kerr à boucle poloïdale évolue sur CPU jusqu'à
T/8 à 48×32, 96×64 et 192×128. À 96×64, l'apport thermique vaut
8,83e−7 M₀c². Les interventions se répartissent entre la surface et
l'atmosphère. Le cœur compte zéro intervention locale. Doubler l'énergie de
chaque réparation modifie néanmoins sa densité de 2,90e−5 en norme relative.
À une demi-orbite sur cette grille, le cœur garde zéro dépôt thermique
direct, son champ diffère de 1,42 % entre les deux politiques et la densité
atmosphérique de 21,8 %.
Le Qθ médian atteint 1,68 sur la grille la plus fine. Le taux MRI mesuré dans
une colonne locale périodique atteint 0,74925 Ω pour 0,75 Ω analytique.

**Critère A mesuré sur le tore, quatre grilles au 28 novembre 2026 : le seuil
pré-déclaré est tenu à nt=424, mais la cible rend toujours `fail` sur la bande
externe.** La boucle β≈100 subit son champ, donc sa longueur d'onde, donc son
coût. `grmhd_s7_mri_torus` choisit les deux : champ vertical en bande radiale
construit par potentiel, normalisé pour que K/Ω = k v_A/Ω soit constant sur la
bande, et graine égale au vecteur propre exact du mode canal local. Cette
dérivation du vecteur propre rend s = 0,75 Ω et δv_φ/δv_r = 1 exactement dans
les paramètres de la colonne locale déjà validée, et les quatre composantes
réellement écrites sur le maillage reproduisent le vecteur propre à 4e−8 sur
les vitesses et 1,3e−3 sur les champs.

Deux choix de méthode se sont imposés. Ajouter un champ vertical à un
équilibre de Fishbone-Moncrief laisse un gradient de pression magnétique en
1/β : le tore répond à δv ≈ 8e−4, soit 250 fois la graine utilisable, et ce
n'est pas une exponentielle. La mesure passe donc par des **runs appariés**,
un jumeau sans graine évolué avec les mêmes pas de temps, dont on soustrait
l'état cellule par cellule. Et comme Ω varie de 12 % sur deux unités de masse
en rayon, l'ajustement est fait **anneau par anneau** : une bande large mélange
des taux différents et sa pente tardive dérive vers l'anneau le plus rapide.

| Bande | 19,5 / 16,1 / 13,6 cell. par λ | 39,0 / 32,1 / 27,3 | 58,5 / 48,2 / 40,9 | 78,0 / 64,2 / 54,6 |
|---|---:|---:|---:|---:|
| r = 13 à 15 | 0,8325 | 1,0376 | 1,0525 | **1,0594** |
| r = 16 à 18 | non mesurable | 0,7022 | 0,8473 | **0,8919** |
| r = 19 à 21 | aucune croissance | non mesurable | 0,2748 | **0,3984** |

Rapport médian s_mesuré/s_prédit, grilles 64×106 à 64×424, 300 M d'évolution.
Le seuil avait été fixé avant mesure à 0,15 sur la bande médiane à la grille la
plus fine. À nt=318 elle rendait 0,1527, soit 0,003 de trop ; **à nt=424 elle
rend 0,1081 et le seuil est tenu**, sans que le seuil ni la bande n'aient été
touchés, et sur une quatrième grille déjà nommée au commit `ed9239c` avant
d'être calculée. **La cible rend néanmoins `fail`**, sur une garde distincte et
elle aussi pré-déclarée : le résidu logarithmique maximal de chaque bande doit
rester sous 0,25, et la bande externe donne 0,4166. S7 n'est pas déclaré
validé, et l'obstacle a changé de nature.

La bande interne donne 5,9 % d'écart à la relation de dispersion locale
évaluée sur la loi de rotation du tore, résidus 0,033 à 0,082. Elle n'est plus
annoncée comme convergée : elle dérive encore de +0,7 % au dernier
raffinement. La médiane est 10,8 % **sous** la prédiction quand l'interne est
5,9 % **au-dessus** : le budget d'erreur annoncé, v_φ² et 1/kH, borne les deux
en module mais ne prédit aucun signe.

La résolution verticale n'est pas la seule variable de contrôle : à nt=424 la
bande externe dispose de 54,6 cellules par longueur d'onde, plus que la bande
interne à nt=212 où elle rendait déjà 1,0376, et elle reste à 0,398. La
seconde variable est le temps écoulé en Ω⁻¹, qui vaut 5,4 à l'intérieur et 2,9
à l'extérieur. Les deux runs qui devaient le prouver directement échouent
sur le même bord radial interne, placé hors horizon à r = 10 : `--time 600`
**avorte à t = 572,9 M**, et `--time 540` termine mais quitte le régime
linéaire, avec 266 660 planchers au cœur contre zéro à 300 M. Le montage par
défaut tient 300 M et se dégrade entre 300 et 460 M ; toute mesure plus
longue exige `--rin 1.2`, avec nr=172 pour ne pas dégrader dr au passage.

Contre-tests : au-delà de la coupure √(2q)Ω, à K/Ω = 2,4, le gain maximal vaut
**exactement 1,000** dans les trois bandes ; à champ nul, 1,005 ; et diviser la
graine par dix change le taux de 7e−4 Ω pour un seuil de 0,02 Ω. Bilans fermés,
sur les quatre grilles, à 2,6e−15 au plus sur la masse et 1,4e−16 au plus sur
l'énergie, zéro plancher au cœur, zéro plancher de densité et zéro plafond de
Lorentz ou de magnétisation. Le compteur `density` de `MHDLimits.cpp` est un
plancher à 1e−9, pas un plafond.

Restent ouverts : la bande médiane au-delà de 64 cellules par longueur d'onde,
la bande externe au-delà de 3 Ω⁻¹ et la garde de résidu qu'elle fait échouer,
la relation de dispersion relativiste complète dans le repère comobile, les
diagnostics à l'horizon et les séries de Porth, l'export HDF5 des états
courbes, et le 3D sans lequel la turbulence entretenue est interdite par
Cowling.
[Masques, budgets régionaux, sensibilité, résolution et critère A](S5_S7_VALIDATION.md)

### ⚠️ 2D d'abord, mais 3D obligatoire à terme

Développer et valider en **2D axisymétrique** (bien moins cher, la plupart
des tests fonctionnent). Mais limite physique fondamentale : le **théorème
anti-dynamo de Cowling** interdit d'entretenir une turbulence MRI en
axisymétrie — elle décroît nécessairement. Le 2D sert au développement et à
la validation ; une turbulence entretenue exige le 3D. À ne pas confondre
avec un bug le jour où la turbulence 2D s'éteindra : c'est attendu.

### Quand des snapshots deviennent exploitables par blackholesim ?

- **Après S4** : snapshots hydro GR (densité, vitesse) **sans champ B** —
  déjà utilisables par le chemin thermique/Planck actuel du rendu.
- **Après S5–S7** : snapshots magnétisés → synchrotron et polarisation
  réels.

Écrire le format HDF5 dès S0 permet aussi de brancher blackholesim très tôt
sur des données intermédiaires, ne serait-ce que pour vérifier visuellement
la cohérence.

---

## Protocole anti-« ça tourne mais la physique est fausse »

Le vrai risque n'est pas le crash — c'est un code qui produit une image
plausible et fausse. Règles :

1. **Aucune brique n'avance sans passer son test.** Pas de « on verra plus
   tard », c'est ainsi qu'on accumule des bugs qui se compensent.
2. **Solutions analytiques partout où elles existent** : Bondi/Michel, taux
   de croissance MRI, tubes à choc. Ce sont des vérités indépendantes du
   code, pas des auto-confirmations.
3. **Invariants surveillés en permanence à l'exécution** — exactement comme
   la vérification de la constante de Carter déjà présente dans le ray
   tracer (bon précédent maison) : conservation masse/énergie/moment
   cinétique, `∇·B`, compteurs d'activation des planchers (un plancher qui
   se déclenche massivement signale un problème physique en amont).
4. **Tests de convergence** : en raffinant la grille, l'erreur doit décroître
   à l'ordre attendu. Un bug passe souvent inaperçu à une seule résolution.
5. **« Ce qui est stationnaire doit rester stationnaire »** — le détecteur de
   bug le plus sensible du lot.
6. **Comparaison à des résultats publiés** sur le même problème (Porth 2019).
7. **Ne jamais accepter la plausibilité visuelle comme validation.** « Ça
   ressemble à un trou noir » ne prouve rien. Cette session a déjà produit
   deux bugs physiques réels (double comptage du beaming g⁴, calibration de
   luminance CUDA) qui donnaient des images parfaitement plausibles.

---

## Ampleur réelle du chantier (honnêteté)

iharm3D fait ~10 000 lignes de C ; un solveur GRMHD 2D minimal mais correct
représente plusieurs milliers de lignes **plus** l'essentiel du temps en
validation. Compter en **mois** de travail à temps partiel, pas en semaines.
La difficulté n'est pas d'écrire les équations — c'est d'obtenir un schéma
stable (inversion U→P, planchers, CT) et de prouver qu'il est juste.

C'est un objectif assumé (challenge + adaptabilité), pas le chemin le plus
court vers de belles images : les axes 1-4 avec snapshots publics donnent un
bien meilleur rapport résultat/effort à court terme. Les deux pistes
avancent en parallèle, précisément pour cette raison.

---

## Références vérifiées

- Porth et al. 2019, *EHT GRMHD Code Comparison Project* — https://arxiv.org/abs/1904.04923
- Noble et al. 2006 (inversion U→P) — référence standard du domaine
- Tóth 2000 (constrained transport / FLUX-CT)
- Komissarov (suite de tubes à choc SRMHD)
- Athena++ — https://arxiv.org/pdf/2005.06651 (BSD-3)
- KHARMA — https://github.com/AFD-Illinois/kharma (BSD-3)
- iharm3D — https://github.com/AFD-Illinois/iharm3d
- BHAC — https://bhac.science (GPL v3)
- Pandya et al. 2016 (synchrotron) — https://arxiv.org/abs/1602.08749
- ipole — https://github.com/AFD-Illinois/ipole (BSD-3)
- Comparaison codes polarisés EHT — https://arxiv.org/html/2303.12004
