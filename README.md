# Flot de Ricci sur link streams — pistes A et B

Projet de recherche M1/M2 2026-2027, L3i (référent : Martin Waffo Kemgne) :
*Détection de communautés dans les réseaux dynamiques*.

Deux façons d'utiliser la courbure d'Ollivier-Ricci pour trouver des communautés
dans un link stream, c'est-à-dire des groupes de personnes sur des intervalles de
temps :

* **piste A** : le link stream est représenté par un graphe événementiel (graphe
  espace-temps) dont les sommets sont des états temporels (personne, instant),
  reliés par les contacts et par la continuité d'une personne dans le temps ; on
  y applique la courbure de Ricci classique, le flot et une coupe. Dans les
  expériences, les instants sont regroupés en tranches (représentation « cases »),
  mais un état n'existe que là où la personne est active : ce n'est pas un graphe
  agrégé ;
* **piste B** : mêmes nœuds, mêmes arêtes, même flot, mais une géométrie
  espace-temps. La longueur d'une arête mélange distance dans le réseau et écart
  de temps, D = ω ln(1 + d_S/σ) + (1 − ω) ln(1 + |Δt|/τ), et l'entourage d'un nœud
  (u, t) est tourné vers son avenir proche : les contacts de u dans [t, t + τ_h],
  pondérés par e^(−D).

**Choix du seuil de coupe.** Dans tous les résultats actuels, le seuil des pistes
A et B est celui qui maximise la modularité de Newman du graphe événementiel
(règle de Ni et al. 2019). Une version où le seuil maximise la modularité
longitudinale (Brabant et al. 2025), commune à toutes les méthodes, est en cours
(`experiences/modularite_commune.py`).

**Deux paramètres notés ω.** Le ω de la piste B pondère espace et temps dans la
distance D (0 < ω < 1). Le ω de LAGO et de la modularité longitudinale est un
lissage dans le temps, compté en pas de temps. Ce sont deux paramètres sans
rapport.

Le dépôt repart de :

* le **générateur Overlapping Mosaic** de Martin Waffo Kemgne, embarqué tel quel
  dans `external/OverlappingMosaicBenchmark/` (voir `external/LISEZMOI.md`) ;
* son implémentation de **LSFALO** (`external/lsfalo/`) et le code officiel de
  **LSCPM** (Baudin et al., TIME 2023, `external/lscpm/`) ;
* le **prototype de la piste A** du dépôt
  [Link_Stream_Community](https://github.com/Joumanabrm/Link_Stream_Community),
  repris, adapté au passage à l'échelle et complété.

## Installation et reproduction

```bash
pip install -r requirements.txt
python -m pytest -q tests/        # 50 tests
python reproduire.py --rapide     # tests + exemples jouets + 1 instance Mosaic (~3 min)
python reproduire.py              # campagne piste A complète : 3 scénarios x 5 graines + ablation
```

Toutes les expériences écrivent par défaut dans `sorties/`, **ignoré par git**,
pour que les essais n'écrasent jamais les résultats publiés (`resultats/`,
`figures/`). Les scripts de la piste B écrivent chaque ligne dès qu'elle est
calculée : un calcul interrompu reprend là où il s'était arrêté.

### Données externes

* **SocioPatterns** (lycées HSD11, HSD12, HSD13 ; lieux de travail InVS13, InVS15) :
  fichiers bruts dans `donnees/sociopatterns/` (liens de téléchargement dans
  `docs/resultats.md`). Ils sont identiques à ceux fournis par Martin.
* **Instances Mosaic de l'article** (fournies par Martin, zip `datasets.zip`, non
  versionné) : 90 instances, ϕ = 0,1 à 0,9, 10 runs chacun. Les scripts prennent
  le chemin du dossier `MOSAIC` en argument (`--donnees`).
* **LAGO** (Brabant et al. 2025) : `pip install dcd-lago`, seulement pour
  `experiences/lago_comparaison.py`.

### Expériences

| script | contenu |
|---|---|
| `experiences/mosaic_piste_a.py` | piste A et baselines sur nos instances Mosaic (+ ablation) |
| `experiences/piste_b_mosaic.py` | pistes A et B sur nos instances, diagnostic, ablation |
| `experiences/piste_b_complement.py` | graines supplémentaires, LSFALO et LSCPM, ablation sur 5 graines |
| `experiences/mosaic_martin.py` | grille de l'article : pistes A et B, Louvain, LSCPM de Martin |
| `experiences/piste_b_variantes.py` | variantes de la piste B (normalisation, coupe directe, flot réduit) |
| `experiences/piste_b_indicateur.py` | indicateur de bruit pour le choix automatique coupe directe / flot |
| `experiences/piste_b_auto_reels.py` | choix automatique testé sur les données réelles |
| `experiences/sociopatterns_reels.py` | toutes les méthodes sur les 5 jeux SocioPatterns |
| `experiences/lago_comparaison.py` | LAGO sur tous les bancs |
| `experiences/hsd11.py` | HSD11 à partir des fichiers préparés par Martin |

Exemple pour la grille de l'article :
`python experiences/mosaic_martin.py --donnees <dossier MOSAIC> --runs 1 2 3`.

### Utilisation directe

```python
from ricci_ls.mosaic import generer_mosaic
from ricci_ls.pipeline import piste_a
from ricci_ls.piste_b import piste_b
from ricci_ls.metriques import evaluer

L, verite, M, infos = generer_mosaic(seed=0, nodes=60, t_end=60.0)
LD = L.delta_transformation(1.0)

ra = piste_a(L, representation="cases", resolution=3.0, lam=1/3, p=2, iterations=15)
rb = piste_b(L, representation="cases", resolution=3.0, omega=0.5, k=5.0)
print(evaluer(ra["communautes"], verite, LD))
print(evaluer(rb["communautes"], verite, LD))

# variantes de la piste B (la base ci-dessus reste la méthode par défaut)
piste_b(L, representation="cases", resolution=3.0, coupe="courbure")  # coupe directe, sans flot
piste_b(L, representation="cases", resolution=3.0, coupe="auto")      # choix automatique (réglé sur Mosaic)
```

Passage entre les deux formes de link stream : `L.delta_transformation(delta)`
(instantané vers durées fixes, définition 1.c de l'article de Martin) et
`L.echantillonner(pas)` (durées vers instantané, une longue durée devient
plusieurs contacts).

## Organisation

```
external/OverlappingMosaicBenchmark/   générateur de M. Waffo Kemgne (non modifié)
external/lsfalo/                       LSFALO de M. Waffo Kemgne (non modifié)
external/lscpm/                        LSCPM, code officiel (licence MIT, non modifié)
src/ricci_ls/
  linkstream.py          link stream instantané / intervalle, Δ-transformation, échantillonnage
  communaute.py          communauté temporelle {(u, I_u)}
  graphe_evenementiel.py graphe espace-temps : états (u,t), interaction + persistance ; 3 représentations
  courbure.py            Ollivier-Ricci (Dijkstra local exact + transport optimal)
  flot.py                flot de Ricci, normalisation, historique par itération r
  chirurgie.py           3 règles de seuil, reconstruction en intervalles I_u
  pipeline.py            piste_a(L, ...) : méthode complète
  piste_b.py             piste_b(L, ...) : distance espace-temps, mesures sur l'horizon, flot, variantes
  baselines.py           graphe agrégé, snapshots, Louvain sur le graphe espace-temps
  lsfalo.py              adaptateur LSFALO (cliques temporelles maximales + appel de son code)
  lscpm.py               adaptateur LSCPM (k = 3 à 7, k choisi par la modularité)
  metriques.py           F1 1-1, ARI/NMI + F̃1_LS, NMI_LS, Q_LS^CM (article, validées sur ses figures)
  mosaic.py              adaptateur Mosaic -> LinkStream + vérité terrain
  mosaic_martin.py       lecture des instances Mosaic de l'article fournies par Martin
  sociopatterns.py       SocioPatterns : fichiers bruts -> link stream + repère (classe ou service x jour)
  figures.py             courbures, poids, chirurgie, communautés dans V x T
experiences/             voir le tableau ci-dessus
tests/                   50 tests (pytest)
docs/piste_a.md          note de formalisation de la piste A
docs/resultats.md        tous les résultats, diagnostics et limites
reproduire.py            reproduction de la campagne piste A
```

### Note sur « Louvain »

Louvain classique ne s'applique pas à un link stream. La méthode notée « Louvain »
dans les tableaux est une **référence construite dans ce projet** : Louvain
(networkx, Blondel et al. 2008) appliqué au graphe espace-temps de la piste A.
Elle utilise exactement le même graphe que la piste A et sert à mesurer ce
qu'apporte la courbure. L'adaptation publiée de Louvain aux link streams est LAGO,
comparée elle aussi.

## Ce qui a changé par rapport à Link_Stream_Community

| point | avant | maintenant | pourquoi |
|---|---|---|---|
| distances pour la courbure | toutes les paires (`all_pairs_dijkstra`) | Dijkstra local borné, résultat identique (testé) | mémoire et temps en O(n²) impossibles sur Mosaic |
| états du nœud | `degre(u, t)` testé pour chaque instant | recherche dichotomique sur les liens de u | construction quadratique en |E| |
| représentation | instants uniquement | `instants`, `segments` (changements de voisinage), `cases` (résolution δ) | à temps continus, chaque interaction Mosaic donnait deux états isolés, sans triangle |
| mesure locale | p = 0 | p réglable (p = 2 par défaut sur Mosaic) | gain net mesuré, choix de GraphRicciCurvature |
| règle de seuil | 3σ ; modularité sur tous les poids (quadratique) | modularité sur 60 quantiles (défaut), 3σ, quantile | la règle 3σ ne coupe presque rien sur Mosaic |
| communautés trop petites | ≥ 2 états | ≥ 2 nœuds distincts | un « groupe » d'une seule personne n'est pas une communauté |
| métriques | F1 1-1, ARI/NMI (partition) | + F̃1_LS, NMI_LS, Q_LS^CM de l'article | vérité terrain chevauchante, comparaison avec LSFALO/LSCPM |
| baselines | agrégé, snapshots | + Louvain sur le même graphe événementiel | contrôle direct : le flot de Ricci apporte-t-il quelque chose ? |
| transport optimal | `linprog` dense | `linprog` creux, POT si installé, reprise si HiGHS échoue | rapidité et robustesse |
| calcul de la courbure | séquentiel | en parallèle (`--processus`), masses négligeables élaguées | HSD11 : 18 s par itération au lieu de plusieurs minutes |

Les 28 tests d'origine ont été repris avec les mêmes exemples et les mêmes
attentes, et ils passent. S'y ajoutent des tests d'équivalence de la courbure, de
réduction au cas statique, de l'adaptateur Mosaic et des métriques de l'article.

## Résultats (résumé ; détail et analyse dans `docs/resultats.md`)

Les métriques F̃1_LS et NMI_LS ont été validées : recalculées sur les communautés
LSCPM fournies par Martin, elles retombent sur les médianes publiées dans son
article.

F̃1_LS moyen :

| banc | piste A | piste B | Louvain | LAGO (ω réglé) | LSCPM | tout en un* |
|---|---|---|---|---|---|---|
| instances de l'article (90) | 0,15 | 0,38 | 0,18 | **0,62** | 0,19 | 0,16 |
| nos instances, partition (5) | 0,52 | 0,41 | 0,51 | **0,55** | 0,06 | 0,25 |
| nos instances, chevauchement (5) | 0,23 | 0,29 | 0,38 | **0,46** | 0,17 | 0,42 |
| données réelles (5 jeux) | 0,16 | 0,15 | **0,28** | 0,26 | 0,02 | – |

Temps de calcul sur HSD11, un calcul à la fois sur le serveur (8 cœurs) :
Louvain 0,6 s, LSCPM 1,2 s, LAGO 69 s, LSFALO 78 s, piste B 145 s, piste A 402 s.
Toutes les expériences se relancent avec `bash tout_relancer.sh` (voir l'en-tête
du script) ; la relance complète redonne les mêmes scores.

\* réponse triviale : tout le monde dans une seule communauté pendant toute la
durée, comme repère. LAGO : ω = 10 sur les instances de l'article et en
partition, 50 avec chevauchement, 3 sur données réelles (avec son réglage par
défaut ω = 2, il n'obtient que 0,19 sur les instances de l'article).

* LAGO (Brabant et al. 2025), une fois son lissage réglé, est la meilleure méthode
  sur les bancs synthétiques, et la seule au-dessus de la réponse triviale avec
  chevauchement.
* Sur le banc de l'article, la piste B est deuxième, avec un score environ double de celui de la piste A,
  de Louvain et de LSCPM : la géométrie espace-temps améliore nettement la piste A. La
  coupe directe sur la courbure de départ donne le même niveau 10 à 15 fois plus
  vite ; le choix automatique entre coupe directe et flot monte à 0,43, mais ne se
  transpose pas aux données réelles.
* Sur données réelles, Louvain sur le graphe espace-temps et LAGO font mieux que
  les deux pistes : le graphe construit pour la piste A est une bonne base, mais
  l'apport de la courbure n'y apparaît pas.

## Limites et pistes

* la coupe produit toujours une partition : une personne ne peut pas être dans
  deux communautés au même moment ;
* la piste B ne généralise pas encore aux données réelles ;
* le flot de la piste B réduit le contraste que la courbure crée au départ ; le
  choix entre coupe directe et flot selon le bruit est prometteur, mais son seuil
  est à recalibrer selon le type de données ;
* NMI_LS est très basse sur la plupart des bancs (une ou deux vraies communautés
  par instance chez Martin, repères éloignés sur données réelles) : F̃1_LS est la
  mesure la plus parlante ici.

