# Flot de Ricci sur link streams — Piste A sur l'Overlapping Mosaic Benchmark

Projet de recherche M1/M2 2026-2027, L3i (référent : Martin Waffo Kemgne) :
*Détection de communautés dans les réseaux dynamiques*.

Ce dépôt repart de deux bases :

* le **générateur Overlapping Mosaic** de Martin Waffo Kemgne, embarqué tel quel
  dans `external/OverlappingMosaicBenchmark/` (voir `external/LISEZMOI.md`) ;
* son implémentation de **LSFALO**, embarquée telle quelle dans `external/lsfalo/`,
  et le code officiel de **LSCPM** (Baudin et al., TIME 2023), dans `external/lscpm/` :
  les deux baselines propres aux link streams du sujet ;
* le **prototype de la piste A** du dépôt
  [Link_Stream_Community](https://github.com/Joumanabrm/Link_Stream_Community) :
  graphe événementiel, courbure d'Ollivier-Ricci, flot, chirurgie, baselines et
  métriques. Le code a été repris, adapté au passage à l'échelle et complété.

Il les relie pour **terminer la piste A** : appliquer la méthode aux link streams
Mosaic, avec vérité terrain chevauchante, et l'évaluer avec les métriques de
l'article (F̃1_LS, NMI_LS, Q_LS^CM).

## Installation et reproduction

```bash
pip install -r requirements.txt
python reproduire.py --rapide   # tests + exemples jouets + 1 instance Mosaic (~3 min)
python reproduire.py            # campagne complète : 3 scénarios x 5 graines + ablation
```

Sorties :
* `--rapide` et tout lancement direct des scripts : `sorties/`, **ignoré par git**,
  pour que les essais n'écrasent jamais les résultats publiés ;
* campagne complète : `resultats/reproduction/` et `figures/reproduction/` ;
* résultats publiés : `resultats/campagne5*/` (campagne 5 graines), `resultats/`
  (campagne 3 graines, ablation), avec les figures correspondantes dans `figures/`.

Pour lancer une campagne à publier, donner les dossiers explicitement :
`python experiences/mosaic_piste_a.py --graines 0 1 2 3 4 --sortie resultats/<nom> --figures figures/<nom>`.

Utilisation directe :

```python
from ricci_ls.mosaic import generer_mosaic
from ricci_ls.pipeline import piste_a
from ricci_ls.metriques import evaluer

L, verite, M, infos = generer_mosaic(seed=0, ot_frac=0.2, on_frac=0.2)
r = piste_a(L, representation="cases", resolution=3.0, lam=1/3, p=2, iterations=15)
print(evaluer(r["communautes"], verite, L.delta_transformation(1.0)))
```

## Organisation

```
external/OverlappingMosaicBenchmark/   générateur de M. Waffo Kemgne (non modifié)
external/lsfalo/                       LSFALO de M. Waffo Kemgne (non modifié)
external/lscpm/                        LSCPM, code officiel (licence MIT, non modifié)
src/ricci_ls/
  linkstream.py          link stream instantané / intervalle, Δ-transformation
  communaute.py          communauté temporelle {(u, I_u)}
  graphe_evenementiel.py Piste A : états (u,t), interaction + persistance ; 3 représentations
  courbure.py            Ollivier-Ricci (Dijkstra local exact + transport optimal)
  flot.py                flot de Ricci, normalisation, historique par itération r
  chirurgie.py           3 règles de seuil, reconstruction en intervalles I_u
  pipeline.py            piste_a(L, ...) : méthode complète
  baselines.py           graphe agrégé, snapshots, Louvain sur graphe événementiel
  lsfalo.py              adaptateur LSFALO (cliques temporelles maximales + appel de son code)
  lscpm.py               adaptateur LSCPM (k = 3 à 7, k choisi par la modularité)
  metriques.py           F1 1-1, ARI/NMI (origine) + F̃1_LS, NMI_LS, Q_LS^CM (article)
  mosaic.py              adaptateur Mosaic -> LinkStream + vérité terrain
  sociopatterns.py       SocioPatterns : fichiers bruts -> link stream + vraie réponse (classe x jour)
  figures.py             courbures, poids, chirurgie, communautés dans V x T
experiences/
  mosaic_piste_a.py      protocole comparatif sur Mosaic (+ ablation)
  hsd11.py               HSD11 à partir des fichiers préparés par Martin (dépôt LSFALO)
  sociopatterns_reels.py les 5 jeux SocioPatterns à partir des fichiers bruts
  exemples_jouets.py     figures sur les petits exemples de donnees/
tests/                   38 tests (pytest)
docs/piste_a.md          note de formalisation (temps t / itération r, voisinage, distance, mesure)
reproduire.py            script unique de reproduction
```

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

| scénario Mosaic (5 graines) | piste A (F̃1_LS / NMI_LS) | meilleure baseline | plafond observable |
|---|---|---|---|
| partition | **0,52 / 0,38** | Louvain événementiel 0,51 / 0,23 | 0,87 / 0,78 |
| chevauchement | 0,23 / 0,06 | Louvain 0,38 / 0,07 ; snapshots 0,29 / 0,12 | 0,98 / 0,92 |
| jitter | 0,18 / 0,04 | Louvain 0,36 / 0,07 ; snapshots 0,28 / 0,11 | 0,98 / 0,94 |

Sur les données réelles SocioPatterns (section 7.3 de l'article), reconstruites
à l'identique de celles de Martin, la piste A obtient F̃1_LS = 0,12 à 0,24 sur les
trois lycées. Elle est derrière Louvain sur le même graphe (0,30 à 0,37) et devant
LSFALO et LSCPM (≤ 0,08). Elle sépare parfaitement les journées mais pas les classes d'une
même journée.

Sans chevauchement, la piste A a la meilleure NMI_LS de toutes les méthodes testées,
nettement au-dessus du flot de Ricci sur graphe agrégé ou par snapshots, et au même
niveau que Louvain en F̃1_LS. Avec chevauchement, elle fragmente les communautés dans le temps :
les arêtes de persistance ont une courbure structurellement faible. Diagnostic et
pistes dans `docs/resultats.md`.

## Reste à faire (hors piste A)

* retrouver les paramètres Mosaic de l'article : avec les nôtres, LSFALO plafonne
  à F̃1_LS ≈ 0,3, loin des scores publiés (voir `docs/resultats.md`) ;
* identifier les fichiers WC1 et WC2 de l'article (les jeux InVS ne correspondent pas à ses tailles) ;
* la piste B (courbure d'Ollivier-Ricci temporelle sur les nœuds temporels).
