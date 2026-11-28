# Code externe

`OverlappingMosaicBenchmark/` est une **copie non modifiée** du dépôt de
Martin Waffo Kemgne (L3i) :
https://gitlab.univ-lr.fr/gitlab-profile-20261/OverlappingMosaicBenchmark
(également cité dans l'article : https://gitlab.univ-lr.fr/mwaffo01/OverlappingMosaicBenchmark.git)

Copie faite à partir de l'archive `OverlappingMosaicBenchmark-main.zip`
(branche `main`, 5 commits au 28/11/2026).

Pour suivre ses évolutions, remplacer ce dossier par un sous-module git :

```bash
git rm -r external/OverlappingMosaicBenchmark
git submodule add https://gitlab.univ-lr.fr/gitlab-profile-20261/OverlappingMosaicBenchmark.git \
    external/OverlappingMosaicBenchmark
```

Le code de `src/ricci_ls/mosaic.py` n'utilise que l'API publique
`ModularLinkStreamOverlappingV3Geom` (`random_scenario_overlapping_geom`,
`empty_mosaics`, `generate_edges`, `temporal_edges`, `communities`).

## Points remarqués dans le générateur (à remonter à Martin)

1. **Boucles** : quand deux communautés partagent des nœuds (`on_frac > 0`),
   `generate_edges` peut tirer la paire `(i, i)` dans le squelette externe et
   produire des interactions `(u, u, t)`. L'adaptateur les retire et les compte
   (`infos["boucles_retirees"]`, ex. 25 sur 3 886 liens avec la graine 0).
2. `examples/demo_generate.py` définit `gamma_empty_mosaics = 0.7` sans l'utiliser
   (c'est `--empty-prob` qui compte).
3. `io.py`, `plotting.py` et `demo_generate_no_plots.py` sont vides ; les tracés
   appellent `plt.show()` (rien n'est enregistré en mode sans écran).
4. Le paramètre ϕ (« community distinguishability ») de l'article n'est pas une
   option du générateur : on mesure la proportion réelle de liens inter-communautés
   (`phi_mesure` dans les résultats) mais la correspondance ϕ ↔ (β, λ_ext) est à préciser.

---

# LSFALO

`lsfalo/` est une **copie non modifiée** du dépôt LSFALO de Martin Waffo Kemgne
(https://gitlab.univ-lr.fr/mwaffo01/lsfalo.git, archive `lsfalo-master.zip`
du 28/11/2026 ; le fichier LICENSE du dépôt est vide).

`src/ricci_ls/lsfalo.py` utilise sa variante **Random-Based** (lecture des cliques,
treillis de Galois, communautés par recouvrement, enrichissement `attach_Q`,
modularité `cm`) avec les réglages de ses scripts.

## Points remarqués (à remonter à Martin)

1. **Les cliques maximales ne sont pas calculées par le dépôt** : LSFALO lit un
   fichier `b e u1 … uk` produit par un outil externe absent. Nous les calculons
   (`cliques_temporelles_maximales`). Sur son exemple HSD11 (Δ = 600), nous
   retrouvons 6 569 de ses 7 134 cliques (92 %). L'écart vient de ses cliques de
   durée nulle (intervalles fermés qui se touchent) et d'une approximation
   documentée dans le code.
2. **Choix de la couche** : les scripts rapportent le meilleur F1 et la meilleure
   NMI *sur toutes les couches, choisies avec la vérité terrain*. Pour comparer
   équitablement, nous choisissons la couche par la modularité Q (sans vérité
   terrain) ; la variante oracle est donnée à titre indicatif (`lsfalo_oracle`).
3. `parse_cliques_with_min_size(k=4)` teste `len(data) >= 3 + k - 2`, donc garde
   les cliques d'**au moins 3** nœuds (et non 4).
4. Les temps doivent être entiers et T doit commencer à 0 : nous multiplions les
   temps Mosaic par 100 et décalons l'origine.
5. Nos implémentations de F̃1_LS et NMI_LS donnent exactement les mêmes valeurs
   que les siennes (test `tests/test_lsfalo.py`).
