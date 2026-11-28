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
