# Résultats de la piste A sur l'Overlapping Mosaic Benchmark

Campagne sur 5 graines (0 à 4) par scénario, lancée le 28-29/11/2026 sur la
machine de Joumana : 60 nœuds, T = [0, 60], 6 découpes, γ = 0,3, α = β = 0,5,
λ_in = 0,4, λ_ext = 0,1. Réglages de la piste A : `cases`, δ = 3, λ = 1/3, p = 2,
η = 1, 15 itérations, règle `modularite`. Résumés bruts :
`resultats/campagne5/mosaic_resume.md` et `resultats/campagne5_jitter/mosaic_resume.md`.
Cette campagne a été lancée avant l'ajout de LSFALO, qui est traité à part plus bas.

## Tableau principal (moyenne ± écart-type sur 5 graines)

| scénario | méthode | F̃1_LS | NMI_LS | Q_CM (article) | Q_CM locale | ARI | nb comm. | durée (s) |
|---|---|---|---|---|---|---|---|---|
| partition | *plafond observable* | 0,87 ± 0,03 | 0,78 ± 0,04 | 0,15 | 0,52 | 0,85 | 10 | – |
| partition | **piste A** | **0,52 ± 0,05** | **0,38 ± 0,07** | 0,06 | **0,53** | **0,68** | 24 | 188 |
| partition | Louvain événementiel | 0,51 ± 0,09 | 0,23 ± 0,09 | 0,04 | 0,46 | 0,63 | 8 | 0,2 |
| partition | Ricci agrégé | 0,33 ± 0,04 | 0,10 ± 0,05 | 0,35 | 0,35 | 0,56 | 5 | 43 |
| partition | Ricci snapshots (10) | 0,42 ± 0,05 | 0,17 ± 0,03 | 0,03 | 0,49 | 0,58 | 31 | 66 |
| chevauchement | *plafond observable* | 0,98 ± 0,01 | 0,92 ± 0,02 | 0,04 | 0,07 | – | 10 | – |
| chevauchement | piste A | 0,23 ± 0,04 | 0,06 ± 0,02 | 0,00 | 0,28 | – | 59 | 682 |
| chevauchement | Louvain événementiel | **0,38 ± 0,04** | 0,07 ± 0,03 | 0,00 | 0,14 | – | 10 | 0,3 |
| chevauchement | Ricci agrégé | 0,30 ± 0,03 | 0,04 ± 0,02 | 0,11 | 0,11 | – | 4 | 185 |
| chevauchement | Ricci snapshots (10) | 0,29 ± 0,03 | **0,12 ± 0,03** | 0,01 | 0,21 | – | 28 | 322 |
| jitter | *plafond observable* | 0,98 ± 0,01 | 0,94 ± 0,01 | 0,04 | 0,05 | – | 13 | – |
| jitter | piste A | 0,18 ± 0,03 | 0,04 ± 0,03 | 0,00 | 0,25 | – | 76 | 1 125 |
| jitter | Louvain événementiel | **0,36 ± 0,02** | 0,07 ± 0,03 | 0,00 | 0,10 | – | 10 | 0,3 |
| jitter | Ricci agrégé | 0,28 ± 0,01 | 0,03 ± 0,02 | 0,09 | 0,09 | – | 3 | 323 |
| jitter | Ricci snapshots (10) | 0,28 ± 0,02 | **0,11 ± 0,01** | 0,01 | 0,18 | – | 27 | 556 |

## Ce qu'on peut en dire

1. **Sans chevauchement, la piste A est la meilleure des méthodes testées.**
   Sur 5 graines, elle a la meilleure NMI_LS (0,38 ± 0,07), soit 1,6 fois celle de
   Louvain sur le même graphe (0,23) et plus du double des deux baselines Ricci
   classiques (agrégé 0,10 ; snapshots 0,17). Elle bat Louvain en NMI_LS sur 4
   graines sur 5 et en F̃1_LS sur 3 sur 5 (moyennes 0,52 contre 0,51 : égalité).
   L'écart avec le plafond observable reste grand (0,38 contre 0,78). Avec 3
   graines, Louvain semblait meilleur en F̃1_LS (0,56) : les graines 2 à 4 lui sont
   moins favorables, d'où l'intérêt de la campagne complète.
2. **Le flot fait ce qu'on attend de lui** (`figures/partition_poids.png`). Les
   arêtes d'interaction « pont » et les arêtes de persistance à une frontière de
   communauté s'allongent (×3 environ), alors que les arêtes internes raccourcissent
   (÷4 environ). C'est la séparation géométrique recherchée par le sujet.
3. **Avec chevauchement, la piste A fragmente dans le temps.** Elle produit en moyenne 59
   communautés pour 10 dans la vérité terrain (76 pour 13 avec jitter), sous forme de bandes verticales dans
   `figures/chevauchement_communautes_vxt.png`. La figure des poids
   (`figures/chevauchement_poids.png`) montre pourquoi : les ponts structurels ne
   s'allongent plus (ils sont noyés dans les zones de recouvrement), et ce sont les
   arêtes de **persistance**, internes comprises, qui s'allongent et sont coupées.
   Deux causes :
   * *biais de construction* : une arête de persistance (u, k)—(u, k+1) relie deux
     états dont les voisins sont des états différents (les partenaires de la case k
     et ceux de la case k+1). Sa courbure est donc structurellement faible : vue
     par la courbure, la persistance ressemble à un pont entre deux tranches de
     temps ;
   * *limite de méthode* : la chirurgie produit une **partition** des nœuds
     temporels, qui ne peut pas représenter une vérité chevauchante. C'est la
     question de recherche du sujet sur les « appartenances chevauchantes ».
4. **Sensibilité** (`resultats/ablation.csv`, scénario partition, graine 0) :

   | paramètre | valeurs → F̃1_LS / NMI_LS |
   |---|---|
   | règle de chirurgie | modularité 0,60 / 0,44 ; 3σ 0,26 / 0,00 ; quantile 0,27 / 0,00 |
   | résolution δ (λ = 1/δ) | 1 → 0,33 / 0,08 ; 2 → 0,51 / 0,31 ; **3 → 0,60 / 0,44** ; 5 → 0,66 / 0,54 |
   | λ (δ = 3) | 0,1 → 0,65 / 0,49 ; **1/3 → 0,60 / 0,44** ; 1 → 0,54 / 0,31 |
   | p (mesure locale) | 0 → 0,38 / 0,16 ; **2 → 0,60 / 0,44** |

   Les deux leviers qui aident, une résolution plus grossière et un λ plus petit,
   **renforcent le lien temporel**, ce qui confirme le diagnostic du point 3.
   Les réglages par défaut n'ont pas été modifiés après coup, pour ne pas les
   régler sur l'instance d'évaluation. À valider sur d'autres graines.
5. **Coût.** Sur la machine de Joumana, la piste A prend 3 min par instance sans
   chevauchement, 11 min avec, 19 min avec jitter (contre moins d'une seconde
   pour Louvain). Le transport optimal en est l'essentiel : c'est le premier
   point à accélérer avant les données réelles (SocioPatterns).
6. **La représentation `segments`** (Mosaic Δ-transformé, Δ = 1 ; voir
   `resultats/mosaic_runs_segments_partition_g0.csv`) fragmente fortement : 64
   communautés, F̃1_LS = 0,29, NMI_LS = 0,10, en 266 s. Le poids de persistance
   λ (t_{i+1} − t_i), calculé à partir du *début* des segments, pénalise les
   segments longs. Choisir un meilleur instant représentatif est une piste à
   étudier.
7. **Q_LS^CM telle que définie dans l'article** classe le graphe agrégé (0,40)
   très au-dessus de la vérité terrain (0,19). En effet, O_u compte toutes les
   communautés traversées par u, à n'importe quel moment : un nœud qui change de
   communauté est pénalisé comme un nœud qui chevauche. La variante « locale »
   corrige ce classement sur le scénario partition. Sur les scénarios chevauchants,
   les deux variantes restent peu informatives. À discuter avec Martin
   (voir `docs/piste_a.md`, section 6).

## LSFALO (ajouté après la campagne)

LSFALO est branché comme baseline propre aux link streams (`src/ricci_ls/lsfalo.py`,
code de Martin non modifié, Δ-transformation Δ = 2, couche choisie par la modularité).
Sur le scénario partition, graine 0 :

| méthode | F̃1_LS | NMI_LS | communautés |
|---|---|---|---|
| piste A | 0,60 | 0,44 | 13 |
| LSFALO (couche par modularité) | 0,10 | 0,00 | 29 |
| LSFALO (couche oracle, avec la vérité terrain) | 0,12 | 0,00 | 56 |

Les autres valeurs de Δ testées (1, 3, 5) et un Mosaic plus dense (α = 0,8)
laissent LSFALO sous F̃1_LS ≈ 0,3. L'intégration a été vérifiée : sur
`exemple_groupes` il retrouve le changement de groupe de `c`, et nos métriques
coïncident avec les siennes. L'explication la plus probable : avec nos paramètres
Mosaic, les squelettes Erdős–Rényi sont creux (p_in = (|V_c| − 1)^(α−1) ≈ 0,27
pour 15 nœuds), donc il y a peu de cliques temporelles (69 cliques d'au moins 3
nœuds à Δ = 1), alors que LSFALO repose entièrement sur elles. Les scores publiés
dans l'article supposent sans doute d'autres réglages (n = 100, grille Δ × ϕ).
**Il faut demander à Martin les paramètres exacts** (α, β, λ_in, λ_ext, T, nombre
de découpes, correspondance de ϕ) avant toute comparaison chiffrée avec l'article.

## Pistes pour la suite

* ajouter des arêtes **temporelles croisées** (u, k)—(v, k+1) quand u et v
  interagissent dans deux cases successives. Cela crée des triangles autour des
  arêtes de persistance internes et devrait relever leur courbure, ce qui traite
  directement le biais du point 3 ;
* une chirurgie **chevauchante** : plusieurs seuils, ou la courbure sur le graphe
  des liens (question de recherche du sujet) ;
* choisir δ et λ sans vérité terrain (par la modularité, comme pour le seuil) ;
* brancher LSFALO / LSCPM et reproduire la grille Δ × ϕ de l'article ;
* accélérer le transport optimal (POT, parallélisation par arête) : c'est
  l'essentiel du temps de calcul.
