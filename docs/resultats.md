# Résultats de la piste A sur l'Overlapping Mosaic Benchmark

Campagne du 28/11/2026 : 60 nœuds, T = [0, 60], 6 découpes, γ = 0,3, α = β = 0,5,
λ_in = 0,4, λ_ext = 0,1. Réglages de la piste A : `cases`, δ = 3, λ = 1/3, p = 2,
η = 1, 15 itérations, règle `modularite`. Les tableaux complets sont dans
`resultats/` et les figures dans `figures/`.

Couverture : 3 graines pour `partition` et `chevauchement`, 1 seule pour
`jitter`. La campagne prévue (5 graines par scénario) a été écourtée : une
instance « jitter » demande environ 11 minutes de piste A. `python reproduire.py`
lance la campagne complète.

## Tableau principal (moyenne ± écart-type sur les graines)

| scénario | méthode | F̃1_LS | NMI_LS | Q_CM (article) | Q_CM locale | ARI | nb comm. |
|---|---|---|---|---|---|---|---|
| partition | *plafond observable* | 0,88 ± 0,03 | 0,79 ± 0,05 | 0,19 | 0,58 | 0,85 | 8 |
| partition | **piste A** | 0,52 ± 0,06 | **0,36 ± 0,08** | 0,06 | **0,57** | **0,66** | 22 |
| partition | Louvain événementiel | **0,56 ± 0,09** | 0,27 ± 0,10 | 0,03 | 0,52 | 0,65 | 8 |
| partition | Ricci agrégé | 0,31 ± 0,04 | 0,11 ± 0,06 | 0,40 | 0,40 | 0,50 | 5 |
| partition | Ricci snapshots (10) | 0,41 ± 0,07 | 0,16 ± 0,03 | 0,03 | 0,50 | 0,52 | 31 |
| chevauchement | *plafond observable* | 0,97 | 0,91 | 0,04 | 0,07 | – | 9 |
| chevauchement | piste A | 0,24 ± 0,04 | 0,08 ± 0,01 | 0,00 | 0,32 | – | 56 |
| chevauchement | Louvain événementiel | **0,40 ± 0,05** | 0,09 ± 0,01 | 0,00 | 0,16 | – | 9 |
| chevauchement | Ricci agrégé | 0,31 ± 0,02 | 0,05 ± 0,03 | 0,12 | 0,12 | – | 3 |
| chevauchement | Ricci snapshots (10) | 0,29 ± 0,04 | **0,13 ± 0,02** | 0,01 | 0,24 | – | 28 |
| jitter (1 graine) | piste A | 0,18 | 0,02 | 0,00 | 0,15 | – | 67 |
| jitter (1 graine) | Louvain événementiel | 0,37 | 0,05 | 0,00 | 0,07 | – | 11 |

## Ce qu'on peut en dire

1. **Sans chevauchement, la piste A est la meilleure méthode fondée sur Ricci.**
   Elle double environ la NMI_LS des deux baselines Ricci « classiques » (graphe
   agrégé : 0,11 ; snapshots : 0,16 ; piste A : 0,36). Elle fait jeu égal avec
   Louvain sur le même graphe événementiel (F̃1_LS légèrement inférieur, NMI_LS
   et ARI légèrement supérieurs). L'écart avec le plafond observable reste grand
   (0,36 contre 0,79).
2. **Le flot fait ce qu'on attend de lui** (`figures/partition_poids.png`). Les
   arêtes d'interaction « pont » et les arêtes de persistance à une frontière de
   communauté s'allongent (×3 environ), alors que les arêtes internes raccourcissent
   (÷4 environ). C'est la séparation géométrique recherchée par le sujet.
3. **Avec chevauchement, la piste A fragmente dans le temps.** Elle produit 56
   communautés pour 9 dans la vérité terrain, sous forme de bandes verticales dans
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
5. **La représentation `segments`** (Mosaic Δ-transformé, Δ = 1 ; voir
   `resultats/mosaic_runs_segments_partition_g0.csv`) fragmente fortement : 64
   communautés, F̃1_LS = 0,29, NMI_LS = 0,10, en 266 s. Le poids de persistance
   λ (t_{i+1} − t_i), calculé à partir du *début* des segments, pénalise les
   segments longs. Choisir un meilleur instant représentatif est une piste à
   étudier.
6. **Q_LS^CM telle que définie dans l'article** classe le graphe agrégé (0,40)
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
