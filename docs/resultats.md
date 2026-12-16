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
   classiques (agrégé 0,10 ; snapshots 0,17). Elle obtient une meilleure NMI_LS que Louvain sur 4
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
   corrige ce classement sur le scénario partition, mais récompense la
   fragmentation sur HSD11 (voir plus bas). Sur les scénarios chevauchants,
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

## Données réelles : HSD11 (section 7.3 de l'article)

Lycée de Marseille, 2011 (SocioPatterns) : 126 élèves, environ 3,8 jours, fichiers
fournis dans le dépôt LSFALO (link stream déjà Δ-transformé avec Δ = 600 s, 4 493
liens). La vraie réponse comporte 12 communautés, soit 3 classes × 4 jours, dont
les appartenances suivent les périodes de contact. Script : `experiences/hsd11.py` ;
résultats : `resultats/hsd11/hsd11.csv` ; figure : `figures/hsd11/hsd11_communautes_vxt.png`.

| méthode | F̃1_LS | NMI_LS | Q_CM (article) | Q_CM locale | communautés | durée (s) |
|---|---|---|---|---|---|---|
| *vraie réponse* | 1,000 | 1,000 | 0,059 | 0,864 | 12 | – |
| **Louvain événementiel (δ = 3 600 s)** | **0,341** | 0,000 | 0,018 | 0,862 | 17 | 0,4 |
| Louvain événementiel (δ = 600 s) | 0,265 | 0,000 | 0,005 | 0,948 | 86 | 1 |
| **piste A (δ = 3 600 s)** | 0,243 | **0,086** | 0,025 | 0,865 | 80 | 342 |
| piste A (δ = 600 s) | 0,201 | 0,000 | 0,004 | 0,902 | 338 | 684 |
| Ricci snapshots (1 h) | 0,143 | 0,000 | 0,002 | 0,844 | 419 | 197 |
| LSFALO (couche oracle) | 0,084 | 0,000 | 0,006 | 0,416 | 232 | – |
| Ricci agrégé | 0,068 | 0,000 | 0,644 | 0,644 | 3 | 165 |
| LSFALO (couche par modularité) | 0,043 | 0,000 | 0,033 | 0,155 | 59 | 48 |

Durées mesurées sur 2 cœurs. Ce qu'on peut en dire :

1. **LSFALO est reproduit à l'identique.** Avec le fichier de cliques de Martin,
   notre adaptateur retrouve exactement les valeurs de son propre fichier de
   résultats (`HSD11_LSFALO_..._results_Delta_600.txt`) : F̃1_LS = 0,043 pour la
   couche choisie par Q (0,043112 chez lui), 0,084 pour la meilleure couche
   (0,083296), Q = 0,033 (0,033054). Les scores bas de LSFALO, sur HSD11 comme sur
   Mosaic, ne viennent donc pas de notre intégration.
2. **La piste A sépare les jours, pas les classes.** À δ = 3 600 s, chaque nuit
   produit une arête de persistance très longue, qui est coupée. Mais à
   l'intérieur d'une journée, la piste A réunit presque toute la classe d'âge en
   une seule communauté, alors que la vraie réponse en compte 3. À δ = 600 s,
   elle fragmente (338 communautés). C'est la seule méthode dont la NMI_LS n'est
   pas nulle (0,086), mais Louvain fait mieux en F̃1_LS (0,34 contre 0,24).
3. **La NMI_LS ne discrimine presque plus.** Elle vaut 0 pour 8 méthodes sur 9,
   y compris pour LSFALO dans le fichier de Martin. Avec de nombreuses petites
   communautés, le critère de validité de Lancichinetti-Fortunato-Kertész (LFK) n'est
   presque jamais satisfait : chaque H(X_i | Y) retombe sur H(X_i) et
   l'information mutuelle devient nulle. Sur ces données, seul F̃1_LS distingue
   les méthodes.
4. **Aucune des deux modularités ne classe correctement les méthodes.** Q_CM
   (article) donne la meilleure note au graphe agrégé (0,644, 3 communautés
   couvrant toute la période), loin devant la vraie réponse (0,059) : chaque élève
   traversant 4 communautés journalières est pénalisé par 1/16. La variante
   « locale » corrige ce défaut, mais récompense la fragmentation : Louvain à
   δ = 600 s (86 communautés) obtient 0,948, au-dessus de la vraie réponse
   (0,864). Elle ne règle donc pas le problème : c'est à discuter avec Martin.
5. **Le temps de calcul reste le point faible de la piste A** : 6 à 11 min sur
   HSD11, le plus petit des 5 jeux réels, contre 1 s pour Louvain. HSD13 compte
   188 500 contacts. Voir les accélérations ci-dessous.

## Les cinq jeux SocioPatterns, à partir des fichiers bruts

**Reconstruction validée.** À partir des fichiers bruts de sociopatterns.org
(`donnees/sociopatterns/LISEZMOI.md`), `ricci_ls.sociopatterns` redonne **exactement**
les fichiers HSD11 préparés par Martin : les 4 493 liens Δ-transformés et les
12 communautés de la vraie réponse (test `test_reproduction_hsd11`). Sa règle :
une communauté par **classe × journée**, une journée étant un bloc d'activité entre
deux pauses de plus de 4 h. Chaque élève est membre de la communauté de sa classe
pendant tous ses contacts de la journée, quel que soit l'interlocuteur. Les
enseignants sont exclus. Sa vraie réponse a été construite avant le retrait d'un
contact de l'élève 43 avec lui-même. La même règle donne 35 communautés pour HSD12
(5 classes × 7 jours) et 45 pour HSD13 (9 classes × 5 jours).

**Lieux de travail : correspondance à vérifier.** Les fichiers InVS13 (92 personnes,
9 827 contacts) et InVS15 (217 personnes, 78 249 contacts) ne correspondent pas aux
tailles de WC1 (145 personnes, 1 193 contacts) et WC2 (403 personnes, 9,6k contacts)
données dans le tableau 1 de l'article. Il faut demander à Martin quels fichiers il
a utilisés.

Script : `experiences/sociopatterns_reels.py` (Δ = 600 s, piste A à δ = 3 600 s) ;
résultats : `resultats/sociopatterns/sociopatterns_delta600.csv` ; figures :
`figures/sociopatterns/`. Durées mesurées sur 2 cœurs.

**Lycées (avec vraie réponse) : F̃1_LS / NMI_LS**

| méthode | HSD11 | HSD12 | HSD13 |
|---|---|---|---|
| **Louvain événementiel** | **0,34** / 0,00 | **0,30** / 0,00 | **0,37** / 0,05 |
| piste A | 0,24 / 0,09 | 0,12 / 0,00 | 0,23 / 0,04 |
| Ricci snapshots (1 h) | 0,14 / 0,00 | 0,11 / 0,00 | non lancé |
| Ricci agrégé | 0,07 / 0,00 | 0,02 / 0,00 | non lancé |
| LSFALO | 0,04 / 0,00 | 0,03 / 0,00 | 0,03 / 0,00 |
| LSCPM, k choisi par Q | 0,03 / 0,00 (k = 5) | 0,01 / 0,00 (k = 5) | 0,02 / 0,00 (k = 5) |
| LSCPM, meilleur k (k = 3) | 0,08 / 0,00 | 0,05 / 0,00 | 0,07 / 0,00 |
| durée de la piste A | 6 min | 11 min | 47 min |

Sur HSD13, les deux baselines Ricci n'ont pas été lancées : elles auraient demandé
plus d'une heure supplémentaire sur 2 cœurs, et elles sont nettement derrière sur
HSD11 et HSD12.

**Lieux de travail (sans vraie réponse) : Q_CM (article) / Q_CM locale**

| méthode | InVS13 | InVS15 |
|---|---|---|
| piste A | 0,016 / 0,91 | 0,015 / 0,87 |
| Louvain événementiel | 0,012 / 0,93 | 0,009 / 0,90 |
| LSFALO | 0,011 / 0,09 | 0,020 / 0,06 |
| LSCPM (k choisi par Q) | 0,007 / 0,01 (k = 4) | 0,017 / 0,04 (k = 5) |
| Ricci agrégé | **0,64** / 0,64 | **0,50** / 0,50 |
| Ricci snapshots (1 h) | 0,001 / 0,94 | 0,000 / 0,91 |

Ce qu'on peut en dire :

1. **Sur données réelles, Louvain sur le même graphe événementiel est la meilleure
   méthode** sur les trois lycées (F̃1_LS de 0,30 à 0,37). La piste A arrive
   deuxième sur HSD11 et HSD13, et seulement à égalité avec les snapshots sur HSD12.
   C'est l'inverse de Mosaic sans chevauchement.
2. **Diagnostic commun : la piste A coupe les nuits, pas les classes.** Sur HSD12
   (`figures/sociopatterns/HSD12_communautes_vxt.png`), elle trouve exactement une
   communauté par journée, soit 10 communautés pour 7 jours, en réunissant toutes
   les classes. Les arêtes de persistance des nuits deviennent de loin les plus
   longues, et la règle de chirurgie par modularité ne coupe qu'elles. Les arêtes
   d'interaction entre classes (pauses, cantine) ne s'allongent pas assez pour être
   séparées. Piste à tester : choisir le seuil *à l'intérieur de chaque journée*,
   ou retirer les arêtes de nuit avant de choisir le seuil.
3. **Les deux méthodes à base de cliques restent très basses partout.** LSFALO a
   F̃1_LS ≤ 0,04, ce qui est cohérent avec le propre fichier de résultats HSD11 de
   Martin. LSCPM atteint au mieux 0,08 (k = 3, choisi avec la vraie réponse) et
   0,01 à 0,03 quand k est choisi par la modularité. Sur HSD11, LSCPM à k = 3 et la
   couche 0 de LSFALO donnent exactement les mêmes scores (232 communautés). Les
   deux méthodes produisent des centaines de petites communautés, issues de
   cliques, très loin des classes de 30 à 45 élèves de la vraie réponse. LSCPM est
   en revanche très rapide (quelques secondes, même sur HSD13). Résultats :
   `resultats/sociopatterns/lscpm_delta600.csv`.
4. **Les deux modularités confirment leurs défauts.** Q_CM (article) place
   toujours le graphe agrégé en tête (0,50 à 0,68), alors que la vraie réponse
   obtient 0,02 à 0,06. La variante locale donne plus de 0,85 à toutes les
   méthodes qui fragmentent, et jusqu'à 0,94 aux snapshots (2 076 communautés sur
   InVS15). Aucune des deux ne permet de classer les méthodes sur les lieux de
   travail.
5. **Le coût de la piste A est le principal obstacle** : 47 min sur HSD13 (2 cœurs),
   contre 1 s pour Louvain.

## Accélérations du calcul de la courbure

* **POT** (bibliothèque de transport optimal en C) : utilisée automatiquement si
  elle est installée. Résultat identique ; gain mesuré sur la machine de Joumana :
  ×1,7 sur la piste A, ×3 à ×5 sur les baselines Ricci.
* **Calcul en parallèle** (`processus`, option `--processus` des scripts, par défaut
  nombre de cœurs − 1) : les arêtes sont réparties entre processus ; résultat
  identique (test `test_courbure_parallele_identique`) ; ×1,7 sur 2 cœurs.
* **Élagage des masses négligeables** (< 10⁻¹²) : avec p = 2, un voisin relié par
  une arête de nuit (poids ≈ 17) reçoit une masse de l'ordre de e^(−289), mais sa
  distance obligeait à explorer presque tout le graphe. Le retirer avant le calcul
  des distances rend HSD11 faisable (18 s par itération à δ = 3 600 s), sans
  changer les résultats Mosaic.

## LSCPM sur Mosaic

LSCPM (Δ = 2, temps × 100) sur la graine 0 : F̃1_LS = 0,12 au mieux sans
chevauchement (k = 3) et 0,19 avec chevauchement (k = 3), contre 0,60 et 0,27
pour la piste A. Comme LSFALO, il souffre du petit nombre de cliques produites par
nos paramètres Mosaic. LSCPM est maintenant inclus dans `experiences/mosaic_piste_a.py`
(une ligne par k, plus k choisi par Q).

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

## Piste B

### Ce qui change par rapport à la piste A

Mêmes états (cases de 3 unités sur Mosaic), mêmes arêtes, même flot, même
chirurgie (seuil qui maximise la modularité de Newman du graphe événementiel,
règle de Ni et al. 2019). Deux choses changent seulement :

* la longueur initiale d'une arête est la distance espace-temps
  D = ω ln(1 + d_S/σ) + (1 − ω) ln(1 + |t′ − t|/τ) ;
* la mesure d'un nœud (u, t) n'est plus uniforme sur ses voisins. Elle garde α
  sur lui-même et répartit le reste sur les contacts directs de u dans
  [t, t + τ_h], avec un poids e^(−D).

Paramètres retenus avec les M2 : ω = 0,5, α = 0,5, σ = diamètre du graphe
agrégé, τ = écart médian entre deux états successifs d'une même personne,
τ_h = 5τ. Les mesures sont calculées une fois et ne bougent plus pendant le flot.

Code : `src/ricci_ls/piste_b.py`, tests `tests/test_piste_b.py` (horizon respecté,
masses qui somment à 1, retour à l'ORC statique sur le club de karaté,
invariance par translation et changement d'échelle du temps). Expérience :
`experiences/piste_b_mosaic.py`, sorties dans `resultats/piste_b/` et
`figures/piste_b/`.

### Nos instances Mosaic, 5 graines, toutes les méthodes

60 nœuds, durée 60, mêmes instances que la campagne piste A. LSFALO et LSCPM ont
été lancés sur le serveur de calcul (LSFALO dépassait la mémoire disponible
ailleurs sur la graine 4 avec chevauchement).

| méthode | F̃1 partition | NMI partition | nb | F̃1 chevauchement | NMI chevauchement | nb |
|---|---|---|---|---|---|---|
| plafond observable | 0,871 | 0,783 | 10,2 | 0,977 | 0,922 | 9,6 |
| *réponse triviale (tout en un)* | *0,247* | *0* | *1* | *0,416* | *0* | *1* |
| piste A | **0,522** ± 0,05 | **0,381** | 24,4 | 0,230 ± 0,04 | 0,059 | 59,0 |
| piste B | 0,414 ± 0,12 | 0,223 | 5,0 | 0,289 ± 0,09 | 0,065 | 6,4 |
| Louvain sur le graphe de la piste A | 0,513 | 0,233 | 8,4 | **0,383** | 0,072 | 9,6 |
| Ricci sur le graphe agrégé | 0,329 | 0,102 | 4,8 | 0,302 | 0,040 | 3,6 |
| Ricci par snapshots (10) | 0,415 | 0,173 | 31,4 | 0,292 | **0,117** | 28,0 |
| LSFALO (couche choisie par Q) | 0,051 | 0,000 | 50,0 | 0,206 | 0,052 | 10,0 |
| LSFALO (meilleure couche, oracle) | 0,074 | 0,001 | 132,4 | 0,230 | 0,079 | 37,0 |
| LSCPM (k choisi par Q) | 0,058 | 0,001 | 121,8 | 0,168 | 0,062 | 87,0 |

En partition, la piste A reste la meilleure et la piste B se situe au niveau des
snapshots. En chevauchement, B obtient un meilleur score que A, mais inférieur à celui de Louvain.
LSFALO et LSCPM sont très faibles en partition : ils trouvent beaucoup de
petites cliques sur ces instances denses et courtes.

### Diagnostic : l'hypothèse tient au départ, le flot l'efface

Courbure médiane à r = 0 (graine 0, partition) :

| type d'arête | piste A | piste B |
|---|---|---|
| persistance interne | −0,17 | **+0,10** |
| persistance frontière | −0,26 | −0,14 |
| interaction interne | −0,10 | −0,27 |
| interaction pont | −0,40 | **−1,02** |

Au départ, B fait ce qui était attendu : la continuité d'une personne dans son
groupe devient positive et les ponts beaucoup plus négatifs. Mais après 15
itérations, le rapport poids pont / poids interne vaut environ 2,6 pour B contre
environ 15 pour A (figure `pisteB_partition_poids.png`). Le contraste diminue
et la coupure fusionne des groupes successifs : sur la figure V×T, le groupe du
bas forme un seul bloc de t = 15 à t = 45, alors que la vérité en a trois.

Explication probable : la mesure regarde loin (5τ) alors que les arêtes sont
courtes. Le coût de transport est grand devant la longueur de l'arête, donc
κ = 1 − W/d prend des valeurs très négatives presque partout, et le flot raccourcit
ou allonge tout dans le même sens.

### Ablation (scénario partition, 5 graines)

| variante | F̃1_LS moyen | écart-type | NMI_LS | nb communautés |
|---|---|---|---|---|
| ω = 0,7 | 0,426 | 0,163 | 0,221 | 4,8 |
| **base (ω = 0,5, k = 5)** | 0,414 | 0,117 | 0,223 | 5,0 |
| ω = 0,3 | 0,411 | 0,151 | 0,191 | 4,2 |
| ω = 0,1 | 0,397 | 0,156 | 0,181 | 4,4 |
| ω = 0,9 | 0,387 | 0,063 | 0,215 | 6,4 |
| k = 2 (τ_h = 2τ) | 0,385 | 0,143 | 0,252 | 8,6 |
| 1 seule itération | 0,365 | 0,111 | 0,191 | 19,6 |
| k = 10 | 0,291 | 0,018 | 0,092 | 5,6 |

Sur la graine 0 seule, ω = 0,7 semblait nettement meilleur (0,61 contre 0,39).
Sur 5 graines, l'écart avec la base disparaît (0,43 contre 0,41, bien en dessous
de l'écart-type) : la base est confirmée. Le seul effet net est celui de
l'horizon : k = 10 dégrade sur toutes les graines. Une seule itération de flot
n'aide pas en moyenne, elle découpe beaucoup trop (environ 20 communautés).

### Variantes testées pour corriger le flot

Code : options `normalisation` et `coupe` de `piste_b()`, script
`experiences/piste_b_variantes.py`. Résultats : `resultats/piste_b/piste_b_variantes_*.csv`.
La base reste la méthode par défaut.

* **normalisée** : courbure (d − W) / max(d, ℓ_h) au lieu de 1 − W/d, ℓ_h étant la
  longueur d'un pas d'horizon ;
* **pas 0,3** et **3 itérations** : flot plus doux ou plus court ;
* **coupe sur la courbure** : pas de flot du tout, on coupe directement les arêtes
  de courbure la plus négative au départ (seuil choisi par modularité), avec
  k = 5 (et k = 2 ou 10 en complément).

F̃1_LS moyen (entre parenthèses : durée moyenne par instance) :

| variante | nos instances, partition (5) | instances de Martin (27) | nos instances, chevauchement (5) |
|---|---|---|---|
| **base** | 0,414 (119 s) | **0,369** (35 s) | 0,289 |
| coupe sur la courbure | 0,435 (8 s) | 0,359 (3 s) | 0,318 |
| coupe sur la courbure, normalisée | **0,458** (9 s) | 0,292 | 0,262 |
| coupe sur la courbure, k = 10 | 0,396 | 0,333 | 0,410 |
| coupe sur la courbure, k = 2 | 0,364 | 0,317 | 0,294 |
| 3 itérations | 0,412 (25 s) | 0,281 | – |
| pas 0,3 | 0,402 | 0,311 | – |
| normalisée | 0,348 | 0,286 | – |
| normalisée, 3 itérations | 0,316 | 0,166 | – |
| *réponse triviale (tout en un)* | *0,247* | *0,155* | *0,416* |

(instances de Martin : runs 1 à 3 de chaque ϕ)

Ce qu'on en retient :

* **aucune variante n'est supérieure à la base de façon nette et générale.** Sur nos
  instances, les écarts restent dans le bruit d'une graine à l'autre (écart-type
  entre 0,1 et 0,2) ; sur les instances de Martin, la base reste la meilleure en
  moyenne ;
* **couper directement sur la courbure du départ donne le même niveau, 10 à 15
  fois plus vite.** Sur les instances de Martin, cette coupe est même
  excellente quand la structure est nette (F̃1 = 0,97 à ϕ = 0,2, 0,67 à ϕ = 0,1),
  mais ses performances chutent nettement dès ϕ = 0,4 (0,26 contre 0,57 pour la base). Le flot
  sert donc vraiment quand la structure est bruitée : il lisse la courbure ;
* la normalisation de la courbure, un flot plus doux ou plus court dégradent
  presque toujours : le diagnostic d'une réduction du contraste par le flot est confirmé,
  mais ces trois remèdes ne le corrigent pas ;
* sur nos instances avec chevauchement, **aucune méthode ne dépasse la réponse
  triviale** (0,416), pas même Louvain (0,383). Les variantes qui s'en approchent
  (k = 10 : 0,410) le font en rendant une ou deux communautés. Ce scénario, tel
  qu'il est mesuré par F̃1_LS, ne permet pas de départager les méthodes.

### Choix automatique entre coupe directe et flot (`coupe="auto"`)

Puisque chacune est supérieure dans un régime différent, la courbure du départ sert
d'indicateur : **si sa moyenne dépasse −0,545, coupe directe ; sinon, flot
complet.** Le seuil a été fixé sur les runs 1 à 3 des instances de Martin, puis
vérifié sur des instances qui n'ont pas servi à le choisir. Script :
`experiences/piste_b_indicateur.py`, résultats : `resultats/piste_b/piste_b_indicateur.csv`.

| banc | base | coupe directe | **choix automatique** | meilleur des deux (plafond) |
|---|---|---|---|---|
| Martin runs 1 à 3 (calibrage) | 0,369 | 0,359 | 0,442 | 0,451 |
| **Martin runs 4 à 10 (test)** | 0,383 | 0,341 | **0,425** | 0,428 |
| nos instances, partition | 0,414 | 0,435 | **0,435** | 0,492 |
| nos instances, chevauchement | 0,289 | 0,318 | **0,318** | 0,331 |

Le choix automatique n'est jamais moins bon que la base et, sur le test, il
atteint presque le plafond (+11 % par rapport à la base). Par ϕ sur le test :
0,79 / 0,88 / 0,62 à ϕ = 0,1 / 0,2 / 0,3 (coupe directe choisie), puis identique
à la base au-delà (flot choisi).

**Sur données réelles, le seuil ne se transpose pas** (`experiences/piste_b_auto_reels.py`,
`resultats/piste_b/piste_b_auto_reels.csv`) :

| jeu | courbure moyenne au départ | choix | F̃1 coupe directe | F̃1 base (flot) | F̃1 choix automatique |
|---|---|---|---|---|---|
| HSD11 | −0,437 | coupe directe | 0,049 | 0,206 | 0,049 |
| HSD12 | −0,513 | coupe directe | 0,050 | 0,161 | 0,050 |
| HSD13 | −0,466 | coupe directe | 0,013 | 0,126 | 0,013 |
| InVS13 | −0,351 | coupe directe | 0,114 | 0,127 | 0,114 |
| InVS15 | −0,702 | flot | 0,089 | 0,125 | 0,125 |
| moyenne | | | 0,063 | **0,149** | 0,070 |

Sur les lycées et les lieux de travail, la courbure moyenne du départ tombe du
côté « structure nette » alors que la coupe directe y est très mauvaise : elle
rend 2 à 12 communautés énormes, ou au contraire une centaine de petites. Le
choix automatique divise alors le score par deux. **La règle est donc propre aux
instances Mosaic** : la valeur de la courbure moyenne dépend trop de la densité
et de la durée des données pour servir de seuil universel. La base (avec flot)
reste la méthode par défaut, et `coupe="auto"` doit être présentée comme un
résultat limité à Mosaic, à recalibrer pour chaque type de données.

Autres indicateurs essayés : la part d'arêtes de courbure négative marche aussi
bien sur les instances de Martin (0,422 sur le test) mais se transpose mal à nos
instances (0,386 en partition, moins que la base) ; la courbure moyenne est donc
retenue. Limite : le seuil vient d'un seul générateur (Mosaic) ; il est à
revérifier sur d'autres données avant d'en faire la valeur par défaut.

### Validation des métriques face à l'article

Les F̃1_LS et NMI_LS de notre code, recalculés sur les communautés LSCPM fournies
par Martin, retombent sur les médianes publiées (figures 7, 8 et 10 de
l'article). LSCPM k = 3, médiane sur les 10 runs :

| | ϕ = 0,1 | 0,2 | 0,3 | 0,4 | 0,5 | 0,6 |
|---|---|---|---|---|---|---|
| F̃1, Δ = 2,1, notre calcul | 0,713 | 0,556 | 0,360 | 0,114 | 0,043 | 0,028 |
| F̃1, Δ = 2,1, lu sur la figure | ≈ 0,71 | ≈ 0,56 | ≈ 0,35 | ≈ 0,12 | ≈ 0,05 | ≈ 0,03 |
| NMI, Δ = 2,1, notre calcul | 0,002 | 0,003 | 0,022 | 0,043 | 0,041 | 0,007 |
| NMI, Δ = 2,1, lu sur la figure | ≈ 0,005 | ≈ 0,008 | ≈ 0,02 | ≈ 0,04 | ≈ 0,04 | ≈ 0,01 |

Même accord à Δ = 0,5 et 1,9, et pour l'évolution selon Δ à ϕ = 0,2 / 0,4 / 0,6
(figure 10 : 0,15 / 0,32 / 0,39 / 0,43 / 0,46 / 0,50 / 0,56 pour Δ = 0,9 à 2,1,
contre ≈ 0,17 / 0,3 / 0,4 / 0,42 / 0,47 / 0,52 / 0,55). Les métriques sont donc
validées, et nos tableaux comparables à l'article. Détail :
`resultats/piste_b/validation_lscpm_par_k.csv`.

Conséquence : l'article montre LSFALO au niveau de LSCPM k = 3 à Δ = 2,1 (médianes
≈ 0,71 / 0,53 / 0,35 / 0,12 / 0,05 / 0,06 pour ϕ = 0,1 à 0,6). Les médianes de la
piste B sont 0,57 / 0,65 / 0,56 / 0,47 / 0,30 / 0,26 : moins bonnes à ϕ = 0,1,
meilleures dès ϕ = 0,2, et nettement au-delà de ϕ = 0,3.

### Grille de l'article : instances Mosaic de Martin

Martin a fourni les instances de l'article : ϕ = 0,1 à 0,9, 10 runs chacun,
100 nœuds, T = [0, 1000], une à trois vraies communautés par instance (les nœuds
et le temps sont coupés en deux moitiés qui se recouvrent légèrement, chaque run
active une partie des quatre blocs). Le Δ du nom de ses fichiers est à
multiplier par 100 : recalculer sa version « Delta_0.5 » à partir des contacts
bruts avec Δ = 50 redonne exactement son fichier.

Les pistes A et B tournent sur le flot instantané avec des cases de 50 (T/20,
même rapport que sur nos instances). LSCPM n'est pas relancé : ses résultats
(k = 3 à 7, Δ = 0,1 à 2,1) sont lus dans les fichiers de Martin, k est choisi par
la modularité, et un fichier vide compte comme un score nul. Le tableau donne
LSCPM à Δ = 2,1, son meilleur Δ en moyenne. Une réponse triviale (une seule
communauté avec tous les nœuds sur toute la période) sert de repère.

Code : `src/ricci_ls/mosaic_martin.py`, `experiences/mosaic_martin.py`.
Résultats : `resultats/piste_b/mosaic_martin.csv`,
`resultats/piste_b/mosaic_martin_trivial.csv`. Figure :
`figures/piste_b/mosaic_martin_phi.png`.

| ϕ | piste A | piste B | LSCPM | tout en un | nb A | nb B | nb vérité |
|---|---|---|---|---|---|---|---|
| 0,1 | 0,316 | 0,567 | **0,607** | 0,085 | 25,1 | 4,7 | 1,5 |
| 0,2 | 0,326 | **0,651** | 0,567 | 0,106 | 28,7 | 2,1 | 1,1 |
| 0,3 | 0,120 | **0,608** | 0,346 | 0,128 | 36,9 | 1,7 | 1,0 |
| 0,4 | 0,134 | **0,527** | 0,117 | 0,141 | 31,7 | 2,8 | 1,2 |
| 0,5 | 0,100 | **0,326** | 0,044 | 0,157 | 31,3 | 5,8 | 1,4 |
| 0,6 | 0,092 | **0,275** | 0,026 | 0,166 | 33,6 | 9,4 | 1,7 |
| 0,7 | 0,089 | 0,194 | 0,015 | **0,192** | 26,7 | 10,5 | 1,7 |
| 0,8 | 0,075 | 0,154 | 0,008 | **0,237** | 19,0 | 9,4 | 1,3 |
| 0,9 | 0,091 | 0,106 | 0,005 | **0,227** | 14,8 | 11,5 | 1,4 |
| moyenne | 0,149 | **0,379** | 0,193 | 0,160 | | | |

(valeurs : F̃1_LS moyen sur les 10 runs)

Lecture (avant la comparaison avec LAGO, plus bas, qui fait mieux que la piste B
sur ce banc une fois son lissage réglé) :

* sur ces instances, la piste B est nettement devant la piste A et devant LSCPM
  dès ϕ = 0,2. Elle reste bien au-dessus de la réponse triviale jusqu'à ϕ = 0,6 :
  son score ne vient donc pas seulement du fait de rendre peu de communautés ;
* la piste A découpe beaucoup trop (15 à 37 communautés pour 1 ou 2 vraies) et
  tombe sous la réponse triviale dès ϕ = 0,3 ;
* au-delà de ϕ = 0,7, aucune méthode n'obtient un meilleur score que la réponse triviale : la
  structure est noyée dans les liens externes ;
* la NMI_LS reste très basse pour toutes les méthodes (moins de 0,16 en
  moyenne, souvent proche de 0). Avec une seule vraie communauté par instance,
  cette mesure est peu informative ; F̃1_LS est la plus parlante ici.

Les instances de Martin sont très différentes des nôtres (plus longues, plus
creuses, beaucoup moins de communautés), ce qui explique que le classement A/B
s'inverse par rapport à nos instances en partition.

### HSD11 (Δ = 600 s, cases d'une heure)

| méthode | F̃1_LS | NMI_LS | Q_CM | Q_CM locale | nb |
|---|---|---|---|---|---|
| vérité terrain | 1 | 1 | 0,059 | 0,864 | 12 |
| piste A | 0,243 | 0,086 | 0,025 | 0,865 | 80 |
| piste B | 0,206 | 0,134 | 0,050 | 0,714 | 48 |

Sur données réelles, B découpe moins que A, a une meilleure NMI mais un F̃1 un
peu plus bas. Aucune des deux ne s'approche des 12 communautés classe × jour.

### HSD12 et HSD13 (serveur de calcul)

| jeu | méthode | F̃1_LS | NMI_LS | Q_CM | nb (vérité) | durée |
|---|---|---|---|---|---|---|
| HSD11 | piste A | **0,243** | 0,086 | 0,025 | 80 (12) | – |
| HSD11 | piste B | 0,206 | **0,134** | 0,050 | 48 (12) | – |
| HSD12 | piste A | 0,120 | 0,000 | 0,024 | 10 (35) | 17 min |
| HSD12 | piste B | **0,161** | **0,013** | 0,019 | 109 (35) | 12 min |
| HSD13 | piste A | **0,225** | **0,041** | 0,015 | 256 (45) | 100 min |
| HSD13 | piste B | 0,126 | 0,014 | 0,033 | 24 (45) | 51 min |

Sur les lycées, aucune des deux pistes ne se détache : chacune obtient le meilleur score sur certains jeux
et non sur d'autres, et toutes restent loin de la vérité classe × jour. Le
nombre de communautés trouvées varie beaucoup d'un jeu à l'autre pour les deux
méthodes, ce qui montre que la coupe par modularité est instable sur ces données.


### Lieux de travail InVS13 et InVS15 (repère service × jour)

L'article n'a pas de vérité terrain pour ces deux jeux. Le service de chaque
personne (métadonnées SocioPatterns) sert ici de repère, comme la classe pour les
lycées : InVS13 = 5 services × 10 jours = 50 communautés, InVS15 = 12 × 10 = 120.

| méthode | F̃1_LS InVS13 | nb | F̃1_LS InVS15 | nb |
|---|---|---|---|---|
| Louvain sur le graphe de la piste A | **0,201** | 33 | **0,175** | 29 |
| Ricci par snapshots (1 h) | 0,129 | 877 | 0,132 | 2076 |
| piste B | 0,127 | 91 | 0,125 | 170 |
| piste A | 0,098 | 20 | 0,102 | 15 |
| LSFALO | 0,046 | 86 | 0,027 | 90 |
| LSCPM (k choisi par Q) | 0,021 | 7 | 0,013 | 40 |
| Ricci sur le graphe agrégé | 0,009 | 4 | 0,008 | 3 |

NMI_LS vaut 0 pour toutes les méthodes : cette version de la NMI (celle de
l'article, validée plus haut) est ramenée à 0 quand les communautés trouvées sont
très éloignées du repère. Les NMI et ARI « partition » ne sont pas utilisables
ici : LSCPM obtient 0,65 même quand il ne trouve aucune communauté, parce que ces
mesures sont dominées par les états non affectés.

Lecture : comme sur les lycées, toutes les méthodes restent loin du repère. La
piste B obtient un meilleur score que la piste A, et Louvain reste le meilleur. Le service est
sans doute un repère moins fidèle que la classe : des collègues de services
différents se croisent beaucoup.

### Comparaison avec LAGO (Brabant, Bonifati, Cazabet 2025)

LAGO (arXiv:2510.00741, bibliothèque `dcd-lago` 1.2.1) optimise la modularité
longitudinale directement sur un flot de liens instantanés : c'est la méthode
publiée la plus proche de notre cadre. Réglages : `lex="MM"`, raffinement
`STEM`, lissage ω = 2 sur Mosaic et ω = 15 sur SocioPatterns (comme dans leur
article). LAGO veut des temps entiers : pas de 1 sur les instances de Martin,
0,1 sur les nôtres, 20 s sur SocioPatterns ; les liens devenus identiques après
arrondi sont fusionnés. Script : `experiences/lago_comparaison.py`, résultats :
`resultats/piste_b/lago_*.csv`.

Instances de Martin (F̃1_LS moyen sur 10 runs ; Louvain sur le graphe de la
piste A ajouté, `resultats/piste_b/louvain_martin.csv`) :

| ϕ | piste A | piste B (base) | piste B (`coupe="auto"`) | Louvain | LAGO ω = 2 | **LAGO ω = 10** | LSCPM (Δ = 2,1) | tout en un |
|---|---|---|---|---|---|---|---|---|
| 0,1 | 0,316 | 0,567 | 0,753 | 0,427 | 0,208 | **0,882** | 0,607 | 0,085 |
| 0,2 | 0,326 | 0,651 | 0,906 | 0,319 | 0,086 | **0,935** | 0,567 | 0,106 |
| 0,3 | 0,120 | 0,608 | 0,637 | 0,194 | 0,109 | **0,943** | 0,346 | 0,128 |
| 0,4 | 0,134 | 0,527 | 0,527 | 0,160 | 0,261 | **0,913** | 0,117 | 0,141 |
| 0,5 | 0,100 | 0,326 | 0,326 | 0,128 | 0,239 | **0,636** | 0,044 | 0,157 |
| 0,6 | 0,092 | 0,275 | 0,275 | 0,110 | 0,307 | **0,566** | 0,026 | 0,166 |
| 0,7 | 0,089 | 0,194 | 0,194 | 0,093 | 0,210 | **0,348** | 0,015 | 0,192 |
| 0,8 | 0,075 | 0,154 | 0,149 | 0,075 | 0,136 | **0,213** | 0,008 | 0,237 |
| 0,9 | 0,091 | 0,106 | 0,102 | 0,069 | 0,114 | **0,136** | 0,005 | 0,227 |
| moyenne | 0,149 | 0,379 | 0,430 | 0,175 | 0,186 | **0,619** | 0,193 | 0,160 |

Louvain, qui est le meilleur sur données réelles, n'obtient ici que 0,175 sur le
même graphe espace-temps que la piste A : sur le banc de l'article, la courbure
de la piste B apporte bien quelque chose par rapport à un simple découpage par
modularité.

(la colonne `coupe="auto"` est calculée à partir des résultats de la base et de la
coupe directe, en appliquant la règle du seuil −0,545 ; pour les runs 1 à 3, qui
ont servi à fixer le seuil, elle est donc un peu optimiste)

Nos instances : en partition, LAGO obtient 0,440 (25,8 communautés), au niveau de
la piste B (0,414, ou 0,435 avec `coupe="auto"`) et derrière la piste A (0,522) et
Louvain (0,513). En chevauchement, LAGO obtient 0,203 avec plus de 100
communautés, le plus bas de toutes les méthodes (piste B : 0,289 ; réponse
triviale : 0,416). Sur HSD11, LAGO obtient 0,250 (22 communautés), juste devant la
piste A (0,243) et la piste B (0,206). Tableau complet sur les données réelles
ci-dessous.

**Sensibilité de LAGO à son lissage ω** (`resultats/piste_b/lago_*_omega.csv`).
ω se compte en pas de temps ; le réglage par défaut (ω = 2) était trop faible pour
ces bancs. F̃1_LS moyen :

| banc | ω = 2 | ω = 10 | ω = 50 | ω = 200 |
|---|---|---|---|---|
| instances de Martin | 0,186 | **0,619** | **0,619** | **0,619** |
| nos instances, partition | 0,440 | **0,547** | 0,464 | 0,464 |
| nos instances, chevauchement | 0,203 | 0,357 | **0,458** | **0,458** |

| jeu réel (pas de 20 s) | ω = 3 (1 min) | ω = 15 (5 min) | ω = 45 | ω = 180 (1 h) |
|---|---|---|---|---|
| HSD11 | 0,243 | **0,250** | 0,171 | 0,078 |
| HSD12 | **0,272** | 0,170 | 0,090 | 0,026 |
| HSD13 | 0,402 | **0,428** | 0,168 | 0,078 |
| InVS13 | **0,144** | 0,049 | 0,008 | 0,008 |
| InVS15 | **0,226** | 0,112 | 0,039 | 0,014 |
| moyenne | **0,257** | 0,202 | 0,095 | 0,041 |

Lecture, qui **corrige la conclusion précédente** :

* bien réglé, **LAGO est la meilleure méthode sur le banc de l'article** :
  0,62 en moyenne avec ω ≥ 10 (résultat stable de 10 à 200), contre 0,38 pour la
  piste B (0,43 avec `coupe="auto"`). Il retrouve presque parfaitement les
  communautés jusqu'à ϕ = 0,4 (0,88 à 0,94) et reste devant à tous les ϕ ;
* sur nos instances, LAGO bien réglé obtient aussi le meilleur score : 0,55 en partition
  (piste A 0,52) et 0,46 avec chevauchement, seule méthode au-dessus de la
  réponse triviale (0,42) ;
* sur données réelles, LAGO avec ω = 3 obtient 0,26 en moyenne, au niveau de
  Louvain (0,28) ; les pistes A et B restent derrière (0,16 et 0,15) ;
* sur le banc de l'article, la piste B reste nettement devant la piste A,
  Louvain et LSCPM : la courbure espace-temps améliore bien la piste A, sans atteindre
  le niveau de la méthode publiée de référence.

Équité du réglage : ω a été choisi parmi quatre valeurs en regardant la vérité
terrain, ce qui avantage un peu LAGO. Sur les instances de Martin, le résultat
est le même pour ω = 10, 50 et 200, donc il ne dépend pas de ce choix. Les
réglages des pistes A et B ont été fixés une fois pour toutes (ablation sur nos
instances seulement).

### Données réelles : toutes les méthodes (F̃1_LS, Δ = 600 s)

Repère : classe × jour pour les lycées, service × jour pour les lieux de travail.

| méthode | HSD11 | HSD12 | HSD13 | InVS13 | InVS15 | moyenne |
|---|---|---|---|---|---|---|
| Louvain sur le graphe de la piste A | **0,331** | **0,302** | 0,370 | **0,201** | **0,175** | **0,276** |
| LAGO (ω = 3) | 0,243 | 0,272 | **0,402** | 0,144 | **0,226** | 0,257 |
| LAGO (ω = 15) | 0,250 | 0,170 | **0,427** | 0,049 | 0,112 | 0,202 |
| piste A | 0,243 | 0,120 | 0,225 | 0,098 | 0,102 | 0,158 |
| piste B | 0,206 | 0,161 | 0,126 | 0,127 | 0,125 | 0,149 |
| LSFALO | 0,043 | 0,025 | 0,032 | 0,046 | 0,027 | 0,035 |
| LSCPM (k choisi par Q) | 0,029 | 0,014 | 0,017 | 0,021 | 0,013 | 0,019 |

(toutes ces valeurs sont confirmées par la relance complète sur le serveur, voir
plus bas ; elles viennent de `resultats/sociopatterns/`, `resultats/piste_b/hsd1*_piste_A_B.csv`,
`resultats/piste_b/invs1*_toutes_methodes.csv` et `resultats/piste_b/lago_reels.csv`)

Lecture : sur données réelles, Louvain appliqué au graphe espace-temps de la
piste A est le meilleur en moyenne (0,276), suivi de près par LAGO avec ω = 3
(0,26), meilleur sur InVS15 ; LAGO avec ω = 15 est le meilleur sur HSD13. Les pistes
A et B sont au même niveau entre elles, devant LSFALO et LSCPM mais derrière
Louvain et LAGO. Sur ces données, l'apport de la courbure de Ricci n'apparaît pas :
le graphe espace-temps construit pour la piste A est en revanche une bonne base,
puisque Louvain l'exploite mieux que toutes les autres méthodes.

## Bilan d'ensemble

(seuil de coupe des pistes A et B : modularité de Newman du graphe événementiel ;
la version avec la modularité longitudinale commune à toutes les méthodes est en
cours de calcul)

| banc | meilleure méthode | piste B |
|---|---|---|
| instances de l'article (Martin) | **LAGO bien réglé** (0,62) | 2e (0,38 ; 0,43 avec `coupe="auto"`), devant piste A, Louvain, LSCPM |
| nos instances, partition | LAGO ω = 10 (0,55), puis piste A (0,52) et Louvain (0,51) | 0,41 (0,44 avec `coupe="auto"`) |
| nos instances, chevauchement | LAGO ω = 50 (0,46), seul au-dessus de la réponse triviale (0,42) | 0,29 |
| données réelles | Louvain (0,28), LAGO ω = 3 (0,26) | 0,15, au niveau de la piste A ; `coupe="auto"` y fait pire (0,07) |

En une phrase : la géométrie espace-temps de la piste B améliore nettement la
piste A sur le banc de l'article, mais LAGO, une fois son lissage réglé, reste la
meilleure méthode sur les bancs synthétiques, et LAGO comme Louvain font mieux
que les deux pistes sur données réelles.

## Relance complète sur le serveur et temps de calcul

Toutes les expériences ont été relancées sur le serveur de calcul (8 cœurs, 25 Go)
avec `tout_relancer.sh` : 46 calculs en parallèle, puis un échantillon relancé un
calcul à la fois pour mesurer les durées. Résultats : `resultats/serveur_complet/`.

**Reproductibilité.** Les scores obtenus sont identiques à ceux des tableaux
ci-dessus (pistes A et B, Louvain, LSCPM, LAGO, variantes, sur tous les bancs).
Seule différence : Louvain sur HSD11 donne 0,331, la valeur 0,341 citée plus tôt
venant d'une exécution antérieure ; le tableau des données réelles est corrigé.

**Temps de calcul, un calcul à la fois** (`resultats/serveur_complet/chronometrage/`) :

| méthode | instance de Martin (moyenne de 4) | une de nos instances (partition) | HSD11 (lycée, 4 jours) |
|---|---|---|---|
| Louvain sur le graphe de la piste A | 0,1 s | 0,04 s | 0,6 s |
| LSCPM (k choisi par Q) | – | 0,5 s | 1,2 s |
| LSFALO | – | 0,6 s | 78 s |
| LAGO | ≈ 1 s* | 1,9 s | 69 s |
| Ricci sur le graphe agrégé | – | 1,6 s | 64 s |
| Ricci par snapshots | – | 2,6 s | 65 s |
| piste B, coupe directe | ≈ 1 s* | 2,6 s | – |
| piste B | 4,5 s | 5,7 s | 145 s |
| piste A | 18,6 s | 15,6 s | 402 s |

\* mesuré pendant la phase en parallèle (LAGO : 0,7 s par instance de Martin ;
coupe directe : 3 s lors des tests de variantes).

Lecture : les deux pistes sont les méthodes les plus lentes, parce qu'elles
résolvent un transport optimal par arête à chaque itération du flot. La piste B
est 2,5 à 4 fois plus rapide que la piste A (ses mesures, calculées une seule
fois, ont un support plus petit), et sa coupe directe sans flot l'est encore
davantage. Louvain et LSCPM restent sous la seconde. Les durées citées plus haut
dans ce document (jusqu'à plusieurs minutes par instance) étaient mesurées avec
plusieurs calculs en même temps, parfois sur une machine moins puissante : elles
surestiment les temps réels.

## Critère commun : la modularité longitudinale (résultats partiels)

Demande de l'encadrant : toutes les méthodes font leurs choix avec la même
modularité longitudinale (Brabant et al. 2025), avec le même lissage ω_L
(`experiences/modularite_commune.py`). Pistes A et B : seuil de coupe qui
maximise cette modularité (au lieu de la modularité de Newman du graphe
événementiel). LSCPM : k et Δ choisis par cette modularité. LAGO : lancé avec le
même ω_L. Les pistes A et B gardent leur distance d'origine (piste A :
c_S + λ'|Δt|, λ' = 1/δ). Résultats : `resultats/modularite_commune/`.

HSD12 et HSD13 manquent : une erreur d'origine des temps (corrigée dans le
commit 3d4e01d) rendait la modularité incalculable sur ces deux jeux ; ils sont
en cours de relance.

### Instances de l'article (90 instances, F̃1_LS moyen)

| méthode | ω_L = 2 | ω_L = 10 | ω_L = 50 | rappel : règle de Newman |
|---|---|---|---|---|
| piste A | 0,502 | 0,632 | **0,645** | 0,149 |
| piste B | **0,556** | 0,613 | **0,646** | 0,379 |
| LAGO | 0,186 | 0,619 | 0,619 | – |
| LSCPM | 0,018 | 0,010 | 0,008 | 0,193 (k par Q_CM, Δ = 2,1) |
| *réponse triviale* | *0,160* | | | |

Par ϕ (ω_L = 50) :

| ϕ | 0,1 | 0,2 | 0,3 | 0,4 | 0,5 | 0,6 | 0,7 | 0,8 | 0,9 |
|---|---|---|---|---|---|---|---|---|---|
| piste A | 0,819 | 0,926 | 0,916 | 0,811 | 0,717 | 0,586 | **0,448** | **0,386** | **0,198** |
| piste B | 0,784 | **0,944** | **0,965** | 0,909 | **0,787** | **0,611** | 0,405 | 0,247 | 0,160 |
| LAGO | **0,882** | 0,935 | 0,943 | **0,909** | 0,626 | 0,579 | 0,347 | 0,216 | 0,138 |

### Nos instances (5 graines, F̃1_LS moyen)

| méthode | partition ω_L = 2 | 10 | 50 | chevauchement ω_L = 2 | 10 | 50 |
|---|---|---|---|---|---|---|
| piste A | **0,578** | **0,549** | 0,335 | 0,175 | 0,378 | 0,456 |
| piste B | 0,399 | 0,412 | 0,360 | **0,321** | **0,391** | 0,419 |
| LAGO | 0,440 | 0,547 | **0,464** | 0,203 | 0,357 | **0,458** |
| LSCPM | 0,073 | 0,016 | 0,016 | 0,137 | 0,070 | 0,020 |

(réponse triviale : 0,247 en partition, 0,416 avec chevauchement ; à ω_L = 50
avec chevauchement, la piste A et LAGO ne rendent qu'une communauté)

### Données réelles disponibles (F̃1_LS)

| méthode | HSD11 ω_L = 3 | InVS13 | InVS15 | HSD11 ω_L = 15 | InVS13 | InVS15 |
|---|---|---|---|---|---|---|
| piste A | 0,167 | 0,038 | 0,020 | 0,054 | 0,038 | 0,020 |
| piste B | 0,044 | 0,037 | 0,021 | 0,044 | 0,038 | 0,020 |
| LAGO | **0,300** | 0,037 | **0,079** | 0,068 | 0,008 | 0,018 |
| LSCPM | 0,084 | **0,050** | 0,063 | **0,084** | **0,050** | 0,013 |

### Lecture

* **Le choix du seuil comptait plus que la formule de courbure.** Avec la
  modularité longitudinale, la piste A passe de 0,15 à 0,50-0,65 sur les
  instances de l'article et ne découpe plus en 15 à 37 morceaux (2 à 9
  communautés). La piste B passe de 0,38 à 0,56-0,65. Le défaut principal
  relevé jusqu'ici (le morcellement de la piste A) venait donc de la modularité
  de Newman du graphe événementiel, et non de la courbure.
* **Avec un critère commun, les pistes A et B rejoignent LAGO** sur les instances
  de l'article (0,645 et 0,646 contre 0,619 à ω_L = 50) : la piste B obtient un
  score au moins égal à celui de LAGO sur 77 % des instances. Avec ω_L = 2, LAGO
  reste à 0,19 alors que les deux pistes dépassent 0,50 : à lissage faible, la
  sélection par modularité longitudinale réussit mieux aux pistes qu'à LAGO.
* **LSCPM s'effondre avec ce critère** (0,01 à 0,02) : la modularité
  longitudinale lui fait choisir des Δ et des k qui donnent de très petites
  communautés.
* **Sur les données réelles disponibles, rien ne change** : les deux pistes
  restent faibles (elles rendent de 1 à 17 communautés pour 12 à 120 repères) et
  LAGO est le meilleur sur HSD11 avec ω_L = 3.
* **La modularité longitudinale obtenue n'est pas alignée avec la vérité
  terrain** : LAGO a toujours la valeur la plus haute (il l'optimise), alors que
  les pistes ont un meilleur F̃1_LS sur une partie des instances. Elle reste un
  critère de sélection, pas une mesure de qualité.
* **ω_L pèse beaucoup** sur tous les résultats (par exemple LAGO : 0,19 à 0,62),
  et il n'existe pas de règle pour le fixer sans vérité terrain : les trois
  valeurs sont rapportées plutôt que la meilleure.


## Critère Q_LS^CM et analyse de la coupe

Toutes les méthodes choisissent leur paramètre avec Q_LS^CM (modularité de
l'article de Martin, sans lissage) : seuil des pistes A et B, couple (k, Δ) de
LSCPM, lissage ω de LAGO (parmi 2, 10, 50, pour chaque instance). LAGO garde
l'espérance MM, sa bibliothèque refusant l'espérance CM.

### Résultats principaux (F̃1_LS / NMI_LS)

| banc | piste A | piste B | LAGO | LSCPM |
|---|---|---|---|---|
| Mosaic-100, toutes (90) | 0,649 / 0,003 | 0,649 / 0,014 | 0,616 / 0,067 | 0,192 / 0,015 |
| Mosaic-100, ≥ 2 communautés de ≥ 3 nœuds (27) | 0,477 / 0,008 | 0,478 / 0,046 | 0,590 / 0,223 | 0,115 / 0,014 |
| Mosaic-100b, 50 % de blocs vides (90) | 0,393 / 0,083 | 0,395 / 0,097 | 0,398 / 0,112 | 0,022 / 0,002 |
| Mosaic-60, partition / chevauchement | 0,335 / 0,323 | 0,346 / 0,416 | 0,464 / 0,458 | 0,049 / 0,168 |

Sur Mosaic-100, les pistes sont devant pour φ ≥ 0,5, à égalité de 0,2 à 0,4 et
derrière LAGO à φ = 0,1. Leur avantage moyen vient des instances à une seule
communauté ; sur les instances filtrées, LAGO est devant. Données :
`resultats/qcm/`, `resultats/gen/`.

### Pourquoi les pistes fusionnent

* La Q_LS^CM trouvée suit celle de la vérité terrain jusqu'à φ = 0,4, puis la
  dépasse alors que le F̃1 baisse.
* En fonction du seuil, Q_LS^CM forme un plateau et atteint son maximum au seuil
  où tout fusionne en une seule communauté (0,4 à 0,5, alors que Newman donnerait
  0) : figure `resultats/distribution/communautes_selon_seuil.png`.
* Après le flot, les longueurs ne présentent pas de trou net entre liens à garder
  et liens à couper : `resultats/distribution/seuils_quantiles_grille.png`.
* Sur les jeux réels, la référence classe × jour a une Q_LS^CM de 0,01 à 0,06,
  contre 0,22 à 0,82 pour les communautés trouvées par les pistes.

### Variantes testées (sans gain)

* Recherche du seuil par grille (0,1…1 puis pas de 0,01) : mêmes résultats,
  25 à 28 essais au lieu de 40, 7 à 22 % plus rapide (`resultats/grille/`).
* Forme de la distance de la piste A : d1 = λ c_S + (1 − λ)|Δt|/|T| et
  d2 = λ c_S + (1 − λ)|Δt|, λ de 0,1 à 0,9, c_S ∈ {0,5 ; 2}, sur HSD11 et InVS13 :
  F̃1 de 0,004 à 0,056, contre 0,243 et 0,098 avec la forme d'origine et la règle
  de Newman (`resultats/lambda/`).
* Au moins deux communautés imposées (`--min-comm 2`) : NMI en hausse (0,116
  pour la piste B sur Mosaic-100b), F̃1 en baisse (`resultats/min2/`).

### Accélération du transport optimal (`--optim`)

Mêmes communautés et même F̃1 dans toutes les combinaisons
(`resultats/optim/`). Meilleures combinaisons : piste A, départ à chaud +
distances (× 2,8 sur Mosaic-100, × 2,7 sur InVS13, × 1,9 sur HSD11) ; piste B,
départ à chaud + formule directe (× 2,0, × 2,4, × 1,4). Le recalcul paresseux
n'apporte rien : le flot modifie presque toutes les longueurs à chaque itération.
