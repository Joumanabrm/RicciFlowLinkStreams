# Piste A : note de formalisation

Ce document répond aux deux premiers livrables du sujet : distinguer le temps
physique du temps d'itération du flot, et définir précisément le voisinage, la
distance et la mesure locale retenus. Les notations suivent l'article de
M. Waffo Kemgne et al. (*Dynamic Communities in LS: A FCA-Based Method and a New
Benchmark*) : link stream L = (V, T, E), nœud temporel (u, t), communauté
C = {(u, I_u)} ⊆ V × T.

## 1. Deux temps différents

| symbole | nature | rôle |
|---|---|---|
| t ∈ T | temps physique du link stream | date des interactions ; fixe |
| r ∈ {0, 1, …, R} | itération du flot de Ricci | fait évoluer les poids w_r(e) ; artificiel |

Le flot ne change ni les sommets (u, t) ni leur ordre temporel : il ne modifie
que les longueurs des arêtes. Dans le code, `t` n'apparaît que dans
`graphe_evenementiel.py` (construction) et `chirurgie.py` (reconstruction des
intervalles), et `r` seulement dans `flot.py` (`historique[r]`).

## 2. Graphe événementiel augmenté G_λ

**Sommets : les états temporels (u, t).** Trois représentations finies sont
implémentées (paramètre `representation`) :

| représentation | un état (u, t) existe… | intervalle représenté | usage |
|---|---|---|---|
| `instants` | pour chaque instant de début ou de fin d'un lien (quel qu'il soit) où u est actif | [t, t] | petits exemples (mode du dépôt d'origine) |
| `segments` | pour chaque intervalle maximal où le voisinage instantané N_t(u) est constant et non vide | [a, b) | link streams intervalles (Mosaic après Δ-transformation) |
| `cases` (résolution δ) | pour chaque case [kδ, (k+1)δ) où u interagit au moins une fois | [kδ, (k+1)δ) | link streams instantanés à temps continus (Mosaic) |

La représentation `segments` correspond à la phrase du sujet : « les instants de
début et de fin des liens, ainsi que les changements de voisinage, fournissent une
représentation finie des états ». Si tous les liens sont actifs sur tout T, chaque
nœud a un seul état et G_λ est exactement le graphe statique (test
`test_reduction_au_cas_statique`, courbures identiques au cas statique).

La représentation `cases` n'est pas une suite de snapshots : les nœuds ne sont
pas agrégés, les cases vides ne créent aucun état et les états d'un même nœud
restent reliés par la persistance. δ est la « résolution événementielle » de la
liste d'ablation du sujet. Quand δ → 0, on retrouve `instants`.

**Arêtes et distance.**

* interaction : (u, t) — (v, t′) si u et v sont liés pendant le recouvrement des
  deux intervalles (t = t′ en `instants` et `cases`), longueur c_S = 1 ;
* persistance : (u, t_i) — (u, t_{i+1}) entre deux états successifs de u,
  longueur λ (t_{i+1} − t_i).

Cela réalise d_λ((u,t),(v,t′)) = c_S((u,t),(v,t′)) + λ |t′ − t| du sujet, avec c_S
nul entre deux états d'un même nœud. Changer l'échelle du temps par un facteur s
et diviser λ par s ne change pas G_λ (test `test_changement_d_echelle`). Une
translation du temps non plus (test `test_translation_du_temps`).

## 3. Mesure locale et courbure (itération r)

Pour un état x de G_λ, de voisins N(x) :

  μ_x = α δ_x + (1 − α) Σ_{y ∈ N(x)} exp(−w_r(x,y)^p) δ_y / Z_x

(Ni et al. 2019). Avec p = 0, la masse est répartie uniformément entre les
voisins (réglage du dépôt d'origine). Avec p = 2 (réglage par défaut de
GraphRicciCurvature), les voisins éloignés reçoivent moins de masse.

  κ_r(x, y) = 1 − W_1(μ_x, μ_y) / d_r(x, y),

où d_r est la distance de plus court chemin dans G_λ pondéré par w_r, et W_1 le
transport optimal (programme linéaire). Le transport n'utilise que des paires
(a, b), avec a voisin de x et b voisin de y. Comme
d(a,b) ≤ w(a,x) + w(x,y) + w(y,b), un Dijkstra borné par cette quantité donne les
distances exactes, sans calculer toutes les paires (test d'équivalence
`test_courbure_locale_egale_courbure_toutes_paires`).

## 4. Flot, normalisation, chirurgie

  w_{r+1}(e) = (1 − η κ_r(e)) d_r(e), puis normalisation Σ_e w_{r+1}(e) = Σ_e w_0(e).

Arrêt après R itérations, ou quand max_e |w_{r+1}(e) − w_r(e)| < tolérance.

Chirurgie : on coupe les arêtes de poids > s. Trois règles sont implémentées :
`modularite` (s maximisant la modularité de la coupe, comme Ni et al. ; aucune
vérité terrain), `ecart_type` (moyenne + 3σ) et `quantile`. Chaque composante
connexe de G_λ coupé qui contient au moins deux nœuds distincts devient une
communauté. Pour chaque nœud u, les états successifs encore reliés par leur arête
de persistance sont fusionnés en un intervalle de I_u. Le résultat est donc
C = {(u, I_u)}, une communauté au sens de la définition 7.b de l'article.

## 5. Choix par défaut sur Mosaic (et pourquoi)

| paramètre | valeur | justification |
|---|---|---|
| représentation | `cases`, δ = 3 | Mosaic produit des instants continus tous distincts. En `instants`, chaque interaction donne deux états presque isolés : il n'y a pas de triangle, donc la courbure ne voit pas les groupes. Avec δ = 1, chaque case contient environ une interaction par communauté. |
| λ | 1/δ | la persistance entre deux cases voisines a la même longueur (1) qu'une interaction |
| p | 2 | gain net observé (ARI 0,43 → 0,59 à δ = 2) ; même choix que GraphRicciCurvature |
| α, η, R | 0,5 ; 1 ; 15 | Ni et al. ; le flot est presque stable après 15 itérations |
| règle | `modularite` | la règle 3σ du dépôt d'origine ne coupe presque rien sur Mosaic (1 seule communauté détectée) |

Le script `experiences/mosaic_piste_a.py --ablation` mesure la sensibilité à δ,
λ, p et à la règle de chirurgie.

## 6. Évaluation (article, section 5)

* **F̃1_LS** (`f1_ls`) : moyenne de α et β, où chaque communauté est associée à sa
  meilleure correspondante, avec des volumes temporels |C|_T. Les chevauchements
  et la fragmentation sont admis. Le F1 « un pour un » (algorithme hongrois) du
  dépôt d'origine est conservé (`f1_1a1`).
* **NMI_LS^max** (`nmi_ls`) : LFK + McDaid en volumes temporels continus. L'univers
  W est pris global (union de toutes les appartenances des deux couvertures).
* **Q_LS^CM** (`q_cm`) : modularité « random-degree, co-membership ». Elle demande
  des liens de durée > 0 : on l'évalue sur la Δ-transformation (Δ = 1) du flot
  Mosaic. Deux remarques à discuter avec Martin :
  1. la somme de l'article porte sur u ≠ v, donc le cas statique redonne
     Newman-Girvan à ses termes diagonaux près, et non exactement (test
     `test_modularite_cm_se_reduit_a_newman_girvan`) ;
  2. O_u y compte toutes les communautés contenant u, à n'importe quel moment. Un
     nœud qui *change* de communauté au cours du temps est alors pénalisé comme
     un nœud qui *chevauche* : sur Mosaic sans chevauchement, la vérité terrain
     obtient Q ≈ 0,09, et un graphe agrégé à 2 communautés obtient Q ≈ 0,5. La
     variante `q_cm_locale` ne compte que les appartenances simultanées
     (O_u(C) = 1 pour une partition de V × T) ; la vérité terrain remonte alors à
     ≈ 0,6.
* **ARI / NMI de partition** : calculés tranche par tranche, pondérés par la durée,
  seulement quand aucune des deux couvertures ne se chevauche.
* **Plafond observable** : la vérité terrain restreinte, pour chaque membre, à la
  période entre sa première et sa dernière interaction avec la communauté. Un
  membre qui n'interagit jamais est invisible pour toute méthode fondée sur les
  interactions, et ce plafond borne ce qu'on peut espérer.
