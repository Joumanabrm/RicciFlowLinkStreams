
"""
Evaluation des communautes temporelles (repris de Metriques.py, depot
Link_Stream_Community), complete pour les communautes chevauchantes de
l'Overlapping Mosaic Benchmark :

- f1_temporel        : appariement 1-1 (hongrois), volumes en temps continu ;
- f1_moyen           : F1 moyen par meilleur appariement, dans les deux sens
                       (accepte chevauchement et fragmentation) ;
- onmi_temporelle    : NMI chevauchante (McDaid et al. 2011) sur V x T
                       discretise uniquement pour l'evaluation ;
- ari / nmi          : partitions sans chevauchement uniquement.

Les fonctions principales comparent :
- les communautes detectees
- les communautes de reference

Les intervalles sont interpretes comme du temps continu.
"""

from scipy.optimize import linear_sum_assignment
from sklearn.metrics import (
    adjusted_rand_score,
    normalized_mutual_info_score
)


# ============================================================
# 1. OUTILS DE MANIPULATION DES INTERVALLES
# ============================================================

def fusionner_intervalles(intervalles):
    """
    Fusionne les intervalles qui se chevauchent
    ou qui se touchent.

    Exemple :
    [(1, 3), (2, 5), (7, 9)] -> [(1, 5), (7, 9)]
    """

    if not intervalles:
        return []

    intervalles = sorted(intervalles)
    resultat = [list(intervalles[0])]

    for debut, fin in intervalles[1:]:

        if debut <= resultat[-1][1]:
            resultat[-1][1] = max(resultat[-1][1], fin)

        else:
            resultat.append([debut, fin])

    return [tuple(i) for i in resultat]


def duree_intervalles(intervalles):
    """
    Calcule la duree totale d'un ensemble d'intervalles.
    Les chevauchements ne sont comptes qu'une fois.
    """

    intervalles = fusionner_intervalles(intervalles)

    return sum(fin - debut for debut, fin in intervalles)


def intersection_intervalles(A, B):
    """
    Calcule la duree de l'intersection de deux ensembles
    d'intervalles.
    """

    A = fusionner_intervalles(A)
    B = fusionner_intervalles(B)

    i = 0
    j = 0
    total = 0

    while i < len(A) and j < len(B):

        debut = max(A[i][0], B[j][0])
        fin = min(A[i][1], B[j][1])

        if debut < fin:
            total += fin - debut

        if A[i][1] < B[j][1]:
            i += 1
        else:
            j += 1

    return total


def union_intervalles(A, B):
    """
    Calcule la duree de l'union de deux ensembles
    d'intervalles.
    """

    return (
        duree_intervalles(A)
        + duree_intervalles(B)
        - intersection_intervalles(A, B)
    )


# ============================================================
# 2. COMPARAISON DE DEUX COMMUNAUTES
# ============================================================

def intersection_communautes(C1, C2):
    """
    Mesure le temps pendant lequel les memes noeuds
    appartiennent simultanement a C1 et C2.
    """

    total = 0

    noeuds = set(C1.membres) & set(C2.membres)

    for u in noeuds:

        total += intersection_intervalles(
            C1.membres[u],
            C2.membres[u]
        )

    return total


def union_communautes(C1, C2):
    """
    Mesure le volume temporel de l'union de deux communautes.

    Le volume correspond a la somme des durees
    d'appartenance des noeuds.
    """

    total = 0

    noeuds = set(C1.membres) | set(C2.membres)

    for u in noeuds:

        A = C1.membres.get(u, [])
        B = C2.membres.get(u, [])

        total += union_intervalles(A, B)

    return total


def similarite_communautes(C1, C2):
    """
    Jaccard temporel entre deux communautes.
    """

    inter = intersection_communautes(C1, C2)
    union = union_communautes(C1, C2)

    if union == 0:
        return 0.0

    return inter / union


# ============================================================
# 3. APPARIEMENT DES COMMUNAUTES
# ============================================================

def apparier_communautes(detectees, reference):
    """
    Appar ie les communautes detectees aux communautes
    de reference avec l'algorithme hongrois.

    L'objectif est de maximiser le recouvrement temporel.

    Retourne :
    - les paires de communautes appariees
    - la matrice des intersections temporelles
    """

    n = len(detectees)
    m = len(reference)

    if n == 0 or m == 0:
        return [], []

    matrice = [
        [
            intersection_communautes(detectees[i], reference[j])
            for j in range(m)
        ]
        for i in range(n)
    ]

    lignes, colonnes = linear_sum_assignment(
        [
            [-valeur for valeur in ligne]
            for ligne in matrice
        ]
    )

    paires = [
        (detectees[i], reference[j])
        for i, j in zip(lignes, colonnes)
    ]

    return paires, matrice


# ============================================================
# 4. PRECISION, RAPPEL ET F1 TEMPORELS
# ============================================================

def f1_temporel(detectees, reference):
    """
    Calcule la precision, le rappel et le F1 temporels.

    detectees : liste des communautes obtenues
    reference : liste des communautes reelles

    Les communautes sont appariees une a une afin de
    maximiser leur intersection temporelle.

    Retourne un dictionnaire.
    """

    if not detectees and not reference:
        return {
            "precision": 1.0,
            "rappel": 1.0,
            "f1": 1.0
        }

    # Volume temporel total detecte
    volume_detecte = sum(
        duree_intervalles(intervalles)
        for C in detectees
        for intervalles in C.membres.values()
    )

    # Volume temporel total de reference
    volume_reference = sum(
        duree_intervalles(intervalles)
        for C in reference
        for intervalles in C.membres.values()
    )

    # Appariement optimal
    paires, matrice = apparier_communautes(
        detectees,
        reference
    )

    intersection = sum(
        intersection_communautes(C1, C2)
        for C1, C2 in paires
    )

    if volume_detecte == 0:
        precision = 1.0 if volume_reference == 0 else 0.0
    else:
        precision = intersection / volume_detecte

    if volume_reference == 0:
        rappel = 1.0 if volume_detecte == 0 else 0.0
    else:
        rappel = intersection / volume_reference

    if precision + rappel == 0:
        f1 = 0.0
    else:
        f1 = (
            2 * precision * rappel
            / (precision + rappel)
        )

    return {
        "precision": precision,
        "rappel": rappel,
        "f1": f1
    }


# ============================================================
# 5. OUTILS POUR ARI ET NMI TEMPORELS
# ============================================================

def etiquettes_a(communautes, noeuds, t):
    """
    Attribue une etiquette a chaque noeud a l'instant t.

    0 signifie qu'aucune communaute ne contient le noeud.

    Attention :
    ARI et NMI classiques necessitent une partition
    non chevauchante.
    """

    etiquettes = []

    for u in noeuds:

        presentes = [
            C.id
            for C in communautes
            if C.contient(u, t)
        ]

        if len(presentes) > 1:
            raise ValueError(
                "ARI/NMI classiques : chevauchement detecte "
                f"pour le noeud {u} a t={t}. "
                "Utiliser une metrique adaptee au chevauchement."
            )

        if len(presentes) == 0:
            etiquettes.append(0)
        else:
            etiquettes.append(presentes[0])

    return etiquettes


def scores_temporels(detectees, reference):
    """
    Calcule l'ARI et la NMI a chaque intervalle temporel
    elementaire, puis effectue une moyenne ponderee
    par la duree.

    Les bornes des intervalles definissent les segments
    sur lesquels les appartenances restent constantes.
    """

    noeuds = sorted(
        set(
            u
            for C in detectees + reference
            for u in C.membres
        ),
        key=str
    )

    if not noeuds:
        return {"ari": 1.0, "nmi": 1.0}

    bornes = set()

    for C in detectees + reference:
        for intervalles in C.membres.values():
            for debut, fin in intervalles:
                bornes.add(debut)
                bornes.add(fin)

    bornes = sorted(bornes)

    if len(bornes) < 2:
        return {"ari": float("nan"), "nmi": float("nan")}

    ari_total = 0.0
    nmi_total = 0.0
    duree_totale = 0.0

    for i in range(len(bornes) - 1):

        debut = bornes[i]
        fin = bornes[i + 1]

        if fin <= debut:
            continue

        milieu = (debut + fin) / 2
        duree = fin - debut

        labels_detectes = etiquettes_a(
            detectees, noeuds, milieu
        )

        labels_reference = etiquettes_a(
            reference, noeuds, milieu
        )

        ari = adjusted_rand_score(
            labels_reference,
            labels_detectes
        )

        nmi = normalized_mutual_info_score(
            labels_reference,
            labels_detectes
        )

        ari_total += ari * duree
        nmi_total += nmi * duree
        duree_totale += duree

    if duree_totale == 0:
        return {"ari": float("nan"), "nmi": float("nan")}

    return {
        "ari": ari_total / duree_totale,
        "nmi": nmi_total / duree_totale
    }


def ari_temporel(detectees, reference):
    """Adjusted Rand Index temporel pondere par la duree."""

    return scores_temporels(
        detectees, reference
    )["ari"]


def nmi_temporelle(detectees, reference):
    """Normalized Mutual Information temporelle ponderee."""

    return scores_temporels(
        detectees, reference
    )["nmi"]


# ============================================================
# 6. AFFICHAGE DES RESULTATS
# ============================================================

def afficher_metriques(detectees, reference):
    """
    Affiche les principaux resultats de comparaison.
    """

    f1 = f1_temporel(detectees, reference)

    ari = ari_temporel(detectees, reference)
    nmi = nmi_temporelle(detectees, reference)

    print("\n========== EVALUATION DES COMMUNAUTES ==========")

    print("\nF1 temporel")
    print("Precision :", round(f1["precision"], 4))
    print("Rappel    :", round(f1["rappel"], 4))
    print("F1        :", round(f1["f1"], 4))

    print("\nARI temporel :", round(ari, 4))
    print("NMI temporelle :", round(nmi, 4))

    print("\n================================================")


# ============================================================
# 7. METRIQUES DE L'ARTICLE DE M. WAFFO KEMGNE ET AL. (section 5)
#    F1_LS (5.2), NMI_LS (5.3), modularite Q_LS^CM (5.1)
# ============================================================

import numpy as _np


def a_chevauchement(communautes):
    """Vrai si un meme (u, t) appartient a deux communautes pendant une duree > 0."""
    for i, C1 in enumerate(communautes):
        for C2 in communautes[i + 1:]:
            if intersection_communautes(C1, C2) > 0:
                return True
    return False


def _volumes(detectees, reference):
    inter = _np.array([[intersection_communautes(D, R) for R in reference]
                       for D in detectees], dtype=float).reshape(len(detectees), len(reference))
    vD = _np.array([D.volume() for D in detectees], dtype=float)
    vR = _np.array([R.volume() for R in reference], dtype=float)
    return inter, vD, vR


def f1_ls(detectees, reference):
    """F~1_LS (article, section 5.2) : moyenne de alpha et beta, ou chaque
    communaute est comparee a sa meilleure correspondante (volumes temporels).
    Admet chevauchements et fragmentation, contrairement a f1_temporel (1-1)."""
    if not detectees and not reference:
        return 1.0
    if not detectees or not reference:
        return 0.0
    inter, vD, vR = _volumes(detectees, reference)
    tot = vD[:, None] + vR[None, :]
    M = _np.divide(2 * inter, tot, out=_np.zeros_like(inter), where=tot > 0)
    return float(0.5 * (M.max(axis=0).mean() + M.max(axis=1).mean()))


f1_moyen = f1_ls   # ancien nom


def _h(w, n):
    w = _np.asarray(w, dtype=float)
    with _np.errstate(divide="ignore", invalid="ignore"):
        r = -w * _np.log2(w / n)
    return _np.where(w > 0, r, 0.0)


def _entropie_conditionnelle(inter, sX, sY, W):
    """Somme_i min_j H*_T(X_i | Y_j) et somme_i H_T(X_i) (LFK + McDaid)."""
    w11 = inter
    w10 = sX[:, None] - w11
    w01 = sY[None, :] - w11
    w00 = W - (w11 + w10 + w01)
    H_cond = (_h(w00, W) + _h(w01, W) + _h(w10, W) + _h(w11, W)
              - _h(w01 + w11, W) - _h(w00 + w10, W))
    H_X = _h(sX, W) + _h(W - sX, W)
    valide = (_h(w00, W) + _h(w11, W)) >= (_h(w01, W) + _h(w10, W))
    H_cond = _np.where(valide, H_cond, H_X[:, None])
    return float(H_cond.min(axis=1).sum()), float(H_X.sum())


def univers_temporel(detectees, reference):
    """W = somme sur u de |union des intervalles de u dans les deux couvertures|.

    L'article note W = sum_u |I_u^(i) ∪ I_u^(j)| ; on prend l'union sur toutes
    les communautes des deux couvertures (W global), ce qui donne les memes
    conventions que McDaid pour des couvertures statiques.
    """
    par_noeud = {}
    for C in list(detectees) + list(reference):
        for u, I in C.membres.items():
            par_noeud.setdefault(u, []).extend(I)
    return sum(duree_intervalles(I) for I in par_noeud.values())


def nmi_ls(detectees, reference):
    """NMI_LS^max (article, section 5.3, equation 1), en temps continu."""
    D = [C for C in detectees if C.volume() > 0]
    R = [C for C in reference if C.volume() > 0]
    if not D and not R:
        return 1.0
    if not D or not R:
        return 0.0
    W = univers_temporel(D, R)
    inter, vD, vR = _volumes(D, R)
    HDgR, HD = _entropie_conditionnelle(inter, vD, vR, W)
    HRgD, HR = _entropie_conditionnelle(inter.T, vR, vD, W)
    if max(HD, HR) == 0:
        return 1.0
    I = 0.5 * (HD - HDgR + HR - HRgD)
    return float(min(1.0, max(0.0, I / max(HD, HR))))


def modularite_ls_cm(L, communautes, multiplicite="globale"):
    """Modularite « random-degree », baseline co-membership Q_LS^CM (article, 5.1).

    A_uv = |T_uv| / |T| ; k_u = sum_v A_uv ; m = sum_{u<v} A_uv ;
    Q = 1/(2m) sum_C sum_{u != v in C} 1/(O_u O_v) [A_uv(C) - k_u k_v/(2m) |T_uv∈C| / |T|]
    avec A_uv(C) = |I_u ∩ I_v ∩ T_uv| / |T| et O_u le nombre de communautes contenant u.
    Demande des liens de duree > 0 : appliquer la Delta-transformation a un flot instantane.

    Comme dans l'article, la somme porte sur u != v : quand tous les liens sont
    actifs sur tout T, on retrouve Newman-Girvan a ses termes diagonaux pres
    (+ sum_u k_u^2 / (2m)^2), et non Newman-Girvan exactement (voir le test).

    multiplicite :
      "globale"  (article) : O_u = nombre de communautes contenant u, a n'importe
                 quel moment.  Un noeud qui change de communaute au cours du temps
                 est alors penalise comme un noeud qui chevauche (O_u = 4 pour un
                 noeud passant par 4 communautes successives : poids 1/16).
      "locale"   (variante proposee) : O_u(C) = nombre de communautes dont
                 l'appartenance de u recoupe dans le temps celle de u dans C.
                 Pour une partition de V x T, O_u(C) = 1.
    """
    a, b = L.T
    duree_T = b - a
    T_uv = {}
    for d, f, u, v in L.E:
        T_uv.setdefault(frozenset((u, v)), []).append((d, f))
    T_uv = {p: fusionner_intervalles(I) for p, I in T_uv.items()}
    A = {p: duree_intervalles(I) / duree_T for p, I in T_uv.items()}
    m = sum(A.values())
    if m == 0:
        return float("nan")
    k = {}
    for p, w in A.items():
        for u in p:
            k[u] = k.get(u, 0.0) + w
    O_glob = {}
    for C in communautes:
        for u in C.membres:
            O_glob[u] = O_glob.get(u, 0) + 1

    def O(u, C):
        if multiplicite == "globale":
            return O_glob[u]
        return sum(1 for C2 in communautes if u in C2.membres and
                   (C2 is C or intersection_intervalles(C.membres[u], C2.membres[u]) > 0))

    total = 0.0
    for C in communautes:
        noeuds = list(C.membres)
        I = {u: fusionner_intervalles(C.membres[u]) for u in noeuds}
        Oc = {u: O(u, C) for u in noeuds}
        for i, u in enumerate(noeuds):
            for v in noeuds[i + 1:]:
                joint = _intersection_listes(I[u], I[v])
                if not joint:
                    continue
                p = frozenset((u, v))
                obs = intersection_intervalles(joint, T_uv[p]) / duree_T if p in T_uv else 0.0
                att = k.get(u, 0) * k.get(v, 0) / (2 * m) * duree_intervalles(joint) / duree_T
                total += 2 * (obs - att) / (Oc[u] * Oc[v])      # paires (u, v) et (v, u)
    return total / (2 * m)


def _intersection_listes(A, B):
    """Intervalles communs a deux listes d'intervalles fusionnes."""
    i = j = 0
    res = []
    while i < len(A) and j < len(B):
        d, f = max(A[i][0], B[j][0]), min(A[i][1], B[j][1])
        if d < f:
            res.append((d, f))
        if A[i][1] < B[j][1]:
            i += 1
        else:
            j += 1
    return res


def evaluer(detectees, reference, L_intervalles=None):
    """Toutes les metriques dans un dictionnaire.

    ARI / NMI classiques : nan si l'une des couvertures se chevauche.
    modularite : calculee si L_intervalles (link stream a liens de duree > 0) est fourni.
    """
    f1 = f1_temporel(detectees, reference)
    res = {
        "nb_detectees": len(detectees),
        "nb_reference": len(reference),
        "f1_ls": f1_ls(detectees, reference),
        "nmi_ls": nmi_ls(detectees, reference),
        "f1_1a1": f1["f1"],
    }
    if a_chevauchement(detectees) or a_chevauchement(reference):
        res["ari"] = res["nmi_partition"] = float("nan")
    else:
        sc = scores_temporels(detectees, reference)
        res["ari"], res["nmi_partition"] = sc["ari"], sc["nmi"]
    if L_intervalles is not None:
        res["q_cm"] = modularite_ls_cm(L_intervalles, detectees)
        res["q_cm_locale"] = modularite_ls_cm(L_intervalles, detectees, "locale")
    return res
