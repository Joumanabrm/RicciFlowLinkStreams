"""Modularite longitudinale (Brabant, Bonifati, Cazabet 2025), commune a toutes les methodes.

Le calcul n'est pas recode : on appelle `longitudinal_modularity` de la
bibliotheque de LAGO (pip install dcd-lago). Ce module ne fait que traduire nos
objets (LinkStream, Communaute) dans les siens.

Temps : la bibliotheque veut des instants entiers. On divise les temps par un
pas (1 sur les instances de Martin, 0,1 sur nos instances, 20 s pour
SocioPatterns), comme pour LAGO dans experiences/lago_comparaison.py.

Communautes : une communaute {(u, I_u)} devient l'ensemble des noeuds temporels
(u, t) avec t entier dans I_u, ce qui correspond aux "members" des modules de LAGO.
"""

import math

_FORME = None   # facon de construire un TimeModules, trouvee par sonde_forme()


def liens_entiers(L, pas, origine=None):
    """Liens instantanes (u, v, t) a temps entiers, sans doublon."""
    o = L.T[0] if origine is None else origine
    vus = set()
    for d, f, u, v in L.E:
        if u == v:
            continue
        t = int(round((d - o) / pas))
        vus.add((min(u, v), max(u, v), t))
    return sorted(vus, key=lambda x: (x[2], x[0], x[1]))


def noeuds_temporels(communautes, pas, origine, t_min, t_max):
    """{etiquette: {(u, t)}} : instants entiers t avec origine + t*pas dans [a, b)
    pour chaque intervalle [a, b] (l'instant arrondi si a == b)."""
    modules = {}
    for k, C in enumerate(communautes):
        membres = set()
        for u, intervalles in C.membres.items():
            for a, b in intervalles:
                if b <= a:
                    ts = [int(round((a - origine) / pas))]
                else:
                    debut = math.ceil((a - origine) / pas - 1e-9)
                    fin = math.ceil((b - origine) / pas - 1e-9)      # exclu
                    ts = range(debut, max(fin, debut + 1))
                membres.update((u, t) for t in ts if t_min <= t <= t_max)
        if membres:
            modules[k] = membres
    return modules


def _timemodules(modules):
    """Construit l'objet TimeModules attendu par longitudinal_modularity."""
    from lago.core.time_modules import TimeModules
    global _FORME
    essais = [
        ("dict_membres", lambda: TimeModules({k: sorted(v) for k, v in modules.items()})),
        ("from_segments_tuples", lambda: TimeModules.from_segments(
            [(u, t, t + 1, k) for k, v in modules.items() for u, t in v])),
        ("from_segments_dict", lambda: TimeModules.from_segments(
            {k: [(u, t, t + 1) for u, t in sorted(v)] for k, v in modules.items()})),
    ]
    if _FORME is not None:
        essais = [e for e in essais if e[0] == _FORME] + [e for e in essais if e[0] != _FORME]
    erreurs = []
    for nom, construire in essais:
        try:
            tm = construire()
            if sum(1 for _ in tm.iter_modules()) == len(modules):
                _FORME = nom
                return tm
            erreurs.append(f"{nom} : nombre de modules incorrect")
        except Exception as e:          # noqa: BLE001
            erreurs.append(f"{nom} : {type(e).__name__} {e}")
    raise RuntimeError("Impossible de construire un TimeModules :\n  " + "\n  ".join(erreurs))


def modularite_longitudinale(L, communautes, pas, lex="MM", omega=2.0, origine=None):
    """Modularite longitudinale des communautes sur le link stream L."""
    from lago import LinkStream as LagoLS, longitudinal_modularity
    o = L.T[0] if origine is None else origine
    liens = liens_entiers(L, pas, o)
    if not liens or not communautes:
        return float("nan")
    t_min = min(t for _, _, t in liens)
    t_max = max(t for _, _, t in liens)
    modules = noeuds_temporels(communautes, pas, o, t_min, t_max)
    if not modules:
        # des communautes non vides qui ne tombent sur aucun instant du link stream :
        # c'est une erreur d'origine ou de pas, pas un resultat
        raise ValueError(f"Aucun noeud temporel des communautes ne tombe dans les instants "
                         f"[{t_min}, {t_max}] du link stream (origine={o}, pas={pas}) : "
                         f"verifier l'origine des temps")
    ls = LagoLS()
    ls.add_links(liens)
    r = longitudinal_modularity(ls, _timemodules(modules), lex=lex, omega=omega)
    return float(getattr(r, "value", r))


def sonde_forme():
    """A lancer sur la machine ou dcd-lago est installe : verifie la conversion."""
    import inspect
    from lago import LinkStream as LagoLS, lago_modules, longitudinal_modularity
    from lago.core.time_modules import TimeModules
    for nom in ["__init__", "from_segments", "from_txt", "from_json"]:
        f = getattr(TimeModules, nom, None)
        if f is not None:
            print(f"TimeModules.{nom}{inspect.signature(f)}")
            doc = (inspect.getdoc(f) or "").strip()
            if doc:
                print("    " + doc[:600].replace("\n", "\n    "))
    liens = [(0, 1, 0), (1, 2, 0), (0, 2, 0), (0, 1, 1), (1, 2, 1), (3, 4, 0), (4, 5, 0),
             (3, 5, 1), (3, 4, 2), (2, 3, 3), (0, 1, 3), (4, 5, 3)]
    ls = LagoLS()
    ls.add_links(liens)
    ref = lago_modules(ls, lex="MM", omega=2, refinement="STEM", seed=0)
    v_ref = longitudinal_modularity(ls, ref, lex="MM", omega=2).value
    modules = {m.label: set(m.members) for m in ref.iter_modules()}
    tm = _timemodules(modules)
    v = longitudinal_modularity(ls, tm, lex="MM", omega=2).value
    print(f"forme retenue : {_FORME}")
    print(f"modularite des modules de LAGO : {v_ref}   apres conversion : {v}")
    print("CONVERSION OK" if abs(v - v_ref) < 1e-6 else "CONVERSION DIFFERENTE")


def regle_longitudinale(L, pas, lex="MM", omega=2.0, min_noeuds=2, nb_candidats=40, origine=None):
    """Regle de coupe pour les pistes A et B : le seuil dont les communautes
    temporelles ont la plus grande modularite longitudinale.

    S'utilise a la place de regle="modularite" :
        piste_a(L, ..., regle=regle_longitudinale(L, pas=1))
        piste_b(L, ..., regle=regle_longitudinale(L, pas=1))
    Memes candidats que la regle de Ni et al. (quantiles des poids), aucune
    verite terrain.
    """
    import numpy as np
    from .chirurgie import couper, vers_communautes

    def seuil(G):
        w = np.array([d["weight"] for _, _, d in G.edges(data=True)])
        candidats = np.unique(np.quantile(w, np.linspace(0.5, 1.0, nb_candidats)))
        meilleur, meilleure_q = float(w.max()), -float("inf")
        for s in candidats:
            H, _ = couper(G, s)
            comms = vers_communautes(H, min_noeuds=min_noeuds)
            q = modularite_longitudinale(L, comms, pas, lex=lex, omega=omega, origine=origine)
            if q == q and q > meilleure_q:       # q == q : ecarte nan
                meilleur, meilleure_q = float(s), q
        if meilleure_q == -float("inf"):
            raise ValueError("Modularite longitudinale incalculable pour tous les seuils candidats")
        return meilleur

    seuil.__name__ = f"modularite_longitudinale_{lex}_omega{omega:g}"
    return seuil


def regle_par_critere(critere, min_noeuds=2, nb_candidats=40, nom="critere",
                      recherche="quantiles", min_communautes=1):
    """Regle de coupe generique : le seuil dont les communautes temporelles
    maximisent critere(communautes) (par exemple Q_LS^CM de l'article de
    l'encadrant).

    recherche = "quantiles" : nb_candidats quantiles des longueurs, de la
    mediane au maximum (memes seuils candidats que regle_longitudinale).
    recherche = "grille" : recherche par affinements successifs sur toute la
    plage des longueurs ramenee a [0, 1] : d'abord 0,1 ; 0,2 ; ... ; 1, puis un
    pas de 0,01 autour du meilleur point (idee de l'encadrant).
    min_communautes : seuls les seuils qui donnent au moins ce nombre de
    communautes sont retenus (2 : on interdit la solution « tout en une seule
    communaute », que Q_LS^CM note bien) ; si aucun seuil ne convient, on garde
    le meilleur sans cette contrainte.
    Les seuils essayes et leur score sont gardes dans seuil.courbe (dernier appel).
    """
    import numpy as np
    from .chirurgie import couper, vers_communautes

    def evaluer(G, s, cache):
        if s in cache:
            return cache[s]
        H, _ = couper(G, s)
        comms = vers_communautes(H, min_noeuds=min_noeuds)
        q = critere(comms) if comms else float("nan")
        cache[s] = (q, len(comms))
        return cache[s]

    def seuil(G):
        w = np.array([d["weight"] for _, _, d in G.edges(data=True)])
        cache = {}
        if recherche == "grille":
            w_min, w_max = float(w.min()), float(w.max())
            a_seuil = lambda f: w_min + f * (w_max - w_min)   # noqa: E731
            grossiers = [round(0.1 * i, 2) for i in range(1, 11)]
            notes = {f: evaluer(G, a_seuil(f), cache)[0] for f in grossiers}
            valides = {f: q for f, q in notes.items() if q == q}
            if valides:
                f0 = max(valides, key=valides.get)
                fins = [round(f0 + 0.01 * k, 2) for k in range(-9, 10)]
                for f in fins:
                    if 0.0 < f <= 1.0:
                        evaluer(G, a_seuil(f), cache)
        else:
            for s in np.unique(np.quantile(w, np.linspace(0.5, 1.0, nb_candidats))):
                evaluer(G, float(s), cache)
        seuil.courbe = sorted((s, q, n) for s, (q, n) in cache.items())
        valides = [(q, s) for s, (q, n) in cache.items() if q == q and n >= min_communautes]
        if not valides:
            valides = [(q, s) for s, (q, n) in cache.items() if q == q]
        if not valides:
            raise ValueError("Critere incalculable pour tous les seuils candidats")
        return float(max(valides)[1])

    seuil.__name__ = nom
    return seuil
