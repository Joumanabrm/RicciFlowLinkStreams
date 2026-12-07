"""LAGO (Brabant, Bonifati, Cazabet 2025, arXiv:2510.00741) comme methode de reference.

LAGO optimise la modularite longitudinale directement sur un flot de liens
instantanes, sans discretiser en snapshots : c'est la methode publiee la plus
proche de notre cadre (flot instantane, communautes = intervalles de noeuds).

Bibliotheque : pip install dcd-lago   (paquet Python "lago")

LAGO veut des temps entiers dont le plus petit ecart vaut 1. On divise donc les
temps par un pas :
  - instances de Martin : temps deja entiers, pas = 1 ;
  - nos instances Mosaic : temps continus sur [0, 60], pas = 0,1 (600 pas) ;
  - lycees : contacts toutes les 20 s, pas = 20 s.
Les communautes rendues sont remises a l'echelle d'origine puis evaluees avec
les memes metriques que les autres methodes.

    python experiences/lago_comparaison.py --sonde          # affiche la forme des resultats LAGO
    python experiences/lago_comparaison.py --banc martin --donnees ~/martin/datasets/MOSAIC
    python experiences/lago_comparaison.py --banc nos
    python experiences/lago_comparaison.py --banc lycees --jeux HSD11 HSD12 HSD13
"""

import argparse
import csv
import os
import sys
import time
from collections import defaultdict

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))
sys.path.insert(0, os.path.join(RACINE, "experiences"))

from ricci_ls.communaute import Communaute                               # noqa: E402
from ricci_ls.metriques import evaluer                                   # noqa: E402

COLONNES = ["banc", "instance", "phi", "graine", "methode", "lex", "omega", "nb_detectees",
            "nb_reference", "f1_ls", "nmi_ls", "f1_1a1", "ari", "q_cm", "q_cm_locale", "duree_s"]


# ------------------------------------------------------------------ appel de LAGO

def _appartenances(resultat, t):
    """{noeud: {etiquettes}} a l'instant t, quelle que soit la forme rendue par LAGO."""
    brut = resultat.get_nodes_modules_membership_at_time(time=t)
    sortie = defaultdict(set)
    if isinstance(brut, dict):
        for cle, val in brut.items():
            if isinstance(val, (list, tuple, set, frozenset)):
                # soit {noeud: [etiquettes]}, soit {etiquette: [noeuds]}
                for x in val:
                    sortie[cle].add(x)
            elif val is not None:
                sortie[cle].add(val)
    return sortie


def lancer_lago(liens, lex="MM", omega=2.0, graine=0):
    """liens : [(u, v, t)] avec t entiers. Renvoie {etiquette: {noeud: [instants]}}."""
    from lago import LinkStream as LagoLS, lago_modules
    ls = LagoLS()
    ls.add_links(liens)
    resultat = lago_modules(ls, lex=lex, omega=omega, refinement="STEM", seed=graine)
    instants = sorted({t for _, _, t in liens})
    noeuds = {u for a, b, _ in liens for u in (a, b)}
    modules = defaultdict(lambda: defaultdict(list))
    # orientation : {noeud: etiquettes} si les cles sont des noeuds, sinon {etiquette: noeuds}
    for t in range(instants[0], instants[-1] + 1):
        app = _appartenances(resultat, t)
        cles_noeuds = all(k in noeuds for k in app) if app else True
        for cle, valeurs in app.items():
            for v in valeurs:
                noeud, etiquette = (cle, v) if cles_noeuds else (v, cle)
                modules[etiquette][noeud].append(t)
    return modules, resultat


def vers_communautes(modules, pas, decalage=0.0):
    """Instants consecutifs -> intervalles [t, t + 1) remis a l'echelle d'origine."""
    communautes = []
    for etiquette, par_noeud in modules.items():
        C = Communaute(etiquette)
        for u, ts in par_noeud.items():
            ts = sorted(set(ts))
            debut = prec = ts[0]
            for t in ts[1:] + [None]:
                if t is None or t != prec + 1:
                    C.ajouter_membre(u, decalage + debut * pas, decalage + (prec + 1) * pas)
                    if t is not None:
                        debut = t
                if t is not None:
                    prec = t
        if C.membres and len(C.membres) >= 2:
            communautes.append(C)
    return communautes


def discretiser(L, pas, decalage=0.0):
    return [(u, v, int(round((d - decalage) / pas))) for d, _f, u, v in L.E]


# ------------------------------------------------------------------ bancs d'essai

def instances_martin(dossier):
    from mosaic_martin import DELTA_EVAL
    from ricci_ls.mosaic_martin import charger_instance, lister_instances
    for dos in lister_instances(dossier):
        L, V, i = charger_instance(dos)
        yield "martin", i["instance"], i["phi"], i["run"], discretiser(L, 1.0), 1.0, 0.0, V, \
            L.delta_transformation(DELTA_EVAL)


def instances_nos():
    from mosaic_piste_a import SCENARIOS
    from piste_b_mosaic import DELTA_EVAL
    from ricci_ls.mosaic import generer_mosaic
    for sc in ["partition", "chevauchement"]:
        for g in range(5):
            L, V, _, _ = generer_mosaic(seed=g, nodes=60, t_end=60.0, **SCENARIOS[sc])
            yield "nos_" + sc, f"{sc}_g{g}", None, g, discretiser(L, 0.1), 0.1, 0.0, V, \
                L.delta_transformation(DELTA_EVAL)


def instances_lycees(jeux, dossier):
    from ricci_ls.sociopatterns import JEUX, charger_contacts, construire_jeu, origine_par_defaut
    for nom in jeux:
        L, V, infos = construire_jeu(nom, dossier)
        chemin = os.path.join(dossier, JEUX[nom][0])
        if not os.path.exists(chemin) and os.path.exists(chemin + ".gz"):
            chemin += ".gz"
        contacts = charger_contacts(chemin)
        origine = infos["origine"]
        liens = [(i, j, int(round((t - origine) / 20.0))) for t, i, j in contacts if i != j]
        yield "lycees", nom, None, None, liens, 20.0, 0.0, V, L


def sonde():
    liens = [(0, 1, 0), (1, 2, 0), (0, 2, 0), (0, 1, 1), (1, 2, 1), (3, 4, 0), (4, 5, 0),
             (3, 5, 1), (3, 4, 2), (2, 3, 3), (0, 1, 3), (4, 5, 3)]
    from lago import LinkStream as LagoLS, lago_modules
    ls = LagoLS()
    ls.add_links(liens)
    r = lago_modules(ls, lex="MM", omega=2, refinement="STEM", seed=0)
    print("type du resultat :", type(r))
    print("attributs :", [a for a in dir(r) if not a.startswith("_")])
    for t in range(4):
        print(f"appartenance a t={t} :", r.get_nodes_modules_membership_at_time(time=t))
    try:
        for m in r.iter_modules():
            print("module :", {a: getattr(m, a) for a in dir(m) if not a.startswith("_")
                               and not callable(getattr(m, a))})
    except Exception as e:                       # noqa: BLE001
        print("iter_modules indisponible :", e)
    modules, _ = lancer_lago(liens)
    print("modules reconstruits :", {k: dict(v) for k, v in modules.items()})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sonde", action="store_true")
    ap.add_argument("--banc", choices=["martin", "nos", "lycees"])
    ap.add_argument("--donnees", default=None)
    ap.add_argument("--jeux", nargs="+", default=["HSD11", "HSD12", "HSD13"])
    ap.add_argument("--lex", default="MM", choices=["MM", "JM"])
    ap.add_argument("--omega", type=float, default=2.0)
    ap.add_argument("--sortie", default=os.path.join(RACINE, "sorties", "resultats"))
    args = ap.parse_args()
    if args.sonde:
        sonde()
        return
    os.makedirs(args.sortie, exist_ok=True)
    chemin = os.path.join(args.sortie, f"lago_{args.banc}.csv")
    fait = set()
    if os.path.exists(chemin):
        with open(chemin, encoding="utf-8") as f:
            fait = {(l["instance"], l["lex"], l["omega"]) for l in csv.DictReader(f)}
    if args.banc == "martin":
        source = instances_martin(args.donnees)
    elif args.banc == "nos":
        source = instances_nos()
    else:
        source = instances_lycees(args.jeux, args.donnees or os.path.join(RACINE, "donnees", "sociopatterns"))
    for banc, nom, phi, graine, liens, pas, decalage, V, LD in source:
        if (nom, args.lex, str(args.omega)) in fait:
            continue
        t0 = time.perf_counter()
        modules, _ = lancer_lago(liens, lex=args.lex, omega=args.omega)
        comms = vers_communautes(modules, pas, decalage)
        e = evaluer(comms, V, LD)
        ligne = {**e, "banc": banc, "instance": nom, "phi": phi, "graine": graine, "methode": "lago",
                 "lex": args.lex, "omega": args.omega, "duree_s": round(time.perf_counter() - t0, 1)}
        ligne = {k: (round(v, 4) if isinstance(v, float) else v) for k, v in ligne.items()}
        neuf = not os.path.exists(chemin)
        with open(chemin, "a", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=COLONNES, extrasaction="ignore")
            if neuf:
                w.writeheader()
            w.writerow(ligne)
        print(f"{nom:<24} LAGO-{args.lex} omega={args.omega}  F1_LS={e['f1_ls']:.3f}  "
              f"NMI_LS={e['nmi_ls']:.3f}  ({e['nb_detectees']} communautes, {ligne['duree_s']:.0f} s)",
              flush=True)


if __name__ == "__main__":
    main()
