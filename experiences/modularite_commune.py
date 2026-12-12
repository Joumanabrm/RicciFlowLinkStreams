"""Comparaison avec un critere commun : la modularite longitudinale.

Demande de Martin : toutes les methodes font leurs choix avec la meme modularite
longitudinale (Brabant et al. 2025), puis on compare.

  piste A, piste B : seuil de coupe = celui qui maximise la modularite longitudinale
                     (au lieu de la modularite de Newman sur le graphe espace-temps) ;
  LSCPM            : k (et, sur les instances de Martin, Delta) choisi par la
                     modularite longitudinale (au lieu de Q_LS^CM) ;
  LAGO             : inchange, il optimise deja cette modularite ; il est lance
                     avec le meme omega que le critere.

Un seul omega pour toutes les methodes, fixe sans regarder la verite terrain
(--omega). On garde F1_LS et NMI_LS face a la verite terrain pour comparer, et on
ajoute la valeur de modularite longitudinale obtenue par chaque methode.

Necessite dcd-lago. D'abord verifier la conversion de nos communautes :
    python experiences/modularite_commune.py --sonde
Puis :
    python experiences/modularite_commune.py --banc martin --donnees <dossier MOSAIC> --omega 2
    python experiences/modularite_commune.py --banc nos --omega 2
    python experiences/modularite_commune.py --banc reels --jeux HSD11 --omega 15
"""

import argparse
import csv
import os
import sys
import time

RACINE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(RACINE, "src"))
sys.path.insert(0, os.path.join(RACINE, "experiences"))

from ricci_ls.metriques import evaluer                                   # noqa: E402
from ricci_ls.metriques import modularite_ls_cm                          # noqa: E402
from ricci_ls.modularite_longitudinale import (                          # noqa: E402
    modularite_longitudinale, regle_longitudinale, regle_par_critere, sonde_forme)
from ricci_ls.pipeline import piste_a                                    # noqa: E402
from ricci_ls.piste_b import piste_b                                     # noqa: E402

COLONNES = ["banc", "instance", "phi", "graine", "methode", "critere", "omega", "choix", "nb_detectees",
            "nb_reference", "f1_ls", "nmi_ls", "q_cm", "l_mod", "duree_s"]


# ------------------------------------------------------------------ bancs

def banc_martin(dossier, phis=None):
    import mosaic_martin as mm
    from ricci_ls.mosaic_martin import charger_instance, lister_instances
    for dos in lister_instances(dossier):
        if phis and not any(f"_phi{p}_" in os.path.basename(dos) for p in phis):
            continue
        L, V, i = charger_instance(dos)
        yield dict(banc="martin", instance=i["instance"], phi=i["phi"], graine=i["run"], L=L, V=V,
                   LD=L.delta_transformation(mm.DELTA_EVAL), pas=1.0, origine=0.0,
                   pa=mm.PISTE_A, pb=mm.PISTE_B, dossier=dos)


def banc_nos():
    from mosaic_piste_a import DELTA_LSFALO, PISTE_A, SCENARIOS
    from piste_b_mosaic import DELTA_EVAL, PISTE_B
    from ricci_ls.mosaic import generer_mosaic
    for sc in ["partition", "chevauchement"]:
        for g in range(5):
            L, V, _, _ = generer_mosaic(seed=g, nodes=60, t_end=60.0, **SCENARIOS[sc])
            yield dict(banc="nos_" + sc, instance=f"{sc}_g{g}", phi=None, graine=g, L=L, V=V,
                       LD=L.delta_transformation(DELTA_EVAL), pas=0.1, origine=0.0,
                       pa=PISTE_A, pb=PISTE_B, L_lscpm=L.delta_transformation(DELTA_LSFALO),
                       echelle_lscpm=100)


def banc_gen(phis=None, graines=range(10), vide=0.3, min_communautes=2):
    """Nouvelles instances Mosaic a l'echelle de celles de l'article (100 noeuds,
    T = [0, 1000]), avec moins de blocs vides (empty_prob = vide) pour que la verite
    terrain compte plusieurs communautes.  phi = lambda_ext / (lambda_in + lambda_ext),
    a intensite totale fixee : ce n'est pas exactement le phi du generateur de
    l'article, mais il joue le meme role (part des liens entre communautes).
    Seules les instances avec au moins min_communautes communautes sont gardees."""
    import mosaic_martin as mm
    from ricci_ls.mosaic import generer_mosaic
    lam = 0.01
    for phi in (phis or [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]):
        for g in graines:
            L, V, _, _ = generer_mosaic(seed=g, nodes=100, t_end=1000.0, min_duration=50.0,
                                        empty_prob=vide, lambda_in=(1 - phi) * lam,
                                        lambda_ext=phi * lam)
            if len(V) < min_communautes:
                continue
            LD = L.delta_transformation(mm.DELTA_EVAL)
            yield dict(banc="gen", instance=f"gen_phi{phi:g}_g{g}".replace(".", "p"), phi=phi,
                       graine=g, L=L, V=V, LD=LD, pas=1.0, origine=0.0,
                       pa=mm.PISTE_A, pb=mm.PISTE_B, L_lscpm=LD, echelle_lscpm=1)


def banc_reels(jeux, donnees):
    from ricci_ls.sociopatterns import construire_jeu
    d = 3600.0      # memes reglages que sociopatterns_reels.py
    for jeu in jeux:
        L, V, infos = construire_jeu(jeu, donnees)
        # L est deja decale pour commencer a 0 : l'origine des temps est L.T[0], et non
        # infos["origine"] (date absolue du jeu, deja retiree par construire_jeu)
        yield dict(banc="reels", instance=jeu, phi=None, graine=None, L=L, V=V, LD=L, pas=20.0,
                   origine=L.T[0],
                   pa=dict(representation="cases", resolution=d, lam=1 / d, p=2, iterations=15),
                   pb=dict(representation="cases", resolution=d, omega=0.5, k=5.0, iterations=15),
                   L_lscpm=L, echelle_lscpm=1)


# ------------------------------------------------------------------ methodes

def lscpm_martin(inst, critere):
    """Communautes LSCPM de Martin : (Delta, k) choisis par le critere commun."""
    from ricci_ls.mosaic_martin import lire_communautes
    nom, meilleur = inst["instance"], (None, None, None, -float("inf"))
    for i in range(11):
        d = f"{0.1 + 0.2 * i:.1f}"
        for k in range(3, 8):
            f = os.path.join(inst["dossier"], f"{nom}_Delta_{d}_LSCPM_k{k}_communities.txt")
            comms = lire_communautes(f) if os.path.exists(f) else []
            if comms:
                q = critere(comms)
                if q == q and q > meilleur[3]:
                    meilleur = (comms, d, k, q)
    return meilleur[0] or [], f"Delta={meilleur[1]} k={meilleur[2]}"


def methodes(inst, omega, lex, liste, forme_convexe=False, forme_normalisee=None, nom_critere="lmod",
             convexe_lambda=None, cs=None, coupe="quantiles", optim=(), min_comm=1):
    L, pas, o = inst["L"], inst["pas"], inst["origine"]
    if nom_critere == "qcm":
        # Q_LS^CM de l'article de l'encadrant, calculee sur le meme link stream
        # Delta-transforme que pour l'evaluation ; pas de parametre omega
        critere = lambda c: modularite_ls_cm(inst["LD"], c)   # noqa: E731
        regle = regle_par_critere(critere, nom="q_ls_cm", recherche=coupe,
                                  min_communautes=min_comm)
    else:
        critere = lambda c: modularite_longitudinale(L, c, pas, lex=lex, omega=omega, origine=o)   # noqa: E731
        regle = regle_longitudinale(L, pas, lex=lex, omega=omega, origine=o)
    sfx_opt = f"_opt_{'+'.join(sorted(optim))}" if optim else ""
    sfx_min = f"_min{min_comm}" if min_comm > 1 else ""
    optim_b = tuple(o for o in optim if o != "distances")   # sans objet pour la piste B

    def infos(r, opts):
        flot = sum(h["duree"] for h in r["historique"])
        t = r["historique"][-1].get("transport") if r["historique"] else None
        extra = (f" chaud={t['chaud']} ferme={t['ferme']} paresseux={t['paresseux']} "
                 f"solveur={t['solveur']}") if (t and opts) else ""
        return (f"seuil={r['seuil']:.4g} essais={len(getattr(regle, 'courbe', []))} "
                f"methode={r['duree']:.1f}s flot={flot:.1f}s{extra}")

    if "piste_A" in liste:
        pa = {**inst["pa"], "regle": regle, "optim": tuple(optim)}
        nom = "piste_A"
        if forme_normalisee is not None:
            pa.pop("lam")
            pa["lam_normalise"] = forme_normalisee
            nom = f"piste_A_norm{forme_normalisee:g}"
        elif convexe_lambda is not None:
            pa.pop("lam")
            pa["lam_convexe"] = convexe_lambda
            nom = f"piste_A_conv{convexe_lambda:g}"
        elif forme_convexe:
            pa["lam_convexe"] = 1.0 / (1.0 + pa.pop("lam"))
            nom = "piste_A_convexe"
        if cs is not None:
            pa["cS"] = cs
            nom += f"_cs{cs:g}"
        if coupe != "quantiles":
            nom += f"_{coupe}"
        nom += sfx_opt + sfx_min
        r = piste_a(L, **pa)
        yield nom, r["communautes"], infos(r, optim)
    if "piste_B" in liste:
        r = piste_b(L, **{**inst["pb"], "regle": regle, "optim": optim_b})
        nom_b = "piste_B" + (f"_{coupe}" if coupe != "quantiles" else "")
        nom_b += f"_opt_{'+'.join(sorted(optim_b))}" if optim_b else ""
        nom_b += sfx_min
        yield nom_b, r["communautes"], infos(r, optim_b)
    if "lscpm" in liste:
        if inst["banc"] == "martin":
            comms, choix = lscpm_martin(inst, critere)
            yield "lscpm", comms, choix
        else:
            from ricci_ls.lscpm import lscpm_meilleur_k
            r = lscpm_meilleur_k(inst["L_lscpm"], echelle=inst["echelle_lscpm"], critere=critere)
            yield "lscpm", r["communautes"], f"k={r['k']}"
    if "lago" in liste:
        from lago_comparaison import lancer_lago, vers_communautes
        from ricci_ls.modularite_longitudinale import liens_entiers
        modules, _ = lancer_lago(liens_entiers(L, pas, o), lex=lex, omega=omega)
        yield "lago", vers_communautes(modules, pas, o), ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sonde", action="store_true")
    ap.add_argument("--banc", choices=["martin", "nos", "reels", "gen"])
    ap.add_argument("--donnees", default=None)
    ap.add_argument("--phis", nargs="+", default=None, help="instances de Martin : ex. 0p1 0p2")
    ap.add_argument("--graines", nargs="+", type=int, default=list(range(10)),
                    help="banc gen : graines par valeur de phi")
    ap.add_argument("--vide", type=float, default=0.3,
                    help="banc gen : part des blocs vides (emptiness) du generateur")
    ap.add_argument("--jeux", nargs="+", default=["HSD11", "HSD12", "HSD13", "InVS13", "InVS15"])
    ap.add_argument("--omega", type=float, default=2.0, help="lissage, le meme pour toutes les methodes")
    ap.add_argument("--lex", default="MM", choices=["MM", "JM"])
    ap.add_argument("--critere", default="lmod", choices=["lmod", "qcm"],
                    help="lmod : modularite longitudinale (omega, lex) ; qcm : Q_LS^CM de "
                         "l'article de l'encadrant (pas d'omega ; LAGO reste lance avec "
                         "--lex et --omega)")
    ap.add_argument("--methodes", nargs="+", default=["piste_A", "piste_B", "lscpm", "lago"])
    ap.add_argument("--forme-normalisee", type=float, default=None, metavar="LAMBDA",
                    help="piste A avec d = lam*cS + (1-lam)|dt|/|T| (forme normalisee de "
                         "l'encadrant), par exemple 0.5")
    ap.add_argument("--convexe-lambda", type=float, default=None, metavar="LAMBDA",
                    help="piste A avec d = lam*cS + (1-lam)|dt| (sans normalisation), lam dans ]0, 1[")
    ap.add_argument("--coupe", choices=["quantiles", "grille"], default="quantiles",
                    help="seuils essayes pour la coupe (avec --critere qcm) : 40 quantiles "
                         "(mediane -> max) ou grille 0,1..1 puis affinage au pas de 0,01")
    ap.add_argument("--optim", nargs="*", default=[],
                    choices=["paresseux", "chaud", "distances", "ferme"],
                    help="accelerations du transport optimal (combinables) ; "
                         "'distances' ne concerne que la piste A")
    ap.add_argument("--min-comm", type=int, default=1,
                    help="coupe : n'accepter que les seuils donnant au moins ce nombre de "
                         "communautes (2 : interdit la solution a une seule communaute)")
    ap.add_argument("--cs", type=float, default=None,
                    help="piste A : longueur c_S des aretes d'interaction (1 par defaut)")
    ap.add_argument("--forme-convexe", action="store_true",
                    help="piste A avec d = lam*cS + (1-lam)|dt| (forme de l'encadrant), "
                         "lam = 1/(1 + lam') pour garder le meme rapport structure / temps")
    ap.add_argument("--sortie", default=os.path.join(RACINE, "sorties", "resultats"))
    args = ap.parse_args()
    if args.sonde:
        sonde_forme()
        return
    os.makedirs(args.sortie, exist_ok=True)
    nom = (f"qcm_lago{args.lex}_omega{args.omega:g}" if args.critere == "qcm"
           else f"omega{args.omega:g}")
    chemin = os.path.join(args.sortie, f"modularite_commune_{args.banc}_{nom}.csv")
    fait = set()
    if os.path.exists(chemin):
        with open(chemin, encoding="utf-8") as f:
            fait = {(l["instance"], l["methode"]) for l in csv.DictReader(f)}
    if args.banc == "martin":
        source = banc_martin(args.donnees, args.phis)
    elif args.banc == "nos":
        source = banc_nos()
    elif args.banc == "gen":
        phis = [float(p.replace("p", ".")) for p in args.phis] if args.phis else None
        source = banc_gen(phis, args.graines, args.vide)
    else:
        source = banc_reels(args.jeux, args.donnees or os.path.join(RACINE, "donnees", "sociopatterns"))

    for inst in source:
        nom_a = (f"piste_A_norm{args.forme_normalisee:g}" if args.forme_normalisee is not None
                 else f"piste_A_conv{args.convexe_lambda:g}" if args.convexe_lambda is not None
                 else "piste_A_convexe" if args.forme_convexe else "piste_A")
        if args.cs is not None:
            nom_a += f"_cs{args.cs:g}"
        sfx = f"_{args.coupe}" if args.coupe != "quantiles" else ""
        oa = f"_opt_{'+'.join(sorted(args.optim))}" if args.optim else ""
        ob_l = sorted(o for o in args.optim if o != "distances")
        ob = f"_opt_{'+'.join(ob_l)}" if ob_l else ""
        sm = f"_min{args.min_comm}" if args.min_comm > 1 else ""
        oa += sm
        ob += sm
        a_faire = [m for m in args.methodes
                   if (inst["instance"], nom_a + sfx + oa if m == "piste_A"
                       else m + sfx + ob if m == "piste_B" else m) not in fait]
        if not a_faire:
            continue
        t0 = time.perf_counter()
        for methode, comms, choix in methodes(inst, args.omega, args.lex, a_faire, args.forme_convexe,
                                              args.forme_normalisee, args.critere,
                                              args.convexe_lambda, args.cs, args.coupe,
                                              tuple(args.optim), args.min_comm):
            e = evaluer(comms, inst["V"], inst["LD"])
            try:
                lm = modularite_longitudinale(inst["L"], comms, inst["pas"], lex=args.lex,
                                              omega=args.omega, origine=inst["origine"])
            except (ImportError, ValueError):
                lm = float("nan")     # dcd-lago absent, ou aucune communaute
            ligne = {**e, "banc": inst["banc"], "instance": inst["instance"], "phi": inst["phi"],
                     "graine": inst["graine"], "methode": methode, "critere": args.critere,
                     "omega": args.omega,
                     "choix": choix, "l_mod": lm, "duree_s": time.perf_counter() - t0}
            ligne = {k: (round(v, 4) if isinstance(v, float) else v) for k, v in ligne.items()}
            neuf = not os.path.exists(chemin)
            with open(chemin, "a", newline="", encoding="utf-8") as f:
                w = csv.DictWriter(f, fieldnames=COLONNES, extrasaction="ignore")
                if neuf:
                    w.writeheader()
                w.writerow(ligne)
            print(f"{inst['instance']:<24} {methode:<8} F1_LS={e['f1_ls']:.3f}  L-mod={lm:.4f}  "
                  f"({e['nb_detectees']} communautes, {choix}, {ligne['duree_s']:.0f} s)", flush=True)
            t0 = time.perf_counter()


if __name__ == "__main__":
    main()
