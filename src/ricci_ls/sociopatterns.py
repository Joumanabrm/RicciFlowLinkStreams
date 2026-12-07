"""Donnees SocioPatterns : lycees (HSD11-13) et lieux de travail (InVS13, InVS15).

Deux sources :

* les fichiers deja prepares par M. Waffo Kemgne pour LSFALO (exemple HSD11 de
  son depot) : `charger_liens`, `charger_verite` ;
* les fichiers bruts de sociopatterns.org (a placer dans donnees/sociopatterns/,
  voir donnees/sociopatterns/LISEZMOI.md) : `construire_jeu`.

Construction reproduisant celle de Martin (verifiee sur HSD11, test
`test_reproduction_hsd11`) :

1. contacts bruts (t, i, j) toutes les 20 s ; Delta-transformation :
   chaque contact devient [t, t + Delta], puis les intervalles d'une meme paire
   qui se chevauchent sont fusionnes ; les boucles (i, i) sont retirees ;
2. journees = blocs d'activite separes par une pause de plus de 4 h (les nuits) ;
3. verite terrain (lycees) : une communaute par (classe, journee) ; chaque eleve
   de la classe en est membre pendant tous ses contacts Delta-transformes de la
   journee, quel que soit l'interlocuteur.  Les enseignants sont exclus.  Comme
   chez Martin, les boucles comptent dans les appartenances (un seul cas sur HSD11).
"""

import gzip
import os

from .communaute import Communaute
from .linkstream import LinkStream
from .metriques import fusionner_intervalles

PAUSE_NUIT = 4 * 3600

JEUX = {
    # nom : (fichier de contacts, fichier de metadonnees, verite terrain disponible)
    "HSD11": ("highschool_2011.csv", "highschool_2011_metadata.txt", True),
    "HSD12": ("highschool_2012.csv", "highschool_2012_metadata.txt", True),
    "HSD13": ("HighSchool2013_proximity_net.csv", "HighSchool2013_metadata.txt", True),
    "InVS13": ("tij_InVS.dat", "workplace_InVS_metadata.txt", True),
    "InVS15": ("workplace_InVS15_tij.dat", "workplace_InVS15_metadata.txt", True),
}


# ------------------------------------------------------------------ fichiers LSFALO

def charger_liens(fichier, debut=0):
    """Link stream intervalle `b e u v`.  T commence a `debut` (0 par defaut, comme
    LSFALO, dont la modularite prend |T| = derniere fin de lien)."""
    liens = []
    with open(fichier) as f:
        for ligne in f:
            if ligne.strip():
                b, e, u, v = ligne.split()[:4]
                liens.append((int(b), int(e), int(u), int(v)))
    L = LinkStream(debut, max(e for b, e, u, v in liens))
    for b, e, u, v in liens:
        if u != v:
            L.ajouter_lien(u, v, b, e)
    return L


def charger_verite(fichier):
    """Verite terrain `id : u - b e, b e ; v - b e ; ...`."""
    communautes = []
    with open(fichier) as f:
        for ligne in f:
            if ":" not in ligne:
                continue
            ident, reste = ligne.split(":", 1)
            C = Communaute(int(ident))
            for partie in reste.split(";"):
                if "-" not in partie:
                    continue
                u, intervalles = partie.split("-", 1)
                for iv in intervalles.split(","):
                    if iv.strip():
                        b, e = iv.split()
                        C.ajouter_membre(int(u), int(b), int(e))
            communautes.append(C)
    return communautes


# ------------------------------------------------------------------ fichiers bruts

def _ouvrir(fichier):
    return gzip.open(fichier, "rt") if fichier.endswith(".gz") else open(fichier)


def charger_contacts(fichier):
    """Contacts bruts (t, i, j) ; separateur tabulation ou espace, .gz accepte."""
    contacts = []
    with _ouvrir(fichier) as f:
        for ligne in f:
            p = ligne.split()
            if len(p) >= 3:
                contacts.append((int(p[0]), int(p[1]), int(p[2])))
    return contacts


def charger_metadonnees(fichier):
    """id -> groupe (classe, ou service pour les lieux de travail)."""
    groupes = {}
    with open(fichier) as f:
        for ligne in f:
            p = ligne.split()
            if len(p) >= 2:
                groupes[int(p[0])] = p[1]
    return groupes


def delta_intervalles(contacts, delta, garder_boucles=False):
    """{(u, v): intervalles fusionnes} apres Delta-transformation des contacts."""
    paires = {}
    for t, i, j in contacts:
        if i == j and not garder_boucles:
            continue
        cle = (min(i, j), max(i, j))
        paires.setdefault(cle, []).append((t, t + delta))
    return {p: fusionner_intervalles(I) for p, I in paires.items()}


def journees(contacts, pause=PAUSE_NUIT, delta=0):
    """Blocs d'activite [debut, fin] separes par plus de `pause` secondes."""
    instants = sorted({t for t, i, j in contacts})
    blocs = []
    debut = fin = instants[0]
    for t in instants[1:]:
        if t - (fin + delta) > pause:
            blocs.append((debut, fin + delta))
            debut = t
        fin = t
    blocs.append((debut, fin + delta))
    return blocs


def origine_par_defaut(contacts):
    """Minuit (UTC) du premier jour : pour HSD11, les temps bruts sont deja comptes
    depuis cette origine (le premier contact est a 54 120 s, soit 15 h 02).
    La modularite Q_LS^CM depend de |T| : il faut la meme convention pour tous."""
    t0 = min(t for t, i, j in contacts)
    return t0 - (t0 % 86400)


def construire_jeu(nom, dossier, delta=600, exclure=("teacher",)):
    """Renvoie (L, verite, infos) pour un jeu SocioPatterns brut.

    verite = service x jour pour les lieux de travail (repere, pas de verite dans l article).
    """
    fichier_contacts, fichier_meta, avec_verite = JEUX[nom]
    chemin = os.path.join(dossier, fichier_contacts)
    if not os.path.exists(chemin) and os.path.exists(chemin + ".gz"):
        chemin += ".gz"
    contacts = charger_contacts(chemin)
    groupes = charger_metadonnees(os.path.join(dossier, fichier_meta))

    origine = 0 if nom == "HSD11" else origine_par_defaut(contacts)
    if origine:
        contacts = [(t - origine, i, j) for t, i, j in contacts]

    paires = delta_intervalles(contacts, delta)
    fin = max(f for I in paires.values() for d, f in I)
    L = LinkStream(0, fin)
    for (u, v), I in paires.items():
        for d, f in I:
            L.ajouter_lien(u, v, d, f)

    jours = journees(contacts, delta=delta)
    verite = None
    if avec_verite:
        avec_boucles = delta_intervalles(contacts, delta, garder_boucles=True)
        par_noeud_jour = {}
        for (u, v), I in avec_boucles.items():
            for d, f in I:
                j = next(k for k, (a, b) in enumerate(jours) if a <= d <= b)
                for w in {u, v}:
                    par_noeud_jour.setdefault((w, j), []).append((d, f))
        classes = sorted({g for g in groupes.values() if g not in exclure})
        verite = []
        for c in classes:
            for j in range(len(jours)):
                C = Communaute(f"{c}-j{j + 1}")
                for u, g in groupes.items():
                    if g == c and (u, j) in par_noeud_jour:
                        for d, f in fusionner_intervalles(par_noeud_jour[(u, j)]):
                            C.ajouter_membre(u, d, f)
                if C.membres:
                    verite.append(C)

    infos = {
        "jeu": nom, "delta": delta, "origine": origine,
        "contacts": len(contacts), "liens": len(L.E),
        "noeuds": len({w for t, i, j in contacts for w in (i, j)}),
        "jours": len(jours), "groupes": len(set(groupes.values())),
        "communautes_verite": len(verite) if verite is not None else None,
    }
    return L, verite, infos
