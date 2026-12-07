"""Link stream instantane ou intervalle : L = (T, V, E).

Reprise de LinkStream.py (depot Link_Stream_Community) avec la meme API en francais.
Ajout : un index par noeud, pour que voisins() et degre() ne parcourent plus
tous les liens a chaque appel (indispensable sur les flots Mosaic de plusieurs
milliers d'interactions).
"""

import math

from bisect import bisect_left, bisect_right


class LinkStream:

    def __init__(self, debut=None, fin=None):
        if debut is not None and fin is not None and debut > fin:
            raise ValueError("Intervalle temporel invalide")
        self.T = (debut, fin)
        self.V = set()
        self.E = []            # liste de (debut, fin, u, v)
        self._par_noeud = {}   # u -> liste de (debut, fin, v)

    # ------------------------------------------------------------------ construction

    def ajouter_noeud(self, u):
        self.V.add(u)
        self._par_noeud.setdefault(u, [])

    def ajouter_lien(self, u, v, debut, fin=None):
        if fin is None:
            fin = debut
        if u == v:
            raise ValueError("Les boucles ne sont pas autorisees")
        if debut > fin:
            raise ValueError("Intervalle de lien invalide")
        if not (self.T[0] <= debut <= fin <= self.T[1]):
            raise ValueError("Interaction hors de T")
        self.ajouter_noeud(u)
        self.ajouter_noeud(v)
        self.E.append((debut, fin, u, v))
        self._par_noeud[u].append((debut, fin, v))
        self._par_noeud[v].append((debut, fin, u))

    @classmethod
    def depuis_liste(cls, liens, debut=None, fin=None):
        """liens : iterable de (u, v, t) ou (u, v, debut, fin)."""
        liens = [tuple(l) for l in liens]
        norm = []
        for l in liens:
            if len(l) == 3:
                u, v, t = l
                norm.append((float(t), float(t), u, v))
            else:
                u, v, d, f = l
                norm.append((float(d), float(f), u, v))
        if debut is None:
            debut = min(l[0] for l in norm)
        if fin is None:
            fin = max(l[1] for l in norm)
        L = cls(debut, fin)
        for d, f, u, v in norm:
            L.ajouter_lien(u, v, d, f)
        return L

    # ------------------------------------------------------------------ requetes

    def liens_a(self, t):
        if not self.T[0] <= t <= self.T[1]:
            raise ValueError("Instant hors de T")
        return {frozenset((u, v)) for d, f, u, v in self.E if d <= t <= f}

    def voisins(self, u, t):
        if u not in self.V:
            raise ValueError("Noeud inconnu")
        return {v for d, f, v in self._par_noeud[u] if d <= t <= f}

    def degre(self, u, t):
        return len(self.voisins(u, t))

    def liens_du_noeud(self, u):
        return self._par_noeud.get(u, [])

    def instants_evenements(self):
        """Tous les instants ou un lien commence ou se termine (tries)."""
        instants = set()
        for d, f, u, v in self.E:
            instants.add(d)
            instants.add(f)
        return sorted(instants)

    def instants_actifs(self, u, evenements=None):
        """Instants d'evenements ou u a au moins un voisin (tries).

        Meme resultat que la boucle `degre(u, t) > 0` de la version d'origine,
        mais en O(deg(u) log |evenements|) grace a une recherche dichotomique.
        """
        if evenements is None:
            evenements = self.instants_evenements()
        actifs = set()
        for d, f, v in self._par_noeud.get(u, []):
            i = bisect_left(evenements, d)
            j = bisect_right(evenements, f)
            actifs.update(evenements[i:j])
        return sorted(actifs)

    # ------------------------------------------------------------------ transformations

    def transformer_temps(self, decalage=0.0, facteur=1.0):
        """Nouveau link stream ou chaque t devient facteur * t + decalage."""
        a, b = self.T
        L2 = LinkStream(facteur * a + decalage, facteur * b + decalage)
        for d, f, u, v in self.E:
            L2.ajouter_lien(u, v, facteur * d + decalage, facteur * f + decalage)
        return L2

    def delta_transformation(self, delta):
        """Definition 1.c (Waffo Kemgne et al.) : (u, v, t) -> (u, v, t, t + delta).

        Les liens deja intervalles sont conserves.  La fin est bornee par la fin de T
        (sinon le lien sortirait de la periode d'observation).
        """
        a, b = self.T
        L2 = LinkStream(a, b)
        for u in self.V:
            L2.ajouter_noeud(u)
        for d, f, u, v in self.E:
            if d == f:
                f = min(d + delta, b)
            L2.ajouter_lien(u, v, d, f)
        return L2

    def echantillonner(self, pas):
        """Inverse approche de delta_transformation : link stream a durees -> instantane.

        Un lien (u, v, d, f) avec d < f devient des contacts instantanes aux instants
        d, d + pas, d + 2 pas, ... strictement avant f (au moins un contact, en d).
        Une longue duree devient ainsi plusieurs relations entre les memes noeuds a
        des moments differents. Les liens deja instantanes sont gardes tels quels.

        L'aller-retour n'est pas exact : on perd l'instant precis a l'interieur
        d'un pas, et un contact repete dans la meme fenetre de duree n'est vu qu'une
        fois apres une delta_transformation.
        """
        if pas <= 0:
            raise ValueError("Le pas doit etre > 0")
        a, b = self.T
        L2 = LinkStream(a, b)
        for u in self.V:
            L2.ajouter_noeud(u)
        vus = set()
        for d, f, u, v in self.E:
            instants = [d] if d == f else \
                [round(d + i * pas, 10) for i in range(max(1, math.ceil((f - d) / pas - 1e-12)))]
            for t in instants:
                cle = (min(str(u), str(v)), max(str(u), str(v)), t)
                if cle not in vus:          # un meme contact n'est garde qu'une fois
                    vus.add(cle)
                    L2.ajouter_lien(u, v, t)
        return L2

    def est_instantane(self):
        return all(d == f for d, f, u, v in self.E)

    # ------------------------------------------------------------------ E/S

    def charger(self, fichier):
        """Format texte : 't u v' (instantane) ou 'debut fin u v' (intervalle)."""
        liens = []
        with open(fichier, "r", encoding="utf-8") as f:
            for numero, ligne in enumerate(f, start=1):
                ligne = ligne.strip()
                if not ligne or ligne.startswith("#"):
                    continue
                valeurs = ligne.split()
                if len(valeurs) == 3:
                    t, u, v = valeurs
                    liens.append((float(t), float(t), u, v))
                elif len(valeurs) == 4:
                    d, fi, u, v = valeurs
                    liens.append((float(d), float(fi), u, v))
                else:
                    raise ValueError(f"Ligne {numero} invalide : {ligne}")
        if self.T[0] is None or self.T[1] is None:
            self.T = (min(l[0] for l in liens), max(l[1] for l in liens))
        for d, fi, u, v in liens:
            self.ajouter_lien(u, v, d, fi)
        return self

    def sauvegarder(self, fichier):
        with open(fichier, "w", encoding="utf-8") as f:
            for d, fi, u, v in self.E:
                f.write(f"{d} {fi} {u} {v}\n")

    def afficher(self):
        print("Intervalle temporel :", self.T)
        print("Noeuds :", self.V)
        print("Interactions :")
        for d, fi, u, v in self.E:
            print(f"  {u} -- {v} : [{d}, {fi}]")

    def __repr__(self):
        return f"LinkStream(T={self.T}, |V|={len(self.V)}, |E|={len(self.E)})"
