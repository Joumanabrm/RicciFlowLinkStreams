"""Communaute temporelle C = {(u, I_u)} : un sous-ensemble de V x T."""


class Communaute:

    def __init__(self, identifiant):
        self.id = identifiant
        self.membres = {}   # u -> liste d'intervalles (debut, fin)

    def ajouter_membre(self, u, debut, fin):
        if debut > fin:
            raise ValueError("Intervalle invalide")
        self.membres.setdefault(u, []).append((debut, fin))

    def contient(self, u, t):
        return any(d <= t <= f for d, f in self.membres.get(u, []))

    def membres_a(self, t):
        return {u for u in self.membres if self.contient(u, t)}

    def noeuds(self):
        return set(self.membres)

    def volume(self):
        """Somme des durees d'appartenance (les chevauchements comptes une fois)."""
        from .metriques import duree_intervalles
        return sum(duree_intervalles(I) for I in self.membres.values())

    def etendue(self):
        """(premier instant, dernier instant) de la communaute."""
        bornes = [b for I in self.membres.values() for iv in I for b in iv]
        return (min(bornes), max(bornes)) if bornes else (None, None)

    def afficher(self):
        print(f"Communaute {self.id}")
        for u, intervalles in self.membres.items():
            print(f"  {u} : {intervalles}")

    def __repr__(self):
        return f"Communaute(id={self.id}, |noeuds|={len(self.membres)})"
