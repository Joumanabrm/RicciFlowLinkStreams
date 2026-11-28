"""Figures demandees par le sujet : courbures, evolution des poids, chirurgie,
communautes dans V x T.  Toutes les fonctions enregistrent un PNG."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt          # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402
import numpy as np                        # noqa: E402

PALETTE = plt.get_cmap("tab20")


def _ax_vxt(ax, communautes, T, noeuds, titre, L=None):
    pos = {u: i for i, u in enumerate(noeuds)}
    if L is not None:   # les interactions en fond (points gris)
        xs, ys = [], []
        for d, f, u, v in L.E:
            for w in (u, v):
                if w in pos:
                    xs.append(d)
                    ys.append(pos[w])
        ax.scatter(xs, ys, s=1.5, color="0.6", zorder=1, linewidths=0)
    for k, C in enumerate(communautes):
        col = PALETTE(k % 20)
        for u, intervalles in C.membres.items():
            if u not in pos:
                continue
            for d, f in intervalles:
                ax.add_patch(Rectangle((d, pos[u] - 0.42), max(f - d, 0.15), 0.84,
                                       facecolor=(*col[:3], 0.55), edgecolor="none", zorder=2))
    ax.set_xlim(*T)
    ax.set_ylim(-1, len(noeuds))
    ax.set_xlabel("temps t")
    ax.set_ylabel("noeud")
    ax.set_title(titre, fontsize=10)


def figure_vxt(paires, T, noeuds, fichier, L=None, titre=None):
    """paires : liste de (titre, communautes), affichees cote a cote."""
    fig, axes = plt.subplots(1, len(paires), figsize=(5.2 * len(paires), 4.6), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, (t, comms) in zip(axes, paires):
        _ax_vxt(ax, comms, T, noeuds, t, L)
    if titre:
        fig.suptitle(titre)
    fig.tight_layout()
    fig.savefig(fichier, dpi=130)
    plt.close(fig)


def figure_courbures(courbures_avant, courbures_apres, types, fichier):
    """Histogrammes de courbure par type d'arete, avant et apres le flot."""
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    bins = np.linspace(-2, 1, 46)
    for ax, (titre, k) in zip(axes, [("avant le flot (r = 0)", courbures_avant),
                                     ("apres le flot", courbures_apres)]):
        for typ, col in [("interaction", "tab:orange"), ("persistance", "tab:gray")]:
            vals = [k[e] for e in k if types[e] == typ]
            ax.hist(vals, bins=bins, alpha=0.6, color=col, label=typ)
        ax.axvline(0, color="black", lw=0.8)
        ax.set_title("Courbure " + titre, fontsize=10)
        ax.set_xlabel("kappa")
        ax.legend()
    axes[0].set_ylabel("nombre d'aretes")
    fig.tight_layout()
    fig.savefig(fichier, dpi=130)
    plt.close(fig)


def figure_poids(historique, etiquette, fichier, max_courbes=40, graine=0):
    """Evolution des poids pendant le flot (iteration r), par classe d'arete.

    etiquette : arete -> nom de classe (ex. « interne », « pont », « persistance »).
    """
    rng = np.random.default_rng(graine)
    aretes = list(historique[0]["poids"])
    classes = sorted({etiquette[e] for e in aretes})
    couleurs = {c: PALETTE(2 * i % 20) for i, c in enumerate(classes)}
    fig, ax = plt.subplots(figsize=(7, 4))
    r = np.arange(1, len(historique) + 1)
    for c in classes:
        es = [e for e in aretes if etiquette[e] == c]
        W = np.array([[h["poids"][e] for h in historique] for e in es])
        for i in rng.choice(len(es), size=min(max_courbes, len(es)), replace=False):
            ax.plot(r, W[i], color=couleurs[c], alpha=0.15, lw=0.8)
        ax.plot(r, np.median(W, axis=0), color=couleurs[c], lw=2.5, label=f"{c} (mediane, n={len(es)})")
    ax.set_yscale("log")
    ax.set_xlabel("iteration du flot r")
    ax.set_ylabel("poids (echelle log)")
    ax.set_title("Evolution des poids pendant le flot de Ricci", fontsize=10)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(fichier, dpi=130)
    plt.close(fig)


def figure_chirurgie(G, seuil, etiquette, fichier):
    """Poids apres le flot, tries, colores par classe ; la ligne est le seuil."""
    aretes = sorted(G.edges(), key=lambda e: G.edges[e]["weight"])
    w = [G.edges[e]["weight"] for e in aretes]
    classes = sorted({etiquette.get(e, etiquette.get((e[1], e[0]))) for e in aretes})
    couleurs = {c: PALETTE(2 * i % 20) for i, c in enumerate(classes)}
    fig, ax = plt.subplots(figsize=(8, 3.8))
    for c in classes:
        idx = [i for i, e in enumerate(aretes) if etiquette.get(e, etiquette.get((e[1], e[0]))) == c]
        ax.scatter(idx, [w[i] for i in idx], s=4, color=couleurs[c], label=c)
    ax.axhline(seuil, color="black", lw=1, label=f"seuil = {seuil:.2f}")
    ax.set_yscale("log")
    ax.set_xlabel("aretes triees par poids")
    ax.set_ylabel("poids apres le flot")
    ax.set_title("Chirurgie : les aretes au-dessus du seuil sont coupees", fontsize=10)
    ax.legend(fontsize=8, markerscale=3)
    fig.tight_layout()
    fig.savefig(fichier, dpi=130)
    plt.close(fig)


def etiqueter_aretes(G, verite):
    """Classe chaque arete du graphe evenementiel avec la verite terrain :
    interaction interne / interaction pont, persistance interne / frontiere."""
    def comms(etat):
        u, t = etat
        a, b = G.nodes[etat].get("intervalle", (t, t))
        m = (a + b) / 2
        return {C.id for C in verite if C.contient(u, m)}

    cache = {x: comms(x) for x in G.nodes}
    etiquette = {}
    for x, y, d in G.edges(data=True):
        meme = bool(cache[x] & cache[y])
        if d["type"] == "interaction":
            etiquette[(x, y)] = "interaction interne" if meme else "interaction pont"
        else:
            etiquette[(x, y)] = "persistance interne" if meme else "persistance frontiere"
    return etiquette
