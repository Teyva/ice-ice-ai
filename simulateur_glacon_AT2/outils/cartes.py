"""Cartes PNG des champs exportés en CSV (x, y, v aux centres des mailles).

    python outils/cartes.py <dossier_resultats>

Produit : s_quasistatique.png (champ de phase à plusieurs instants),
s_et_p_dynamique.png (fissure + pression dans l'eau pendant la dynamique).
"""
import csv, glob, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def lire(path):
    with open(path) as f:
        r = csv.reader(f); next(r)
        a = np.array([[float(x) for x in row] for row in r])
    return a[:, 0], a[:, 1], a[:, 2]


def grille(x, y, v):
    h = np.min(np.diff(np.unique(np.round(x, 9))))
    i = np.round((x - x.min()) / h).astype(int); j = np.round((y - y.min()) / h).astype(int)
    g = np.full((j.max() + 1, i.max() + 1), np.nan); g[j, i] = v
    return g, (x.min() - h / 2, x.max() + h / 2, y.min() - h / 2, y.max() + h / 2)


def main(d):
    fs = sorted(glob.glob(os.path.join(d, "s_quasistatique", "s_*.csv")))
    if fs:
        pick = [fs[k] for k in np.unique(np.linspace(0, len(fs) - 1, min(6, len(fs))).astype(int))]
        fin = os.path.join(d, "s_quasistatique_fin.csv")
        if os.path.exists(fin): pick.append(fin)
        fig, ax = plt.subplots(1, len(pick), figsize=(2.6 * len(pick), 2.9))
        for a, f in zip(np.atleast_1d(ax), pick):
            g, ext = grille(*lire(f))
            a.imshow(g, origin="lower", extent=[e * 1e3 for e in ext], cmap="gray", vmin=0, vmax=1)
            nom = os.path.basename(f)[2:-4].replace("quasistatique_", "")
            a.set_title(f"t = {nom}" if nom != "fin" else "fin", fontsize=9); a.set_xticks([]); a.set_yticks([])
        fig.suptitle("Champ de phase s (noir = rompu) — quasi-statique AT2", fontsize=10)
        fig.tight_layout(); fig.savefig(os.path.join(d, "s_quasistatique.png"), dpi=130); plt.close(fig)
    sd = sorted(glob.glob(os.path.join(d, "s_dyn_*.csv")))
    if sd:
        # l'instantané k correspond à la ligne k de dynamique.csv (colonne t_s)
        tdyn = np.loadtxt(os.path.join(d, "dynamique.csv"), delimiter=",", skiprows=1, usecols=0, ndmin=1)
        pick = [sd[k] for k in np.unique(np.linspace(0, len(sd) - 1, min(5, len(sd))).astype(int))]
        pm = max(np.nanmax(np.abs(lire(f.replace("s_dyn", "p_dyn"))[2])) for f in pick)
        fig, ax = plt.subplots(1, len(pick), figsize=(3 * len(pick), 3.2))
        for a, f in zip(np.atleast_1d(ax), pick):
            gp, ext = grille(*lire(f.replace("s_dyn", "p_dyn")))
            gs, exs = grille(*lire(f))
            a.imshow(gp, origin="lower", extent=[e * 1e3 for e in ext], cmap="RdBu_r", vmin=-pm, vmax=pm)
            a.imshow(gs, origin="lower", extent=[e * 1e3 for e in exs], cmap="gray", vmin=0, vmax=1)
            a.set_xlim(ext[0] * 1e3, ext[1] * 1e3); a.set_ylim(ext[2] * 1e3, ext[3] * 1e3)
            a.set_title(f"t = {tdyn[int(os.path.basename(f)[6:9]) - 1] * 1e6:.0f} µs", fontsize=9); a.set_xticks([]); a.set_yticks([])
        fig.suptitle(f"Dynamique : fissure (gris) et pression dans l'eau (±{pm:.3g} Pa)", fontsize=10)
        fig.tight_layout(); fig.savefig(os.path.join(d, "s_et_p_dynamique.png"), dpi=130); plt.close(fig)


if __name__ == "__main__":
    main(sys.argv[1])
