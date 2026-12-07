# Images des fissures (coupe xz à mi-hauteur) à partir des dmg_XXX.bin déjà écrits. Lecture seule.
import sys, os, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
R, out = sys.argv[1], sys.argv[2]; n = 262; dx = 0.25
os.makedirs(out, exist_ok=True)
ld = lambda p: np.fromfile(p, dtype=np.float32).reshape(n, n)  # [i=x, k=z]
mat = ld(f"{R}/cube2cm_sans/materiaux.bin"); ice = mat == 3
ii, kk = np.nonzero(ice); lo, hi = ii.min() - 6, ii.max() + 7
states = [("Cœur :\nétat initial (défauts)", f"{R}/cube2cm_coeur/endommagement_initial.bin", "coeur_initial"),
          ("Cœur :\naprès craquement 1 (t = 0,46 s)", f"{R}/cube2cm_coeur/dmg_040.bin", "coeur_evt1"),
          ("Sans défaut :\naprès craquement 1 (t = 0,56 s)", f"{R}/cube2cm_sans/dmg_040.bin", "sans_evt1"),
          ("Sans défaut :\naprès craquement 2 (t = 0,60 s)", f"{R}/cube2cm_sans/dmg_080.bin", "sans_evt2")]
ext = [(lo - n / 2) * dx, (hi - n / 2) * dx, (lo - n / 2) * dx, (hi - n / 2) * dx]
def draw(ax, d, title, vmax):
    im = ax.imshow(d[lo:hi, lo:hi].T, origin="lower", cmap="magma", vmin=0, vmax=vmax, extent=ext)
    ax.contour(ice[lo:hi, lo:hi].T.astype(float), [0.5], colors="c", linewidths=0.8, extent=ext, origin="lower")
    ax.set_title(title, fontsize=9); ax.set_xlabel("x (mm)"); ax.set_ylabel("z (mm)")
    return im
stats = []
for title, p, tag in states:
    d = ld(p); stats.append((tag, float(d.max()), int((d > 0.5).sum())))
    fig, axs = plt.subplots(1, 2, figsize=(9, 4.2))
    fig.colorbar(draw(axs[0], d, title + "\nd de 0 à 1", 1.0), ax=axs[0], label="endommagement d")
    fig.colorbar(draw(axs[1], d, "même coupe, échelle 0 à 0,2\n(zones qui commencent à s'endommager)", 0.2), ax=axs[1], label="d")
    fig.tight_layout(); fig.savefig(f"{out}/fissures_{tag}.png", dpi=130); plt.close(fig)
fig, axs = plt.subplots(2, 4, figsize=(17, 8.6))
for j, (title, p, tag) in enumerate(states):
    d = ld(p)
    im1 = draw(axs[0, j], d, title + "\n(d de 0 à 1)", 1.0)
    im2 = draw(axs[1, j], d, "échelle 0 à 0,2", 0.2)
fig.colorbar(im1, ax=axs[0, :].tolist(), shrink=0.8, label="d (fissure si d > 0,5)")
fig.colorbar(im2, ax=axs[1, :].tolist(), shrink=0.8, label="d")
fig.suptitle("Cube de glace 2 cm dans l'eau, GPU dx = 0,25 mm : endommagement dans la coupe xz à mi-hauteur (y = 0)", fontsize=12)
fig.savefig(f"{out}/planche_fissures.png", dpi=110); plt.close(fig)
with open(f"{out}/stats.csv", "w") as f:
    f.write("etat,d_max,mailles_d_sup_0.5\n"); [f.write(f"{t},{m:.3f},{c}\n") for t, m, c in stats]
for s in stats: print(*s)
