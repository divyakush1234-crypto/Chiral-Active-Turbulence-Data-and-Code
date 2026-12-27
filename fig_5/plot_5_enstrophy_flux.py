"""Plot exported data beside this script. Run with Python 3, NumPy and Matplotlib."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "plots"
OUT.mkdir(exist_ok=True)
plt.rcParams.update({
    "font.size": 12, "axes.labelsize": 15, "axes.linewidth": 1.5,
    "axes.labelweight": "bold", "xtick.direction": "in", "ytick.direction": "in",
    "legend.fontsize": 9, "legend.frameon": False, "pdf.fonttype": 42,
    "axes.prop_cycle": plt.cycler(color=["#174980", "#cd421a", "#008571",
                                         "#8b47a2", "#c18304", "#297cac", "#ad275c"]),
})


def read(path, skip=0):
    data = np.loadtxt(HERE / path, skiprows=skip, ndmin=2)
    if not data.size or not np.isfinite(data).all():
        raise ValueError(f"Empty or non-finite data in {path}")
    return data.T


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=220, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {name} in {OUT}")


def series(prefix):
    pairs = [(float(p.stem.split("_")[-1]), p)
             for p in HERE.glob(prefix + "_[0-9]*.dat")]
    if not pairs:
        raise FileNotFoundError(f"No {prefix} data in {HERE}")
    return sorted(pairs)


def label(value):
    return f"Ω = {value:g}"


fig, ax = plt.subplots(figsize=(7.2, 5.2))

for w, path in series("fig5b"):
    d = read(path)
    mask = d[0] > 0
    ax.semilogx(d[0, mask], d[4, mask] / 1e-6, label=label(w))
ax.axhline(0, color=".5", ls="--", lw=1)

ax.set(xlabel=r"k", ylabel=r"$\Pi_Z(k) / 10^{-6}$")
ax.legend(ncol=2)
save(fig, "fig_5_enstrophy_flux")
