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


def positive(x, y):
    mask = (x > 0) & (y > 0)
    if not mask.any():
        raise ValueError("No positive data for logarithmic axes")
    return x[mask], y[mask]


fig, ax = plt.subplots(figsize=(7.2, 5.2))

for w, path in series("fig4b"):
    x, y = positive(*read(path))
    ax.loglog(x, y, "o-", ms=4, label=label(w))
    if w == series("fig4b")[0][0]:
        ax.loglog(x, .28*y[0]*x/x[0], "--", color=".4", label="Slope 1")

ax.set(xlabel=r"$\langle N\rangle$", ylabel=r"$\sigma_N$")
ax.legend(loc="lower right", ncol=2)
save(fig, "fig_4b_number_fluctuations")
