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


def label(value):
    return f"Ω = {value:g}"


fig, ax = plt.subplots(figsize=(7.2, 5.2))

w, p, beta, lo, hi = read("fig6a.dat")
for value in np.unique(w):
    m = w == value
    ax.errorbar(p[m], beta[m], yerr=[lo[m], hi[m]], fmt="o", ms=5, mfc="none",
                capsize=3, label=label(value))
ax.plot([0, 6], [0, 3], "--", color=".3", label="p/2")

ax.set(xlabel=r"p", ylabel=r"$\beta_p=\hat{\zeta}_p/\hat{\zeta}_2$")
ax.legend(loc="upper left", ncol=2)
save(fig, "fig_6a_exponent_ratios")
