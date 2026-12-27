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

right = ax.twinx()
for axis, key, color, title in [(ax, "red", "#bd3522", "Effective Reynolds number"),
                                (right, "blue", "#135693", "Okubo–Weiss skewness")]:
    x, y = read(f"fig4h_{key}.dat")
    axis.plot(x, y, "o-", color=color)
    axis.set_ylabel(title, color=color)
    axis.tick_params(axis="y", colors=color)

ax.set(xlabel=r"Ω", ylabel=r"Effective Reynolds number")
save(fig, "fig_4h_reynolds_skewness")
