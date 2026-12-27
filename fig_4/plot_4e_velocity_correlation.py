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


# Cfn.20 and fig4e files both require raw distance in column 1.
L = 512.0
inputs = {float(p.parent.name[3:]): p for p in HERE.glob("om_*/Cfn.20")}
inputs.update({float(p.stem[6:]): p for p in HERE.glob("fig4e_[0-9]*.dat")})
if not inputs:
    raise SystemExit("Missing Figure 4e data. Add fig_4/om_0.05/Cfn.20 or "
                     "fig_4/fig4e_0.05.dat for each Ω (columns r, C_U).")

fig, ax = plt.subplots(figsize=(7.2, 5.2))

ins = ax.inset_axes([.56, .49, .40, .43])
for w, path in sorted(inputs.items()):
    r, c = read(path)[:2]
    x = r / L
    ax.plot(x, c, label=label(w))
    ins.plot(w*x, c)
ins.set_xlabel("Ω r/L", fontsize=10)
ins.tick_params(labelsize=8)

ax.set(xlabel=r"r/L", ylabel=r"$C_U(r/L)$")
ax.legend(loc="lower left", ncol=2)
save(fig, "fig_4e_velocity_correlation")
