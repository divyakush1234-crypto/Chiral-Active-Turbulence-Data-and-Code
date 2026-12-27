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


PAIRS = [('vorticity_om_0.01_v_0.5.dat', 'streamline_om_0.01_v_0.5.dat', 'Ω = 0.01   ·   v₀ = 0.5'), ('vorticity_om_0.01_v_1.0.dat', 'streamline_om_0.01_v_1.0.dat', 'Ω = 0.01   ·   v₀ = 1.0'), ('vorticity_om_0.05_v_0.5.dat', 'streamline_om_0.05_v_0.5.dat', 'Ω = 0.05   ·   v₀ = 0.5'), ('vorticity_om_0.05_v_1.0.dat', 'streamline_om_0.05_v_1.0.dat', 'Ω = 0.05   ·   v₀ = 1.0')]


def grid(filename, column):
    data = read(filename)
    x, y = data[:2].astype(int) - 1
    if not np.array_equal(data[:2], np.array([x, y])+1) or min(x.min(), y.min()) < 0:
        raise ValueError(f"Expected one-based integer coordinates in {filename}")
    a = np.full((y.max()+1, x.max()+1), np.nan)
    a[y, x] = data[column]
    if a.size != len(x) or np.isnan(a).any():
        raise ValueError(f"Incomplete or repeated coordinates in {filename}")
    return a


# Scalar column 3, total orientation column 4 in radians.
frames = [(grid(a, 2), grid(b, 3), caption) for a, b, caption in PAIRS]
limit = max(np.max(np.abs(a)) for a, _, _ in frames) or 1
fig, axes = plt.subplots(2, 2, figsize=(9, 8.2), layout="constrained")
for ax, (field, theta, caption) in zip(axes.flat, frames):
    if field.shape != theta.shape:
        raise ValueError(f"Grid mismatch for {caption}")
    ny, nx = field.shape
    image = ax.imshow(field, origin="lower", extent=(.5, nx+.5, .5, ny+.5),
                      cmap="RdBu_r", vmin=-limit, vmax=limit, interpolation="nearest")
    ax.streamplot(np.arange(1, nx+1), np.arange(1, ny+1),
                  np.cos(theta), np.sin(theta), color="#151922",
                  linewidth=.48, arrowsize=.62, density=1.25)
    ax.set(title=caption, xlim=(.5, nx+.5), ylim=(.5, ny+.5))
fig.supxlabel("x")
fig.supylabel("y")
fig.colorbar(image, ax=axes, shrink=.78, label="ω")
save(fig, "fig_2_vorticity")
