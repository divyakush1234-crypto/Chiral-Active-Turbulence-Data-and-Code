from pathlib import Path
import matplotlib
matplotlib.use("Agg")
here = Path(__file__).resolve().parent
out = here.parent / "plots"
out.mkdir(exist_ok=True)
import numpy as np
import matplotlib.pyplot as plt

from scipy.optimize import curve_fit
from matplotlib.container import ErrorbarContainer
from matplotlib.legend_handler import HandlerErrorbar
from matplotlib.ticker import LogLocator, NullFormatter


# ============================================================
# EASY SETTINGS
# ============================================================

# Thickness of ALL fitted lines, in points.
# Smaller value = thinner fitted lines.
FIT_LINEWIDTH = 2.5

# Width of the shaded bands:
# 0.08 means 8 percent above and below the fitted curve.
# Use 0.04 for narrower shading.
SHADE_FRACTION = 0.08

# Transparency of the shaded bands:
# Smaller value = lighter shading.
SHADE_ALPHA = 0.14


# ============================================================
# Global plotting settings
# ============================================================

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.sans-serif": ["DejaVu Sans"],
    "font.weight": "bold",
    "axes.labelweight": "bold",
    "axes.linewidth": 4.0,
    "xtick.major.width": 4.0,
    "ytick.major.width": 4.0,
    "xtick.minor.width": 2.5,
    "ytick.minor.width": 2.5,
    "mathtext.fontset": "custom",
    "mathtext.rm": "DejaVu Sans",
    "mathtext.it": "DejaVu Sans:italic",
    "mathtext.bf": "DejaVu Sans:bold",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


# ============================================================
# Dataset 1
# Columns:
# Omega, velocity length, error, density length, error
# System size: L = 512
# ============================================================

table = np.loadtxt(here / "fig4f.dat", ndmin=2)
data_1 = table[:, :5]

omega_1 = data_1[:, 0]

L_1 = 512.0

ell_v = data_1[:, 1] / L_1
err_v = data_1[:, 2] / L_1

ell_rho = data_1[:, 3] / L_1
err_rho = data_1[:, 4] / L_1


# ============================================================
# Dataset 2
# Columns:
# Omega, Delta-rho length, error, vorticity length, error
# System size: L = 1024
# ============================================================

data_2 = table[:, [0, 5, 6, 7, 8]]
# Additional row explicitly supplied in the original Python_4f.py, dataset 2.
if not np.any(np.isclose(data_2[:, 0], 0.09)):
    data_2 = np.vstack([data_2, [0.09, 61.81, 1.881, 19.95, 2.890]])
    data_2 = data_2[data_2[:, 0].argsort()]

omega_2 = data_2[:, 0]

L_2 = 1024.0

ell_drho = data_2[:, 1] / L_2
err_drho = data_2[:, 2] / L_2

ell_omega = data_2[:, 3] / L_2
err_omega = data_2[:, 4] / L_2


# ============================================================
# Print normalized data
# ============================================================

print("\nDATASET 1: normalized by L = 512")
print("=" * 82)

print(
    f"{'Omega':>10s}{'ell_v*':>16s}{'err_v':>16s}"
    f"{'ell_rho*':>16s}{'err_rho':>16s}"
)

for i in range(len(omega_1)):
    print(
        f"{omega_1[i]:10.2f}{ell_v[i]:16.7f}{err_v[i]:16.7f}"
        f"{ell_rho[i]:16.7f}{err_rho[i]:16.7f}"
    )

print("\nDATASET 2: normalized by L = 1024")
print("=" * 82)

print(
    f"{'Omega':>10s}{'ell_drho*':>16s}{'err_drho':>16s}"
    f"{'ell_omega*':>16s}{'err_omega':>16s}"
)

for i in range(len(omega_2)):
    print(
        f"{omega_2[i]:10.2f}{ell_drho[i]:16.7f}{err_drho[i]:16.7f}"
        f"{ell_omega[i]:16.7f}{err_omega[i]:16.7f}"
    )


# ============================================================
# Fixed-power weighted fit: y = A * Omega**power
# ============================================================

def fixed_power_fit(omega, y, yerr, power):
    omega = np.asarray(omega, dtype=float)
    y = np.asarray(y, dtype=float)
    yerr = np.asarray(yerr, dtype=float)

    if np.any(omega <= 0.0):
        raise ValueError("All Omega values must be positive.")

    if np.any(y <= 0.0):
        raise ValueError("All length scales must be positive.")

    if np.any(yerr <= 0.0):
        raise ValueError("All error values must be positive.")

    basis = omega**power
    weights = 1.0 / yerr**2

    denominator = np.sum(weights * basis**2)

    A = np.sum(weights * basis * y) / denominator
    A_error = np.sqrt(1.0 / denominator)

    residuals = y - A * basis

    chi_squared = np.sum((residuals / yerr)**2)
    dof = len(y) - 1

    reduced_chi_squared = (
        chi_squared / dof if dof > 0 else np.nan
    )

    residual_sum = np.sum(residuals**2)
    total_sum = np.sum((y - np.mean(y))**2)

    r_squared = (
        1.0 - residual_sum / total_sum
        if total_sum > 0 else np.nan
    )

    return A, A_error, r_squared, reduced_chi_squared


# ============================================================
# Crossover fit: y = c0 / sqrt(1 + c1 * Omega**2)
# ============================================================

def crossover_fit_function(omega, c0, c1):
    omega = np.asarray(omega, dtype=float)
    return c0 / np.sqrt(1.0 + c1 * omega**2)


def weighted_crossover_fit(omega, y, yerr):
    omega = np.asarray(omega, dtype=float)
    y = np.asarray(y, dtype=float)
    yerr = np.asarray(yerr, dtype=float)

    if np.any(omega < 0.0):
        raise ValueError("All Omega values must be non-negative.")

    if np.any(y <= 0.0):
        raise ValueError("All fitted length scales must be positive.")

    if np.any(yerr <= 0.0):
        raise ValueError("All fitting errors must be positive.")

    initial_guess = (
        np.max(y),
        1.0 / np.mean(omega**2),
    )

    parameters, covariance = curve_fit(
        crossover_fit_function,
        omega,
        y,
        sigma=yerr,
        p0=initial_guess,
        bounds=([0.0, 0.0], [np.inf, np.inf]),
        absolute_sigma=True,
        maxfev=100000,
    )

    c0, c1 = parameters
    c0_error, c1_error = np.sqrt(np.diag(covariance))

    residuals = y - crossover_fit_function(omega, c0, c1)

    chi_squared = np.sum((residuals / yerr)**2)
    dof = len(y) - 2

    reduced_chi_squared = (
        chi_squared / dof if dof > 0 else np.nan
    )

    residual_sum = np.sum(residuals**2)
    total_sum = np.sum((y - np.mean(y))**2)

    r_squared = (
        1.0 - residual_sum / total_sum
        if total_sum > 0 else np.nan
    )

    return (
        c0,
        c0_error,
        c1,
        c1_error,
        r_squared,
        reduced_chi_squared,
    )


# ============================================================
# Fit velocity and one-species density
# ============================================================

A_v, A_v_error, r2_v, chi2_v = fixed_power_fit(
    omega_1, ell_v, err_v, power=-1.0
)

A_rho, A_rho_error, r2_rho, chi2_rho = fixed_power_fit(
    omega_1, ell_rho, err_rho, power=-1.0
)


# ============================================================
# Delta-rho: preserve the existing exploratory fit
#
# Start from the third data point and screen large residuals.
# This affects fitting only. ALL data points remain visible.
# Exclusions reflect model disagreement, not verified errors.
# ============================================================

DRHO_START_INDEX = 2
DRHO_RESIDUAL_LIMIT = 3.0
DRHO_MIN_POINTS = 4

drho_candidate_mask = (
    np.arange(len(omega_2)) >= DRHO_START_INDEX
)

drho_fit_mask = drho_candidate_mask.copy()

drho_original_result = weighted_crossover_fit(
    omega_2[drho_candidate_mask],
    ell_drho[drho_candidate_mask],
    err_drho[drho_candidate_mask],
)

drho_rejection_log = []

while True:
    (
        b0_drho,
        b0_drho_error,
        b1_drho,
        b1_drho_error,
        r2_drho,
        chi2_drho,
    ) = weighted_crossover_fit(
        omega_2[drho_fit_mask],
        ell_drho[drho_fit_mask],
        err_drho[drho_fit_mask],
    )

    drho_prediction = crossover_fit_function(
        omega_2, b0_drho, b1_drho
    )

    drho_scaled_residual = (
        ell_drho - drho_prediction
    ) / err_drho

    active_indices = np.flatnonzero(drho_fit_mask)

    worst_index = active_indices[
        np.argmax(
            np.abs(drho_scaled_residual[active_indices])
        )
    ]

    if abs(drho_scaled_residual[worst_index]) <= DRHO_RESIDUAL_LIMIT:
        break

    if len(active_indices) <= DRHO_MIN_POINTS:
        print(
            "Delta-rho screening stopped at the minimum "
            "number of points."
        )
        break

    drho_rejection_log.append(
        (
            omega_2[worst_index],
            drho_scaled_residual[worst_index],
        )
    )

    drho_fit_mask[worst_index] = False


# ============================================================
# Fit vorticity using all its data points
# ============================================================

(
    a0_omega,
    a0_omega_error,
    a1_omega,
    a1_omega_error,
    r2_omega,
    chi2_omega,
) = weighted_crossover_fit(
    omega_2, ell_omega, err_omega
)


# ============================================================
# Print fitting results and selection
# ============================================================

print("\nDELTA-RHO FIT SELECTION")
print("Fitted Omega:", omega_2[drho_fit_mask])
print("Before fit range:", omega_2[~drho_candidate_mask])
print(
    "Screened out:",
    omega_2[drho_candidate_mask & ~drho_fit_mask],
)

for rejected_omega, residual_at_removal in drho_rejection_log:
    print(
        f"Removed from fit: Omega={rejected_omega:.2f}, "
        f"residual/error={residual_at_removal:+.3f} at removal"
    )

print(
    f"Reduced chi^2 before screening: "
    f"{drho_original_result[-1]:.6f}"
)

print(
    f"Reduced chi^2 on selected points: {chi2_drho:.6f}"
)

print(
    "Delta-rho statistics and parameter errors "
    "are conditional on selection."
)

print(
    "All observations remain displayed; exclusions are exploratory."
)

print("\nWEIGHTED FITTING RESULTS")
print("=" * 100)

print(
    f"Velocity: A = {A_v:.8f} +/- {A_v_error:.8f}, "
    f"R^2 = {r2_v:.6f}, reduced chi^2 = {chi2_v:.6f}"
)

print(
    f"Density: A = {A_rho:.8f} +/- {A_rho_error:.8f}, "
    f"R^2 = {r2_rho:.6f}, reduced chi^2 = {chi2_rho:.6f}"
)

print(
    "Delta-rho: b0 / sqrt(1 + b1 * Omega^2)\n"
    f"  b0 = {b0_drho:.8f} +/- {b0_drho_error:.8f}\n"
    f"  b1 = {b1_drho:.8f} +/- {b1_drho_error:.8f}\n"
    f"  R^2 = {r2_drho:.6f}, reduced chi^2 = {chi2_drho:.6f}"
)

print(
    "Vorticity: a0 / sqrt(1 + a1 * Omega^2)\n"
    f"  a0 = {a0_omega:.8f} +/- {a0_omega_error:.8f}\n"
    f"  a1 = {a1_omega:.8f} +/- {a1_omega_error:.8f}\n"
    f"  R^2 = {r2_omega:.6f}, reduced chi^2 = {chi2_omega:.6f}"
)


# ============================================================
# SAME x-axis range for EVERY fitted curve
# Extension outside the fitted data range is extrapolation.
# ============================================================

X_MIN = 0.045
X_MAX = 0.55

omega_fit = np.geomspace(X_MIN, X_MAX, 1000)

fit_v = A_v / omega_fit
fit_rho = A_rho / omega_fit

fit_drho = crossover_fit_function(
    omega_fit, b0_drho, b1_drho
)

fit_omega = crossover_fit_function(
    omega_fit, a0_omega, a1_omega
)


# ============================================================
# Original colors
# ============================================================

velocity_color = "#E00D7D"
density_color = "#21C3B8"
drho_color = "#F28E2B"
vorticity_color = "#4E79A7"

velocity_dark = "#8A084B"
density_dark = "#087C75"
drho_dark = "#A75308"
vorticity_dark = "#294E75"


# ============================================================
# Create figure
# ============================================================

fig, ax = plt.subplots(figsize=(12.0, 7.0))


# ============================================================
# Shaded regions around fitted curves
#
# CHANGE THE LAST TWO NUMBERS to change the shaded Omega range.
# These visual ranges do not change the data used for fitting.
# The bands are visual highlights, not confidence intervals.
# ============================================================

shade_specs = [
    # Curve,    color,            Omega start, Omega end
    (fit_v,     velocity_color,   0.05,        0.50),
    (fit_rho,   density_color,    0.05,        0.50),
    (fit_drho,  drho_color,       0.06,        0.50),
    (fit_omega, vorticity_color,  0.05,        0.50),
]

for fitted_values, curve_color, omega_start, omega_end in shade_specs:
    shade_mask = (
        (omega_fit >= omega_start)
        & (omega_fit <= omega_end)
    )

    ax.fill_between(
        omega_fit[shade_mask],
        fitted_values[shade_mask] * (1.0 - SHADE_FRACTION),
        fitted_values[shade_mask] * (1.0 + SHADE_FRACTION),
        color=curve_color,
        alpha=SHADE_ALPHA,
        edgecolor="none",
        linewidth=0,
        zorder=1,
        label="_nolegend_",
    )


# ============================================================
# Plot ALL measured data with error bars
# ============================================================

velocity_errorbar = ax.errorbar(
    omega_1, ell_v, yerr=err_v,
    fmt="o",
    linestyle="none",
    markersize=13,
    markerfacecolor="white",
    markeredgecolor=velocity_dark,
    markeredgewidth=2.8,
    ecolor=velocity_dark,
    elinewidth=2.5,
    capsize=7,
    capthick=2.5,
    zorder=10,
)

density_errorbar = ax.errorbar(
    omega_1, ell_rho, yerr=err_rho,
    fmt="s",
    linestyle="none",
    markersize=13,
    markerfacecolor="white",
    markeredgecolor=density_dark,
    markeredgewidth=2.8,
    ecolor=density_dark,
    elinewidth=2.5,
    capsize=7,
    capthick=2.5,
    zorder=10,
)

# All ten Delta-rho observations use the same orange style.
drho_errorbar = ax.errorbar(
    omega_2, ell_drho, yerr=err_drho,
    fmt="D",
    linestyle="none",
    markersize=12,
    markerfacecolor="white",
    markeredgecolor=drho_dark,
    markeredgewidth=2.8,
    ecolor=drho_dark,
    elinewidth=2.5,
    capsize=7,
    capthick=2.5,
    zorder=10,
)

vorticity_errorbar = ax.errorbar(
    omega_2, ell_omega, yerr=err_omega,
    fmt="^",
    linestyle="none",
    markersize=13,
    markerfacecolor="white",
    markeredgecolor=vorticity_dark,
    markeredgewidth=2.8,
    ecolor=vorticity_dark,
    elinewidth=2.5,
    capsize=7,
    capthick=2.5,
    zorder=10,
)


# ============================================================
# Fitted lines
#
# FIT_LINEWIDTH controls the thickness of all four curves.
# Every curve spans the full common x-axis range.
# ============================================================

ax.plot(
    omega_fit, fit_v,
    color=velocity_color,
    linestyle="-",
    linewidth=FIT_LINEWIDTH,
    zorder=5,
)

ax.plot(
    omega_fit, fit_rho,
    color=density_color,
    linestyle="--",
    linewidth=FIT_LINEWIDTH,
    zorder=5,
)

ax.plot(
    omega_fit, fit_drho,
    color=drho_color,
    linestyle="-.",
    linewidth=FIT_LINEWIDTH,
    zorder=5,
)

ax.plot(
    omega_fit, fit_omega,
    color=vorticity_color,
    linestyle=":",
    linewidth=FIT_LINEWIDTH,
    zorder=5,
)


# ============================================================
# Axes, labels, limits, and ticks
# ============================================================

ax.set_xscale("log")
ax.set_yscale("log")

ax.set_xlim(X_MIN, X_MAX)
ax.set_ylim(0.005, 0.15)

ax.set_xlabel(
    r"$\mathbf{\Omega}$",
    fontsize=40,
    fontweight="bold",
    fontname="DejaVu Sans",
    labelpad=14,
)

ax.set_ylabel(
    r"$\boldsymbol{\ell_x^{*}}$",
    fontsize=40,
    fontweight="bold",
    fontname="DejaVu Sans",
    rotation=90,
    labelpad=8,
)

ax.xaxis.set_label_coords(0.5, -0.095)
ax.yaxis.set_label_coords(-0.22, 0.50)

ax.set_xticks([0.05, 0.10, 0.20, 0.50])
ax.set_xticklabels(["0.05", "0.10", "0.20", "0.50"])

ax.set_yticks([0.005, 0.01, 0.02, 0.05, 0.10])
ax.set_yticklabels(["0.005", "0.01", "0.02", "0.05", "0.10"])

ax.xaxis.set_minor_locator(
    LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1)
)

ax.yaxis.set_minor_locator(
    LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1)
)

ax.xaxis.set_minor_formatter(NullFormatter())
ax.yaxis.set_minor_formatter(NullFormatter())

ax.tick_params(
    axis="both",
    which="major",
    direction="in",
    length=9,
    width=4.0,
    labelsize=26,
    pad=8,
    top=True,
    right=True,
)

ax.tick_params(
    axis="both",
    which="minor",
    direction="in",
    length=4,
    width=2.5,
    top=True,
    right=True,
)

for tick_label in ax.get_xticklabels() + ax.get_yticklabels():
    tick_label.set_fontfamily("DejaVu Sans")
    tick_label.set_fontweight("bold")
    tick_label.set_fontsize(26)

for spine in ax.spines.values():
    spine.set_linewidth(4.0)
    spine.set_color("black")

ax.grid(
    True,
    which="major",
    linestyle="--",
    linewidth=0.6,
    alpha=0.35,
    zorder=0,
)

ax.grid(
    True,
    which="minor",
    linestyle=":",
    linewidth=0.4,
    alpha=0.20,
    zorder=0,
)


# ============================================================
# Legend
# ============================================================

legend_handles = [
    velocity_errorbar,
    density_errorbar,
    drho_errorbar,
    vorticity_errorbar,
]

legend_labels = [
    r"$\boldsymbol{\ell_{U}^{*}\sim\Omega^{-1}}$",
    r"$\boldsymbol{\ell_{\rho}^{*}\sim\Omega^{-1}}$",
    r"$\boldsymbol{\ell_{\Delta\rho}^{*}=b_0/\sqrt{1+b_1\Omega^2}}$",
    r"$\boldsymbol{\ell_{\omega}^{*}=a_0/\sqrt{1+a_1\Omega^2}}$",
]

legend = ax.legend(
    handles=legend_handles,
    labels=legend_labels,
    loc="upper left",
    bbox_to_anchor=(1.025, 1.00),
    ncol=1,
    numpoints=2,
    frameon=False,
    markerscale=1.20,
    handlelength=1.80,
    handletextpad=0.65,
    labelspacing=0.62,
    borderaxespad=0.0,
    handler_map={
        ErrorbarContainer: HandlerErrorbar(
            xerr_size=0.0,
            yerr_size=0.58,
            marker_pad=0.25,
            numpoints=1,
        )
    },
    prop={
        "family": "DejaVu Sans",
        "size": 20,
        "weight": "bold",
    },
)

for legend_text in legend.get_texts():
    legend_text.set_fontfamily("DejaVu Sans")
    legend_text.set_fontweight("bold")
    legend_text.set_fontsize(20)


# ============================================================
# State the fitting subset while displaying all observations
# ============================================================

fit_omega_text = ", ".join(
    f"{value:.2f}" for value in omega_2[drho_fit_mask]
)


ax.text(
    1.025, 0.20,
    f"Shading: +/-{100 * SHADE_FRACTION:g}% visual highlight\n"
    "(not a confidence interval).",
    transform=ax.transAxes,
    ha="left",
    va="top",
    fontsize=11,
    fontweight="normal",
    color="black",
    linespacing=1.4,
)


# ============================================================
# Layout, save, and display
# ============================================================

fig.subplots_adjust(
    left=0.14,
    right=0.63,
    bottom=0.16,
    top=0.97,
)

for ext in ("pdf", "png"):
    fig.savefig(out / f"fig_4f_lengths.{ext}", dpi=220, bbox_inches="tight")
plt.close(fig)
