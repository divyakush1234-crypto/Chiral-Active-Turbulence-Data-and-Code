# Competing Chirality and Alignment Generate Active Turbulence

This collection contains 76 numerical tables and Python plotting scripts for selected figures. It plots exported measurements. The simulation solver and the raw time series used for the multiscaling fits are outside this collection.

## Quick start

Open a terminal in the folder containing this README. Install Python 3 and run

```bash
python3 -m pip install -r requirements.txt
python3 run_all.py
```

For a single panel, run for example

```bash
python3 fig_6/plot_6a_exponent_ratios.py
```

Scripts locate the data relative to their own file. Each writes a PNG and PDF to the top-level plots directory. Rerunning replaces the corresponding plots. No custom style module is required. The batch runner skips panel 4e when its correlation data are absent. With the supplied files it makes 16 plots, including a separate enstrophy flux plot.

## Guide to the tables

Ω denotes the rotation frequency magnitude and v₀ the self-propulsion speed. Columns below are listed from left to right. Tables are whitespace separated. Files for different Ω values use the numeric suffix in their filenames unless specified otherwise.

| Folder | Tables | What is included |
| --- | ---: | --- |
| [fig_1](fig_1/) | 8 | Panel 1a and three states for 1b |
| [fig_2](fig_2/) | 12 | Density difference, vorticity and orientation at Ω = 0.01 and 0.05 for v₀ = 0.5 and 1.0 |
| [fig_3](fig_3/) | 8 | Density difference and orientation at t, t+11, t+80 and t+130 |
| [fig_4](fig_4/) | 26 | Panels a–d and f–h |
| [fig_5](fig_5/) | 14 | Spectra and fluxes for a–b. No separate snapshots for c–d |
| [fig_6](fig_6/) | 8 | Multiscaling and hyperflatness |

### Figures 1–3

The spatial scripts pair fields by state, parameters or time. The first two columns give one-based x and y coordinates on a 512 × 512 grid. Density and vorticity tables supply Δρ and ω respectively in column 3. Following the supplied orientation convention, the streamline and direction tables use column 4 as θ in radians. Streamlines follow (cos θ, sin θ). Each group shares a symmetric colour scale. Figure 3 at t uses the same fields as Figure 1a.

### Figure 4

| Panel | File pattern | Columns |
| --- | --- | --- |
| a | fig4a.dat | Ω, then segregation and error pairs for v₀ = 1.0, 0.5, 0.1 |
| b | fig4b_*.dat | Mean number, standard deviation. The dashed line is a slope-one guide |
| c | fig4c_<Ω>.dat | k, Sρ(k) |
| c inset | fig4c_inset.dat | Ω, peak k, uncertainty. At Ω = 0.3 the error reads `0 .0000004`. The open marker omits this unverified error bar |
| d | fig4d_<v₀>.dat | Ω, mean polar order, error |
| e | om_<Ω>/Cfn.20 or fig4e_<Ω>.dat | Raw r, velocity correlation. Supply one file per Ω under fig_4. The script uses L = 512 and plots r/L with Ωr/L in the inset |
| f | fig4f.dat | Ω, then length and error pairs for velocity, density, density difference and vorticity |
| g | fig4g_*.dat | Normalized Okubo–Weiss parameter, probability density |
| h | fig4h_red.dat and fig4h_blue.dat | Ω, effective Reynolds number (red) or skewness (blue), each on its own grid |

Panel 4f retains the original fitting procedure. Velocity and density lengths are divided by 512, density difference and vorticity lengths by 1024. The latter two include a row from the original Python_4f.py at Ω = 0.09 (61.81 ± 1.881 and 19.95 ± 2.890). The script uses this row only if absent from the table. Fit diagnostics print in the terminal.

### Figures 5–6

| Panel | File pattern | Columns |
| --- | --- | --- |
| 5a | fig5a_*.dat | k, E(k) |
| 5b | fig5b_*.dat | k, energy transfer, energy flux, enstrophy transfer, enstrophy flux |
| 6a | fig6a.dat | Ω, p, βₚ, lower error distance, upper error distance |
| 6b | fig6b_*.dat | r/L, F₄ = S₄/S₂², preceded by a plain header |

Panel 5b uses column 3 according to the table header. The original plotting script used column 5, available separately here as enstrophy flux. Both plots divide by 10⁻⁶. Curves are unsmoothed. Log axes exclude nonpositive coordinates. Panel 6a uses the exported asymmetric errors and a p/2 reference. Panel 6b shows r/L up to 0.05 with the Gaussian reference at 3. Plot styling and panel arrangements can differ from the manuscript.

## Citation

Please cite *Competing Chirality and Alignment Generate Active Turbulence* and identify the repository commit used for your analysis.
