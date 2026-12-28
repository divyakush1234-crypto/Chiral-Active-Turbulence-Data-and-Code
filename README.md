# Competing Chirality and Alignment Generate Active Turbulence

This repository accompanies our study of two oppositely rotating polar species. It contains 76 numerical tables, Python scripts for plotting selected figures, and a Fortran solver for a representative simulation.

- [Plot the figures with Python](#plot-the-figures-with-python)
- [Find a figure and read its data](#guide-to-the-tables)
- [Compile and run the Fortran simulation](#fortran-simulation)

The Python scripts read the supplied tables directly. Running the simulation is optional. The raw time series used to fit multiscaling exponents are outside this collection.

## Plot the figures with Python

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

## Fortran simulation

This fixed-form Fortran program evolves two densities and two planar polar fields on a periodic square grid. It uses centered spatial differences and forward Euler time stepping. Opposite signs in the two rotation terms implement counter-rotation.

### Build and run

Open a terminal in the folder containing `chiral_active.f`. If the source is in the `simulation` subfolder, first run `cd simulation` from the repository root. With GNU Fortran installed, run

```sh
gfortran -O2 -ffixed-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow chiral_active.f -o chiral_active
mkdir test_run && (cd test_run && ../chiral_active --test)
```

The test takes 10 steps and writes frames at steps 5 and 10 (about 75 MB total). To run the supplied million-step configuration separately, use

```sh
mkdir full_run && (cd full_run && ../chiral_active --full)
```

Use a new directory for each run. The program refuses to overwrite existing outputs. The full configuration produces 100 frames, about 3.75 GB of text with GNU Fortran. CPU time is machine dependent. The plotting scripts in this repository read exported figure data and do not invoke the solver.

### Configuration

Edit the source and recompile to change parameters. The supplied example uses L = 512, dx = dy = 1, dt = 0.001, om = 0.1, beta = 1, al4 = 0.7, alpha2 = 3, rho_c = 0.5, nu_rho = 0.1, diffp = 1, mean density per species rave = 0.375 and seed iseed = -337211. Keep Ne = 1. The full run writes every 10,000 steps. There is no transient removal or ensemble averaging in this example. The unused av0 declaration does not control activity. Check the beta-dependent terms before setting up speed sweeps.

### Outputs

Each numbered file has one row per grid point, with one-based x and y indices. Frame numbers start at 1. Physical time equals frame number times ngap times dt.

| File | Columns |
| --- | --- |
| rp.N | x, y, positive-species density minus negative-species density |
| hp.N | x, y, difference of polar magnitudes (positive minus negative), angle of the summed polar field in radians |
| cr.N | x, y, scalar curl of the summed polar field |
| Time.dat | Elapsed CPU seconds at completion |

The hp.N magnitude difference is not the magnitude of the summed vector. These snapshots alone cannot reconstruct both species' vector fields or the full spectral and structure-function analyses.

### Implementation and verification

The release keeps the supplied evolution expressions and mixed precision. It generates output names internally, closes frame files explicitly and uses an equivalent 64-bit modular computation for the shuffled initialization sequence. No filename lists are required. With GNU Fortran 14.2 and the flags above, outputs matched the original program byte for byte for all three fields at two frames on a 512 × 512 grid over 10 steps and ten frames on a 32 × 32 grid over 1,000 steps. The original comparison runs used matching step counts, grid sizes, intervals and filename lists. All compared snapshot values were finite. Timing files were excluded. No million-step validation or full manuscript reproduction is claimed.

## Citation

Please cite *Competing Chirality and Alignment Generate Active Turbulence* and identify the repository commit used for your analysis.
