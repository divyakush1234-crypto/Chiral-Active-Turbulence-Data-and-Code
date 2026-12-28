# Two-species chiral active matter simulation

This fixed-form Fortran program evolves two densities and two planar polar fields on a periodic square grid. It uses centered spatial differences and forward Euler time stepping. Opposite signs in the two rotation terms implement counter-rotation.

## Build and run

From this directory, with GNU Fortran installed, run

```sh
gfortran -O2 -ffixed-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow chiral_active.f -o chiral_active
mkdir test_run && (cd test_run && ../chiral_active --test)
```

The test takes 10 steps and writes frames at steps 5 and 10 (about 75 MB total). To run the supplied million-step configuration separately, use

```sh
mkdir full_run && (cd full_run && ../chiral_active --full)
```

Use a new directory for each run. The program refuses to overwrite existing outputs. The full configuration produces 100 frames, about 3.75 GB of text with GNU Fortran. CPU time is machine dependent. The plotting scripts in the parent repository read exported figure data and do not invoke the solver.

## Configuration

Edit the source and recompile to change parameters. The supplied example uses L = 512, dx = dy = 1, dt = 0.001, om = 0.1, beta = 1, al4 = 0.7, alpha2 = 3, rho_c = 0.5, nu_rho = 0.1, diffp = 1, mean density per species rave = 0.375 and seed iseed = -337211. Keep Ne = 1. The full run writes every 10,000 steps. There is no transient removal or ensemble averaging in this example. The unused av0 declaration does not control activity. Check the beta-dependent terms before setting up speed sweeps.

## Outputs

Each numbered file has one row per grid point, with one-based x and y indices. Frame numbers start at 1. Physical time equals frame number times ngap times dt.

| File | Columns |
| --- | --- |
| rp.N | x, y, positive-species density minus negative-species density |
| hp.N | x, y, difference of polar magnitudes (positive minus negative), angle of the summed polar field in radians |
| cr.N | x, y, scalar curl of the summed polar field |
| Time.dat | Elapsed CPU seconds at completion |

The hp.N magnitude difference is not the magnitude of the summed vector. These snapshots alone cannot reconstruct both species' vector fields or the full spectral and structure-function analyses.

## Implementation and verification

The release keeps the supplied evolution expressions and mixed precision. It generates output names internally, closes frame files explicitly and uses an equivalent 64-bit modular computation for the shuffled initialization sequence. No filename lists are required. With GNU Fortran 14.2 and the flags above, outputs matched the original program byte for byte for all three fields at two frames on a 512 × 512 grid over 10 steps and ten frames on a 32 × 32 grid over 1,000 steps. The original comparison runs used matching step counts, grid sizes, intervals and filename lists. All compared snapshot values were finite. Timing files were excluded. No million-step validation or full manuscript reproduction is claimed.
