# Two-Fluid Oscillation Mode Solver for Dark Matter Admixed Neutron Stars

This Fortran code computes the oscillation modes ($g$, $f$ and $p_1$) of dark matter admixed neutron stars in a two-fluid formalism, using the Cowling approximation. It takes a nuclear matter equation of state (EoS), builds a fermionic dark matter EoS, solves the two-fluid TOV equations, and writes masses, radii and mode frequencies.

The formalism and results are described in [10.1088/1475-7516/2024/12/042](https://doi.org/10.1088/1475-7516/2024/12/042).

---

## Repository Structure

```text
├── MATH/              # LSODA ODE solver source files (ODEPACK)
├── OLD DATA/          # EoS files and earlier results
├── DATA/              # Created by make
│   ├── EOS/           # Input equations of state
│   └── DDATA_*_GeV/   # Output, one folder per dark matter mass
├── Main.f90           # Main driver and run settings
├── IO.f90             # Input/output and dark matter EoS
├── TOV_dark.f90       # Two-fluid TOV solver
├── Osc_dark.f90       # Oscillation modes
├── input.txt          # Example input
└── Makefile
```

---

## Requirements

A Linux environment with `gfortran`, `make`, LAPACK and BLAS:

```bash
sudo apt install gfortran make liblapack-dev libblas-dev
```

---

## Building and Running

From the repository root:

```bash
make
```

This compiles the code, copies the EoS files from `OLD DATA/EOS` to `DATA/EOS` (without overwriting existing ones) and runs it. You will be asked for:

1. the EoS filename (for example `DDME2.dat`),
2. the dark matter particle mass in GeV (for example `0.8`),
3. `Enter` to start.

To use the example input instead, run `make < input.txt`. For a fresh build, run `make clean` first.

---

## Input EoS Files

Place EoS files in `DATA/EOS/`, with space-separated columns: pressure, then energy density, both in $MeV/fm^3$. A third column (number density) is optional. For an EoS with a first-order phase transition, a single zero in the third column marks the start of the discontinuity.

---

## Getting More Data

The dark matter parameters are set in `Main.f90`. To compute more data, change them, for example:

```fortran
DM_fracs = [0.05_DBPR]
cs_vals  = [0,2]
cv_vals  = [0,2]
```

| Setting    | Meaning |
|------------|---------|
| `DM_fracs` | Dark matter mass fractions |
| `cs_vals`  | Scalar self-interaction, $C_s$ = value/1000 MeV$^{-1}$ |
| `cv_vals`  | Vector self-interaction, $C_v$ = value/1000 MeV$^{-1}$ |

Every combination is computed, using OpenMP. The number of central densities is set by `end1` in `Main.f90`; use `end1 = size(e1_data)` to cover the whole EoS.

---

## Output

Results are written to `DATA/DDATA_<mass>_GeV/<EoS>_<fraction>_<cs>_<cv>_data.dat`. The columns are: central energy densities of normal and dark matter [MeV/fm³], their radii [km], their masses [solar masses], $y_R$ (used for tidal deformability), and the $g$, $f$ and $p_1$ frequencies [kHz].

Some entries, particularly the $g$ mode, may be `NaN`, especially if an EOS does not have a phase transition.
