# FastChem in Optab

Optab includes a modified version of [FastChem 4.0.4](https://github.com/NewStrangeWorlds/FastChem/tree/0c4b448166e1d0a0f01e3416bf7da0082ef0546e)
by Daniel Kitzmann and Joachim Stock. See the [upstream README](FastChem/README.md)
for citations and the [license](FastChem/licence.md). Use the bundled C++
executable for Optab. The standard PyFastChem package lacks the changes
described below. Upstream benchmark outputs and CI workflows are omitted.

Optab modifications dated 2026-12-20 are distributed under GPL v3.
The bundled Eigen headers retain their individual license notices.

## Build

From the Optab root, run the following commands in a fresh checkout.

```bash
export OPTAB="$PWD"
export FASTCHEM="$OPTAB/eos/FastChem"
cmake -S "$FASTCHEM" -B "$FASTCHEM/build"
cmake --build "$FASTCHEM/build"
make -C "$OPTAB/eos/src" prep_FastChem convert_FastChem
```

Use a Fortran compiler, HDF5 with Fortran support and LAPACK (Accelerate
on macOS). Check the compiler and library paths in `eos/src/Makefile`.
Use a C++17 compiler and CMake 3.18 or newer. CMake downloads the
Boost.Math 1.81.0 headers and checks the archive's SHA-256 digest on the
first configuration. The solver runs in double precision on Apple Silicon
and Linux without MPFR or GMP. No separate FastChem checkout is required.

## Changes for Optab

- The gas-phase reader accepts a line of the form `f input/lnK_sample/H2.dat`
  in place of five fit coefficients. Each file starts with a grid origin
  and positive step, optionally followed by `log` for log₁₀(T/K). The rest
  contains at least five values of ln K, one per grid point. At a grid
  point the solver uses the stored value directly. Between points it uses
  a cubic B-spline. Out-of-range temperatures cause an error. Use the exact
  tabulated temperatures for thermodynamic conversion.
- The Optab executable keeps ions active below 1,000 K. For multiply
  charged ions, the electron Newton solver balances the logarithms of
  positive and negative charge densities to avoid overflow at low temperatures.
- Number densities are written with 17 digits after the decimal point.
  The executable reports failures in convergence or conservation with a
  nonzero exit status.

### Upgrading from FastChem 2.2

Keep previous runs and build products separate. Build in a fresh checkout
or use a new CMake build directory. Rebuild both Fortran programs. Choose
a new label before running the preprocessor. FastChem 4 configurations
include a gas-phase mode (`g`) and a separate element conservation tolerance.
The bundled preprocessor writes both fields. The new monitor has separate
iteration counts for chemistry and condensation.

## Prepare and run

For the automated 41 × 21 [sample](../sample/README.md), stop after the
build and follow the sample instructions. The steps below are for
standalone EOS calculations.

1. Prepare the [three FastChem inputs](../database/README.md#fastchem-inputs)
   once. Keep `NIST.h5` and `gfgam.h5` in `database/h5/` and `h2plus.dat`
   in `database/H2plus/`.
2. Check the label and grid in [prep_FastChem.dat](src/prep_FastChem.dat).
   The default `sample` grid has 41 temperatures and 21 pressures.
   Run the preprocessor from `eos/src` so its relative paths resolve correctly.

   ```bash
   cd "$OPTAB/eos/src"
   ./prep_FastChem
   ```

   This writes the configuration, grid, equilibrium constants and matching
   `thermo_sample.dat` to `$FASTCHEM/input/`. Use a new label for each new
   grid and replace `sample` in the following filenames accordingly.
3. Review `$FASTCHEM/input/config.input_sample` before running the solver.
   Keep number density output (`ND`) for Optab. FastChem can overwrite its
   output files, so check both output paths.

   | Setting | Default | 79-element solar test |
   | --- | --- | --- |
   | Abundance file | `input/element_abundances_solar.dat` | `input/element_abundances_solar_ext.dat` |
   | Chemistry and element conservation tolerances | `1.0e-4` | `1.0e-10` |
   | Verbosity | `4` | `1` |

   ```bash
   cd "$FASTCHEM"
   ./fastchem input/config.input_sample
   ```

4. Check convergence and element conservation for every row in
   `output/sample_monitor.dat`. Convert `output/sample.dat` using the
   [sample commands](../sample/README.md#convert-to-hdf5).
   Keep the matching thermal table for the optional thermodynamic output.

## Atomic data

The preprocessor evaluates ionization constants directly in logarithmic
form. Incomplete level lists can underestimate partition functions at high
temperatures.

For known ions with only a ground configuration and no statistical weight,
the converter warns and retains the ionization limit with `nstates = 0` and
`missing_ground_g = 1`. FastChem omits these species. Higher charges still
use every intervening ionization energy. The omitted ions cannot carry charge
or population, which can affect the ion fractions of those elements.
The diagnostic `pf*.dat` columns now give the neutral partition function,
the product ion partition function and ln K relative to the neutral atom.

## Hydrogen and gas thermodynamics

For H I, the ideal gas model retains NIST levels with binding energies
of at least 0.1 eV (currently n = 1–11). This fixed cutoff applies to
equilibrium constants, thermodynamic derivatives and opacity normalization.
Kurucz absorption lines must satisfy the cutoff in the lower state only.
The cutoff does not model pressure ionization. Regenerate the FastChem
input tables and EOS before computing opacities with this version.
The original NIST and Kurucz HDF5 files require no changes.

H⁻ has one bound state. Its internal partition function is 1. The
electron affinity sets its binding energy, and only translation contributes
to its heat capacity at fixed composition.

For 2H ⇌ H₂ use 302 ground electronic state levels from the Dunham
coefficients of [Popovas & Jørgensen (2016)](https://doi.org/10.1051/0004-6361/201527209).
The ortho/para ratio is in thermal equilibrium. The nuclear spin factors
are 1/4 for even rotation and 3/4 for odd rotation.
For 2H ⇌ H₂⁺ + e⁻ combine hydrogen ionization with H + H⁺ association.
The same nuclear spin convention applies, with electronic degeneracy 2.
Both reactions use dimensionless pressure equilibrium constants at 1 bar.
The finite level sums are used on the entire grid, including above 10,000 K.

The [H₂⁺ generator](../database/H2plus/README.md) derives 423 ground-state
levels from the published potential and validates the partition function.
The preprocessor reads `H2plus/h2plus.dat` under `OPTAB_DATABASE_DIR`.

The [thermodynamic conversion](README.md#fastchem-thermodynamics) requires
the temperatures tabulated by the preprocessor.
