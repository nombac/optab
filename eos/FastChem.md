# FastChem in Optab

Optab bundles [FastChem 2.2](https://github.com/NewStrangeWorlds/FastChem/tree/5daf868057382879b1e9790bb8e5997865071170)
by Daniel Kitzmann and Joachim Stock. This snapshot of `lnk_interpolate_dev`
supports tabulated equilibrium constants for highly ionized gas.
See the [upstream README](FastChem/README.md) for citations and the
[license](FastChem/licence.md). Optab imported this revision with
`git subtree --squash` under `eos/FastChem`.

## Build

From the Optab root, run the following commands in a fresh checkout.

```bash
export OPTAB="$PWD"
export FASTCHEM="$OPTAB/eos/FastChem"
cd "$FASTCHEM"
cmake -S . -B build
cmake --build build
make -C "$OPTAB/eos/src" prep_FastChem convert_FastChem
```

Use a Fortran compiler, HDF5 with Fortran support and LAPACK (Accelerate
on macOS). Check the compiler and library paths in `eos/src/Makefile`.
The first CMake build needs internet access for dependencies.
No separate FastChem checkout or patch is needed.

Optab removes the minimum density clamp for neutral elements and writes
17 decimal places in scientific notation. On Apple Silicon use a native
arm64 terminal, Xcode command line tools and CMake 3.18 or newer. CMake
downloads Boost 1.81.0, GMP 6.3.0 and MPFR 4.2.2 with SHA-256 verification.
It builds static GMP and MPFR libraries and adapts solver copies in
`build/quad` for Boost.Multiprecision with a 114-bit MPFR significand.
This build supports the standalone executable only. Other platforms
use the upstream long double solver and Boost.Math.

## Prepare and run

Generate [NIST.h5 and gfgam.h5](../database/README.md) in `database/h5`.
Generate the H₂⁺ table once with Python 3, NumPy and SciPy.

```bash
python3 "$OPTAB/database/H2plus/get_h2plus.py"
cd "$OPTAB/eos/src"
./prep_FastChem
```

The relative paths in the preprocessor assume this working directory.
Choose an unused label in `prep_FastChem.dat` before preparing another grid.
The default label is `sample`. Check the generated config and use fresh
output paths before each run. FastChem can overwrite its own outputs.

For the 79-element solar test set the abundance file in
`input/config.input_sample` to `input/element_abundances_solar_ext.dat`,
the chemistry tolerance to `1.0e-10` and verbosity to `1`. The default
config uses the smaller solar mixture and a tolerance of `1.0e-4`.

```bash
cd "$FASTCHEM"
./fastchem input/config.input_sample
```

Check convergence and element conservation in `output/sample_monitor.dat`
before [converting the number densities](README.md#fastchem-thermodynamics).

## Atomic data

The preprocessor evaluates ionization constants directly in logarithmic
form. Incomplete level lists can underestimate partition functions at high
temperatures.

Rebuild `NIST.h5` with the current converter before generating new tables.
For known ions with only a ground configuration and no statistical weight,
the converter warns and retains the ionization limit with `nstates = 0` and
`missing_ground_g = 1`. FastChem omits these species. Higher charges still
use every intervening ionization energy. The omitted ions cannot carry charge
or population, which can affect the ion fractions of those elements.
The diagnostic `pf*.dat` columns now give the neutral partition function,
the product ion partition function and ln K relative to the neutral atom.

## Hydrogen and gas thermodynamics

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

For the optional thermodynamic output keep the generated `thermo_<label>.dat`
with the matching ln K tables. Run FastChem in number density (ND) mode
on the exact temperature grid used by the preprocessor. Check convergence
and element conservation in the monitor file before conversion.
See [the EOS conversion example](README.md#fastchem-thermodynamics).
