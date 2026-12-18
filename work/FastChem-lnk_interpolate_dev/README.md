# Calculating a Chemical Abundance Table Using FastChem

In this section, we outline the process of running FastChem with tabulated lnK files, as opposed to using fitting functions for lnK. This is achieved by employing the `lnk_interpolate_dev` branch. The utility `prep_FastChem` is employed to generate lnK files for molecules. H₂ and H₂⁺ use explicit bound levels. Other molecular constants use the original fitting functions. In contrast, lnK files for atomic ions are produced from the energy level data utilized in Optab.

**Warning**: It is important to note that for certain atomic ions at elevated temperatures, the lnK values may be subject to inaccuracies, specifically underestimations. This is because these values are calculated using NIST energy level data, which does not comprehensively cover higher levels.

---

1. **Build FastChem**

   Set `OPTAB` to the absolute path of your Optab checkout. Clone FastChem and select the tested revision of `lnk_interpolate_dev`.

   ```bash
   git clone https://github.com/NewStrangeWorlds/FastChem.git
   cd FastChem
   git checkout --detach 5daf868057382879b1e9790bb8e5997865071170
   export FASTCHEM="$PWD"
   ```

   **Apple Silicon**

   Use a native arm64 terminal, the Xcode command line tools and CMake 3.18 or later. Apply the patch once to the clean checkout above. It includes the Optab change to `check.cpp`.

   ```bash
   git apply "$OPTAB/work/FastChem-lnk_interpolate_dev/apple_silicon.patch"
   cmake -S . -B build
   cmake --build build
   ```

   The first configure and build steps require internet access. CMake downloads Boost 1.81.0, GMP 6.3.0 and MPFR 4.2.2 and verifies each SHA-256 digest. It uses the Boost headers and builds GMP and MPFR under `build/_deps/mp` using `make` and `m4` from the Xcode command line tools. No separate installation or administrator privileges are required.

   The standalone `./fastchem` executable links GMP and MPFR statically. The solver uses Boost.Multiprecision with a 114-bit MPFR significand. FastChem converts number densities to double precision for output and writes 17 decimal places in scientific notation. The patch does not support the Python wrapper.

   CMake generates copies of the solver sources under `build/quad` to adapt template instantiations and math calls. Use a separate checkout for unpatched builds.

   **Other platforms**

   In `fastchem_src/check.cpp`, comment out the following line in `Element<double_type>::checkN` only (line 37).

   ```cpp
   if (this->number_density < min_limit) this->number_density = min_limit;
   ```

   ```bash
   mkdir build
   cd build
   cmake .. && make
   cd ..
   ```
1. **Generate the H₂⁺ levels once before running the preprocessor.**

   With NumPy and SciPy installed, run the following in a fresh checkout.
   If the verified table is already in place, proceed to the next step.

   ```bash
   python3 "$OPTAB/database/H2plus/get_h2plus.py"
   ```

1. **Generate necessary files for `FastChem` including lnK files in `input/`:**
   ```
   cd $OPTAB/work/FastChem-lnk_interpolate_dev/input
   ```
   
   - Update the `OPTAB_DATABASE_DIR` preprocessor macro in `prep_FastChem.F90` to the correct path.
   - Update the `FASTCHEM_INPUT_DIR` preprocessor macro in `prep_FastChem.F90` to the correct path.

   ```
   make prep_FastChem
   ```

   - Use a new label and an unused output path. Verify the settings in` prep_FastChem.dat`, including the label, temperature grid, and pressure grid.

   ```
   ./prep_FastChem
   ```
   `prep_FastChem` uses double precision and evaluates atomic ionization constants directly in logarithmic form.

   Rebuild `NIST.h5` with the current converter before generating new tables.
   For known ions with only a ground configuration and no statistical weight,
   the converter warns and retains the ionization limit with `nstates = 0` and
   `missing_ground_g = 1`. FastChem omits these species. Higher charges still
   use every intervening ionization energy. The omitted ions cannot carry charge
   or population, which can affect the ion fractions of those elements.
   The diagnostic `pf*.dat` columns now give the neutral partition function,
   the product ion partition function and ln K relative to the neutral atom.

1. **Run `FastChem`:**
   ```
   cd $FASTCHEM
   ./fastchem input/config.input_<label>
   ```
   - Find the created chemical abundance table at `output/<label>.dat`. Here, `<label>` is `sample` in the default setting.

## Hydrogen and gas thermodynamics

For 2H ⇌ H₂ use 302 ground electronic state levels from the Dunham
coefficients of [Popovas & Jørgensen (2016)](https://doi.org/10.1051/0004-6361/201527209).
The ortho/para ratio is in thermal equilibrium. The nuclear spin factors
are 1/4 for even rotation and 3/4 for odd rotation.
For 2H ⇌ H₂⁺ + e⁻ combine hydrogen ionization with H + H⁺ association.
The same nuclear spin convention applies, with electronic degeneracy 2.
Both reactions use dimensionless pressure equilibrium constants at 1 bar.
The finite level sums are used on the entire grid, including above 10,000 K.

The [H₂⁺ generator](../../database/H2plus/README.md) derives 423 ground-state
levels from the published potential and validates the partition function.
The preprocessor reads `H2plus/h2plus.dat` under `OPTAB_DATABASE_DIR`.

For the optional thermodynamic output keep the generated `thermo_<label>.dat`
with the matching ln K tables. Run FastChem in number density (ND) mode
on the exact temperature grid used by the preprocessor. Check convergence
and element conservation in the monitor file before conversion.
See [the EOS conversion example](../../eos/README.md#fastchem-thermodynamics).
