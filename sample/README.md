# From chemical equilibrium to opacity tables

The sample runs the bundled FastChem solver on 861 temperature–pressure
points. It computes gas thermodynamics and uses the same composition to
calculate opacities. Run the commands from the Optab root.

## Run the sample

1. Follow the [FastChem build instructions](../eos/FastChem.md#build).
   These also build the Fortran preprocessor and converter.
2. Prepare the [FastChem inputs](../database/README.md#fastchem-inputs)
   and [opacity data](../database/README.md), including
   `CHIANTI_APAP.h5` (152 ions), HITRAN and HITEMP. Reuse verified input
   data if already available.
3. Install NumPy, h5py and Matplotlib for Python 3. Put Open MPI's
   `mpirun` on your PATH. Build Optab and run the script.

```bash
make -C src
bash sample/sample.sh
```

The script requires a new `sample/run/` directory and creates it for you.
Move an existing run aside before starting again. It does not use the
Optab 1.4.6 example table or write into the bundled solver's input or
output directories. The [1.4.6 figures](sample/output/) and
[previous OPCD comparison](opcd_comparison.png) are archived separately.

| Path under `sample/run/` | Contents |
| --- | --- |
| `eos/FastChem/input/` | Equilibrium constants, grid, thermal derivatives and solver configuration |
| `eos/FastChem/output/` | FastChem number densities and convergence monitor |
| `input/eos.h5` | Composition, density and [gas thermodynamics](../eos/README.md#fastchem-thermodynamics) |
| `output/` | 861 monochromatic HDF5 files and eight PNGs |

The script checks convergence, charge and element conservation before
conversion in HCN mode. It then runs Optab with 23 MPI processes.
To redraw only the eight PNGs from the saved HDF5 files, run
`python3 sample/python/plot_sample.py`. This replaces the PNGs in the
run directory. The [reference figures](figures/fastchem4/) are separate.

## Calculation settings

| Quantity | Reference values |
| --- | --- |
| log₁₀(T / K) | 2.5 to 7.5 in steps of 0.125 (41 points) |
| log₁₀(P / bar) | −10 to 0 in steps of 0.5 (21 points) |
| Wavenumber | 10 to 10⁹ cm⁻¹, 100,001 logarithmically spaced points |
| Radiation temperature for the two-temperature Planck mean | 6,000 K |
| H I levels | Binding energy ≥ 0.1 eV (currently n = 1–11) |
| Atomic lines | Kurucz GFALL and GFPRED, plus 26 CHIANTI and 126 APAP ions |
| Molecular lines | 155 isotopologues, 115 from HITRAN and 40 from HITEMP |

[fort.5](input/fort.5) specifies all switches and line cutoffs.
TOPbase photoionization uses the same partition functions as the EOS
to normalize level populations. Mathisen photoionization and
collision-induced absorption are disabled. [species_id.dat](input/species_id.dat)
selects one line source per isotopologue. Pressure varies fastest.
Layer numbers start at 1.

The [H I cutoff](../eos/FastChem.md#hydrogen-and-gas-thermodynamics)
applies to equilibrium constants, thermal derivatives and opacity
normalization. For Kurucz absorption lines, only the lower level must
meet the cutoff. If your run predates this change, rerun the full sample
before redrawing the figures. You can reuse the NIST and Kurucz HDF5 files.

The [preprocessor grid](../eos/src/prep_FastChem.dat) specifies log₁₀
pressure in dyn cm⁻², from −4 to 6. The sample uses 27 solar elements
(Asplund et al. 2009), number-density output and a tolerance of
`1.0e-11` for both chemistry and element conservation. The reference
run used the bundled FastChem 4.0.4 in double precision on Apple Silicon. The gas EOS assumes ideal chemical equilibrium and excludes
radiation. See the [limits of the ideal-gas EOS](../README.md#limits-of-the-ideal-gas-eos).

## Convert to HDF5

The sample already performs the four-argument conversion. For a separate
[manual FastChem run](../eos/FastChem.md#prepare-and-run) or the archived
example, set the following paths from the Optab root.

```bash
export OPTAB="$PWD"
export FASTCHEM="$OPTAB/eos/FastChem"
```

Choose **one** of the following commands. Each writes `$FASTCHEM/sample.h5`
and stops if the file exists. Run from `$FASTCHEM` so the converter can find
`list_id_FastChem.txt`.

### New calculation with gas thermodynamics

Use the thermal table generated with the same equilibrium constants and
temperature grid. This adds specific internal energy (`eint`), equilibrium
specific heat at constant volume (`cv`) and the first adiabatic exponent
(`gamma1`). See [units and the density definition](../eos/README.md#fastchem-thermodynamics).

```bash
cd "$FASTCHEM"
../src/convert_FastChem output/sample.dat HCN \
  input/thermo_sample.dat fastchem_src/chem_input/chemical_elements.dat
```

### New calculation with abundances and density only

```bash
cd "$FASTCHEM"
../src/convert_FastChem output/sample.dat HCN
```

### Archived Optab 1.4.6 example

The [archived table](../eos/example/sample.dat) has no matching thermal table. Use the two-argument conversion.

```bash
cd "$FASTCHEM"
../src/convert_FastChem ../example/sample.dat HCN
```

To plot the mean molecular weight, copy the table to a fresh directory.
The plotting script writes a PNG next to its input.

```bash
PLOT=$(mktemp -d) &&
cp "$FASTCHEM/sample.h5" "$PLOT/sample.h5" &&
python3 "$OPTAB/eos/python/eos.py" "$PLOT/sample.h5" mmw --syms=100
```

## Gas thermodynamics

These maps use all 861 rows of `input/eos.h5`. They show an ideal gas in
chemical equilibrium and exclude radiation.

For the reference grid, a separate calculation applied occupation
probabilities to the retained H I levels at fixed temperature and mass
density. The largest absolute pressure change was 0.44%, below the 1%
threshold at all 861 points. The plot captions report this reference
test. The fixed cutoff itself does not model pressure ionization.

Specific internal energy is measured relative to separated neutral
ground-state atoms and free electrons. Bound molecules can therefore give
negative energies. The color scale is linear within ±10¹⁰ erg/g and
logarithmic on either side.

![Specific internal energy](figures/fastchem4/eint.png)

The specific heat at constant volume includes changes in composition.
Dissociation and ionization increase the heat capacity and lower the first
adiabatic exponent. See the [EOS definitions and limits](../eos/README.md#fastchem-thermodynamics).

![Specific heat at constant volume](figures/fastchem4/cv.png)
![First adiabatic exponent](figures/fastchem4/gamma1.png)

## Mean opacities

Circles mark the two spectra below.

![Rosseland mean](figures/fastchem4/ross.png)
![Planck mean](figures/fastchem4/pla.png)
![Two-temperature Planck mean](figures/fastchem4/pla2.png)

## Monochromatic opacities

Both spectra include CHIANTI and APAP. They share the same wavenumber
range and use different vertical scales. The dashed Planck curve is
normalized to its peak at each layer temperature.

**Layer 53** · 562.34 K, 10⁻⁵ bar

![Layer 53](figures/fastchem4/mono_00053.png)

**Layer 588** · 749,894.21 K, 1 bar

![Layer 588](figures/fastchem4/mono_00588.png)
