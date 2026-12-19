# Reproducing the five Optab sample figures

## Run the reference calculation

Start in the Optab repository root. Follow the [build instructions](../README.md)
and prepare the [opacity database](../database/README.md), including
`CHIANTI_APAP.h5` (152 ions), HITRAN and HITEMP. Install NumPy, h5py and
Matplotlib for Python 3. Use Open MPI with `mpirun` on your PATH.

```bash
make -C src
make -C eos/src convert_FastChem
bash sample/sample.sh
```

The script converts the [bundled FastChem table](../work/FastChem-lnk_interpolate_dev/output/sample.dat)
in HCN mode, runs Optab with 23 MPI processes and writes 861 HDF5 files
and five PNGs to `sample/run/output/`. It stops if `sample/run/` already
exists. Move that directory aside before a new calculation. The reference
figures below remain in `sample/sample/output/`.

To redraw all five PNGs from the repository root, run
`python3 sample/python/plot_sample.py`. This reads `sample/run/input/eos.h5`
and the 861 saved spectra in `sample/run/output/`. It replaces only the
five PNGs in that directory. No opacity calculation or database access is needed.

## Calculation settings

| Quantity | Reference values |
| --- | --- |
| log₁₀(T / K) | 2.5 to 7.5 in steps of 0.125 (41 points) |
| log₁₀(P / bar) | −10 to 0 in steps of 0.5 (21 points) |
| Wavenumber | 10 to 10⁹ cm⁻¹, 100,001 logarithmically spaced points |
| Radiation temperature for the two-temperature Planck mean | 6,000 K |
| Atomic lines | Kurucz GFALL and GFPRED, plus 26 CHIANTI and 126 APAP ions |
| Molecular lines | 155 isotopologues, 115 from HITRAN and 40 from HITEMP |

[fort.5](sample/input/fort.5) specifies all switches and line cutoffs.
TOPbase photoionization uses the same partition functions as the EOS
to normalize level populations. Mathisen photoionization and
collision-induced absorption are disabled. [species_id.dat](sample/input/species_id.dat)
selects one line source per isotopologue. Pressure varies fastest.
Layer numbers start at 1.

## Regenerating the equilibrium abundances

The bundled table preserves the ideal-gas composition used for the figures.
To calculate a new table, follow the [FastChem instructions](../work/FastChem-lnk_interpolate_dev/README.md)
with the [sample grid](../work/FastChem-lnk_interpolate_dev/input/prep_FastChem.dat).
The pressure limits there are −4 and 6 in log₁₀(dyn cm⁻²).
Use the 27-element solar abundances of Asplund et al. (2009) in
`element_abundances_solar.dat`. The reference calculation used the
114-bit MPFR build of FastChem and a chemistry iteration accuracy of
`1.0e-11`. Set this accuracy in `input/config.input_sample` after running
`prep_FastChem` and before running FastChem.

Check convergence and element conservation for all 861 rows in
`output/sample_monitor.dat`. To use the new table, change the `table`
assignment in [sample.sh](sample.sh) to the absolute path of the new
`output/sample.dat`. Updated atomic data can change the abundances slightly.

## Mean opacities

Circles mark the two spectra below. Crosses mark the 16 reference grid
points where a separate estimate of hydrogen pressure ionization changed
the gas pressure by at least 1% at fixed density. These markers are fixed
annotations for this grid. The opacity calculation uses the ideal EOS throughout.

![Rosseland mean](sample/output/ross.png)
![Planck mean](sample/output/pla.png)
![Two-temperature Planck mean](sample/output/pla2.png)

## Monochromatic opacities

Both spectra include CHIANTI and APAP. They share the same wavenumber
range and use different vertical scales. The dashed Planck curve is
normalized to its peak at each layer temperature.

**Layer 53** · 562.34 K, 10⁻⁵ bar

![Layer 53](sample/output/mono_00053.png)

**Layer 588** · 749,894.21 K, 1 bar

![Layer 588](sample/output/mono_00588.png)
