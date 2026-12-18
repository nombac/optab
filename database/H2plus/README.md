# H₂⁺ levels for FastChem

Run once before preparing the equilibrium constants. Python 3, NumPy
and SciPy are required. Set `OPTAB` to the checkout directory.

```bash
python3 "$OPTAB/database/H2plus/get_h2plus.py"
```

The script downloads the [Zenodo archive](https://doi.org/10.5281/zenodo.5044229)
by F. M. Fernández and J. Garcia ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/))
into memory and verifies its SHA-256. It uses `discurves/0_0_1.dat` to
compute the bound levels of the ground electronic state. The calculation
adds nuclear repulsion and centrifugal energy, solves the radial equation
on four grids, and applies Richardson extrapolation.

Before writing, the script checks every bound (v, N) pair against Table 3
and the partition function at eight temperatures against the published
precision of Table 4 in [Zammit et al. (2017)](https://doi.org/10.3847/1538-4357/aa9712).

The output `h2plus.dat` next to the script contains 423 rows of vibrational
quantum number v, rotational quantum number N and positive binding energy
relative to H + H⁺ in cm⁻¹. The script stops if the file already exists.
The generated table is excluded from Git. Set `OPTAB_DATABASE_DIR` in
`prep_FastChem.F90` to the parent database directory with a trailing slash.
