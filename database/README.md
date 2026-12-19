# **`Optab` opacity database**

This directory houses the opacity databases utilized by Optab.

> ### Notes
> - Retain the current directory structure, as Optab relies on relative path references.
> - We recommend starting with the HITRAN/HITEMP database for molecular line lists, as the Exomol database's extensive size may be overwhelming for initial exploration.
> - Please be aware that the scripts provided for downloading the databases may become obsolete if there are changes in the database formats. If you encounter such issues, kindly inform the author (shirose@jamstec.go.jp).
---
### [`H2plus/`](H2plus/README.md)
Generate the H₂⁺ level table for FastChem from the public Zenodo potential.
Run once with Python 3, NumPy and SciPy from the database directory.

```bash
python3 H2plus/get_h2plus.py
```

### `h5/`
- This directory serves as the repository for HDF5-formatted files created for `optab`.

### `1016620_Supplementary_Data/`
- This directory contains the free-free Gaunt factor data authored by [van Hoof et al. (2014)](https://academic.oup.com/mnras/article/444/1/420/1016620), sourced from [data.nublado.org](https://data.nublado.org/gauntff/).
   ```bash
   cd 1016620_Supplementary_Data/
   bash get_gauntff.sh
   ```

### `Karzas_Latter_1961.tsv`
- This file is "Table I" (bound-free Gaunt factors) in [Karzas and Latter (1961)](http://articles.adsabs.harvard.edu/pdf/1961ApJS....6..167K) (&copy; AAS. Reproduced with permission).

### `photo/`
- This directory stores [Verner's photoionization cross sections data](https://www.pa.uky.edu/~verner/photo.html).
1. Copy `photo.dat` and `table1.dat` from the site.
   ```bash
   cd photo/
   bash get_photo.sh
   ```

### `TOPbase/`

Use `get_topbase.py` to download [TOPbase energy levels and photoionization cross sections](https://tiptopbase.obspm.fr/topbase/content). The script preserves Optab's previous coverage of 183 ions for levels and 174 for cross sections.

Install the Python packages `requests` and `beautifulsoup4`. From `database/`, build the converter and run the script:

```bash
make -C src convert_topbase_h5
cd TOPbase
python3 get_topbase.py
```

The script runs `convert_topbase_h5` automatically. Each run prints the path of a new `topbase-*` directory containing:

- `TOPbase/elevel.*.dat` and `TOPbase/xsectn.*.dat` (intermediate files)
- `h5/TOPbase.h5` (the database for Optab)

To use the new database, copy the generated `TOPbase.h5` to `database/h5/` after saving any existing copy separately. The script leaves the installed database unchanged.

### `NIST/`
- This directory functions as a workspace for the NIST databases on [Atomic Weights and Isotopic Compositions with Relative Atomic Masses](https://www.nist.gov/pml/atomic-weights-and-isotopic-compositions-relative-atomic-masses) and [Atomic Spectra Database Levels](https://physics.nist.gov/PhysRefData/ASD/levels_form.html).
   ```bash
   cd NIST/
   ```
1. Execute `get_nist_parallel.py` to retrieve the level/atomic data and convert them to a specific HDF5 format for `Optab`:
   ```bash
   python3 get_nist_parallel.py
   ```
   or try `get_nist.py` (slower) if you encounter a network issue.

### `HITRAN/`
- This directory is a workspace for [HITRAN](https://hitran.org/) molecular linelists.
   ```bash
   cd HITRAN/
   ```
1. [HITRAN Isotopologue Metadata](https://hitran.org/docs/iso-meta/) and the partition function files (**REQUIREMENT: Python packages `requests` and `tqdm`**):
   ```bash
   python3 fetch_hitran_meta.py
   ```
1. Linelists (`.par` files):
   1. [`LBL`](https://hitran.org/lbl/) (**REQUIREMENT: Google Chrome, selenium (Python package), webdriver_manager (Python package)**):
      
      ```bash
      python3 get_hitran_lines.py "/Users/shirose/Library/Application\ Support/Google/Chrome/Default"
      ```
      The required argument is your Chrome user profile directory. To find this, visit chrome://version in Chrome..

      >NOTE:
      >- If you are redirected to the registration page, register or log in. Then, exit Chrome and restart the process.
      >- Alternatively, you can download the linelists manually; refer to the instructions provided within the code.
   1. [`HITEMP`](https://hitran.org/hitemp/) (**REQUIREMENT: Google Chrome, selenium (Python package), webdriver_manager (Python package)**):

      ```bash
      python3 get_hitemp_lines.py "/Users/shirose/Library/Application\ Support/Google/Chrome/Default"
      ```
      The required argument is your Chrome user profile directory. To find this, visit chrome://version in Chrome.
      Available molecules: H2O, CO2, N2O, CO, CH4, NO, NO2, OH.

      >NOTE:
      >- If you are redirected to the registration page, register or log in. Then, exit Chrome and restart the process.
1. Create individual .par files for each isotopologue and convert them to HDF5 files ready for optab:
   ```bash
   bash preproc_and_convert_HITRAN.sh
   bash preproc_and_convert_HITEMP.sh
   ```

### `Kurucz/`
- This directory serves as a workspace for [Kurucz atomic linelinsts](http://kurucz.harvard.edu/linelists.html)
   ```bash
   cd Kurucz/
   ```
> **Upgrading to Optab 1.3.4**
> Rebuild `convert_lines_h5` and regenerate `gfall08oct17.h5` and `gfpred26apr18.h5` from the Kurucz line lists. Earlier converters stored missing radiative damping constants as 1 s⁻¹, preventing Optab from applying classical damping.

1. Execute `get_kurucz_lines.sh` to retrieve two linelists, `gfall08oct17.dat` and `gfpred26apr18.dat`, from Kurucz database and convert them to HDF5 files for `Optab`:
   ```bash
   bash get_kurucz_lines.sh
   ```
2. Execute `get_kurucz_gfgam.sh` to get the level data files `gf????.gam` for all species available (ignore `Not Found` errors) and convert them to an HDF5 file for `Optab`:
   ```bash
   python3 get_kurucz_gfgam.py
   ```

### `CHIANTI_APAP/` (optional)

This supplement adds 2,918,633 bound-bound lines from 152 ions absent from
GFALL (08 Oct 2017) and GFPRED (26 Apr 2018). It uses [CHIANTI](https://www.chiantidatabase.org/)
for 26 ions and [APAP](https://www.apap-network.org/) for 126, including the Mao
datasets for Fe XIX and Fe XX. See [sources.csv](CHIANTI_APAP/sources.csv)
for the selected files, SHA-256 digests and expected counts.

The 152-ion reader requires a new HDF5 file. To keep a 151-ion database,
use a separate database directory with a copy of `CHIANTI_APAP/` and
`h5/NIST.h5`. Use the new file as `input/h5/CHIANTI_APAP.h5` in the new run.

After building `h5/NIST.h5`, run the following from `database/` with Python 3.10+
and NumPy and h5py installed.

```bash
python3 CHIANTI_APAP/get_chianti_apap.py
```

The script caches the source files in `CHIANTI_APAP/raw/`, checks their digests
and creates `h5/CHIANTI_APAP.h5`. It stops on a mismatch or an existing output.
Set `line_chianti_apap = 1` in the `&switches` namelist of `input/fort.5` to
enable the supplement. The default is 0. The [sample](../sample/README.md) enables it in
[fort.5](../sample/sample/input/fort.5).

- Partition functions use the bound levels of each selected source. This
  leaves the EOS unchanged. NIST supplies masses and the CHIANTI ionization limits.
- CHIANTI uses observed energies where available and theoretical energies
  where marked by −1. Wavenumbers use absolute wavelengths. E1 candidates
  require a parity change, |ΔJ| ≤ 1 and Jₗ + Jᵤ ≥ 1. Fe XVIII and Fe XXV also require
  positive gf and agreement within 1% for both gf vs. A and wavelength vs.
  level separation.
- APAP uses ADF04 level differences and dipole Born limits, with the same E1
  selection rules and a 1% consistency check between gf and A.
- Doppler broadening is thermal. For Voigt profiles the Lorentz half-width
  is the sum of the upper and lower radiative decay rates divided by 4πc
  in cm⁻¹. Rates include all bound radiative branches before absorption
  selection. Stark and van der Waals broadening are omitted for these ions.
  This approximation may affect spectra at high pressure.

### `Exomol/`
- This directory is a workspace for [Exomol](https://www.exomol.com/) molecular linelists. 
> The following procedure is for `1H2-16O__POKAZATEL`. Repeat it for other species.
1. Get a set of data files (`.def`, `.pf`, `.states`, `.trans` files) from https://www.exomol.com/data/molecules/H2O/1H2-16O/POKAZATEL/ and place them in the subdirectory `1H2-16O__POKAZATEL/`.
2. Get `.broad` files from https://www.exomol.com/data/molecules/H2O/, and place them in this directory. Note that the `.broad` files are provided only for limited species; if not provided, ignore this step.
3. Here is the list of the data files:
   ```
   1H2-16O__H2.broad
   1H2-16O__He.broad
   1H2-16O__POKAZATEL/1H2-16O__POKAZATEL.def
   1H2-16O__POKAZATEL/1H2-16O__POKAZATEL.pf
   1H2-16O__POKAZATEL/1H2-16O__POKAZATEL.states
   1H2-16O__POKAZATEL/1H2-16O__POKAZATEL__00000-00100.trans
   1H2-16O__POKAZATEL/1H2-16O__POKAZATEL__00100-00200.trans
   1H2-16O__POKAZATEL/1H2-16O__POKAZATEL__00200-00300.trans
   ...
   ```
4. Edit `list_convert.txt` to list the relative paths of the `.trans` files, and convert them into a n HDF5 file in the specific format for `Optab`:
   ```bash
   $ cat list_convert.txt
   1H2-16O__POKAZATEL/1H2-16O__POKAZATEL__00000-00100.trans
   1H2-16O__POKAZATEL/1H2-16O__POKAZATEL__00100-00200.trans
   1H2-16O__POKAZATEL/1H2-16O__POKAZATEL__00200-00300.trans
   ...
   $ ../src/convert_lines_h5
   ```
