# Data for Optab

[FastChem inputs](#fastchem-inputs) are needed when computing a new equilibrium
table. For an opacity run, prepare the databases required by the selected
absorption and scattering processes, even if you supply your own EOS.

> ### Notes
> - Retain the current directory structure, as Optab relies on relative path references.
> - We recommend starting with the HITRAN/HITEMP database for molecular line lists, as the Exomol database's extensive size may be overwhelming for initial exploration.
> - Please be aware that the scripts provided for downloading the databases may become obsolete if there are changes in the database formats. If you encounter such issues, kindly inform the author (shirose@jamstec.go.jp).
---
## FastChem inputs

The bundled FastChem 4.0.4 uses Optab's tabulated equilibrium constants.
Keep the [molecular fits](../eos/FastChem/input/logK_ext.dat) and abundance
files shipped with Optab. Regenerate the configuration and tables with
the [current preprocessor](../eos/FastChem.md#prepare-and-run) in a fresh
directory. The solver upgrade alone does not require new opacity databases.

Start in the Optab root with Python 3, requests, tqdm, NumPy and SciPy.
Use a fresh database directory when rebuilding. The downloaders may rewrite
intermediate files, and the converters refuse to replace existing HDF5 files.

```bash
cd database
mkdir -p h5
make -C src convert_nist_h5 convert_gfgam_h5
(cd NIST && python3 get_nist_parallel.py)
(cd Kurucz && python3 get_kurucz_gfgam.py)
python3 H2plus/get_h2plus.py
```

| File relative to `database/` | Use in `prep_FastChem` |
| --- | --- |
| `h5/NIST.h5` | Ionization energies and atomic levels |
| `h5/gfgam.h5` | Kurucz levels for partition functions where available |
| [`H2plus/h2plus.dat`](H2plus/README.md) | 423 bound H₂⁺ levels derived from a public potential curve |

Check the conversion logs and all three outputs before [preparing the equilibrium
constants](../eos/FastChem.md#prepare-and-run). H₂ levels are computed internally.
Reuse current files across runs. If upgrading from older converters, regenerate
the affected data and equilibrium tables. Updating the source alone leaves
existing data unchanged.

## Database directories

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
If you already generated `NIST.h5` in [FastChem inputs](#fastchem-inputs), skip this step.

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
2. For Kurucz energy levels, follow [FastChem inputs](#fastchem-inputs).
   The script `get_kurucz_gfgam.py` downloads available `gf????.gam` files
   and runs `convert_gfgam_h5`. The converter warns and excludes Nb I
   if its first table contains two zero-energy levels.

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
[fort.5](../sample/input/fort.5).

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
