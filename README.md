# **`Optab`**
### **Public Fortran90 code package for generating ideal-gas opacity tables**

To execute radiation hydrodynamics simulations, the equation of state and opacity are both critical components. Ideally, these elements should originate from the same set of chemical equilibrium abundances, yet this alignment is not always practiced. `Optab` is designed to calculate opacity based on the chemical equilibrium abundances provided by the user. It outputs both mean and monochromatic opacities, thus enabling the creation of opacity tables that are consistent with the user's equation of state.

<a href="./sample/README.md"><img src="./sample/sample/output/ross.png" width="160" alt="Rosseland mean"><img src="./sample/sample/output/pla.png" width="160" alt="Planck mean"><img src="./sample/sample/output/pla2.png" width="160" alt="Two-temperature Planck mean"><img src="./sample/sample/output/mono_00053.png" width="160" alt="Layer 53"><img src="./sample/sample/output/mono_00588.png" width="160" alt="Layer 588"></a>

[Build the bundled FastChem solver](eos/FastChem.md) to calculate equilibrium abundances and [gas thermodynamics](eos/README.md#fastchem-thermodynamics).

### Opacity sources currently implemented
  - Line absorption
    - Atomic lines
      - [Kurucz](http://kurucz.harvard.edu/)
      - [CHIANTI and APAP](database/README.md#chianti_apap-optional) (optional supplement for 152 ions)
    - Molecular lines
      - [HITRAN](https://hitran.org/)
      - [Exomol](https://www.exomol.com/)
  - Continuum absorption
    - Bremsstrahlung
      - [van Hoof et al. (2014)](https://doi.org/10.1093/mnras/stu1438)
      - [John (1988)](https://ui.adsabs.harvard.edu/abs/1988A&A...193..189J): H<sup>-</sup> (1400–10080 K, λ ≥ 0.1823 µm)
      - [John (1978)](https://ui.adsabs.harvard.edu/abs/1978A&A....67..395J): H<sub>2</sub><sup>-</sup> (1008–8400 K, Δk² ≤ 0.15)
    - Photoionization
      - [Verner & Yakovlev (1995)](https://ui.adsabs.harvard.edu/abs/1995A&AS..109..125V)
      - [Verner et al. (1996)](https://ui.adsabs.harvard.edu/abs/1996ApJ...465..487V)
      - [Mathisen's compilation](https://inis.iaea.org/search/search.aspx?orig_q=RN:16033032)
      - [TOPbase](https://tiptopbase.obspm.fr/topbase/content)
      - [John (1988)](https://ui.adsabs.harvard.edu/abs/1988A&A...193..189J): H<sup>-</sup> (0.125 µm to the photodetachment threshold)
      - [Yan et al. (2001)](https://iopscience.iop.org/article/10.1086/322775): H<sub>2</sub>
    - Collision-induced absorption (EXPERIMENTAL)
      - [HITRAN](https://hitran.org/cia/)
  - Scattering
    - Thomson scattering
    - Rayleigh scattering
      - [Rohrmann & Rueda (2022)](https://doi.org/10.1051/0004-6361/202243883): H
      - [Rohrmann (2017)](https://doi.org/10.1093/mnras/stx2440): He
      - [Tarafdar & Vardya (1973)](https://doi.org/10.1093/mnras/163.3.261): H<sub>2</sub>

## Comparison with OPCD 3.3

We compared Optab with the Opacity Project (OPCD 3.3) at all 1,739 grid
points for the GS98 mixture (X = 0.70, Z = 0.02). We matched temperature
and mass density. The vertical axis shows the **OPCD electron density** in
every panel. FastChem computes its own electron density for Optab.

Optab used the ideal-gas FastChem composition, the 152-ion CHIANTI/APAP
supplement and the EOS partition functions for TOPbase photoionization.
The right column shows the log₁₀ ratio of Optab to OPCD. Blue indicates
lower opacity in Optab.

![Rosseland and Planck mean opacities from Optab and OPCD 3.3, with their ratios and the ideal-gas EOS caution boundary](sample/opcd_comparison.png)

### Limits of the ideal-gas EOS

**Use caution above the black line.** At high densities, pressure ionization
and other nonideal effects can change the free-electron and bound-state
populations. Optab gives substantially lower opacities than OPCD at high
temperatures and high densities. Differences in atomic data and absorption
models can also contribute.

The table gives the median absolute percentage difference relative to OPCD
for each mean opacity.

| Region | Grid points | Rosseland | Planck |
| --- | ---: | ---: | ---: |
| Below the boundary | 771 | 2.12% | 4.73% |
| Above the boundary | 968 | 82.65% | 71.27% |

We drew the boundary independently of the opacity differences. It is a
guide for this mixture and grid. We flagged a point if any of the following
conditions held.

- Recomputing equilibrium with hydrogen occupation probabilities changed
  the gas pressure by at least 1% at fixed temperature and mass density.
- The estimated pressure correction from neutral-particle excluded volume
  reached 1%.
- The electron Coulomb coupling parameter Γₑ or the electron degeneracy
  parameter $n_e \lambda_e^3 / 2$ reached 0.1, where $\lambda_e$ is the
  electron thermal de Broglie wavelength.
- The hydrogen test exceeded its adopted density limit of 0.01 g cm⁻³
  or the Q-MHD fit required $a > 0.8$.

The hydrogen correction was used only for this diagnostic. All Optab
opacities in the figure use the original ideal-gas composition.

## Author
Shigenobu Hirose (JAMSTEC, shirose@jamstec.go.jp)

## Reference
Hirose, S., Hauschildt, P., Minoshima, T., Tomida, K., and Sano, T.
- Astronomy and Astrophysics 659, A87 (2022): https://doi.org/10.1051/0004-6361/202141076 
- arXiv: https://arxiv.org/abs/2112.05689

---
## Quick start guide for `optab`
1. **Build `optab` Executables**
    - Requirements:
      - [GNU Fortran](https://gcc.gnu.org/)
      - [Open MPI](https://www.open-mpi.org/)
      - [HDF5](https://www.hdfgroup.org/solutions/hdf5/)
    - Source directories:
      - `src/`: Contains source codes of `optab`
      - `eos/src/`: Contains source codes for creating HDF5 chemical abundance tables
      - `database/src/`: Contains source codes for generating HDF5 opacity databases
    - Build instructions:\
      Navigate to each source directory and execute make. If necessary, adjust the Makefile to set the paths for Open MPI and HDF5, as well as the Fortran compiler flags. Example Makefile adjustments:
      ```makefile
      OPENMPI = /opt/local
      HDF5 = /opt/local
      FFLAGS = -Wall #-fbounds-check
      ```

1. **Build the `optab` Database**\
  See [`database/README.md`](database/README.md).

1. **Run `optab` Sample**\
  [Reproduce the three mean opacity maps and the spectra for layers 53 and 588](sample/README.md) on the 41 × 21 grid.
---
**EOF**
