# **`Optab`**

> **Experimental Branch**
>
> This branch includes the integrated FastChem solver and new calculations
> of gas thermodynamic properties. The implementation and numerical results
> may change. For the stable version, use the [main branch](https://github.com/nombac/optab/tree/main).

### **Ideal-gas thermodynamics and opacity tables**

Optab calculates mean and monochromatic gas opacities from equilibrium abundances.
You can supply [your own HDF5 table](eos/README.md#hdf5-format-for-optab) or use
the [bundled FastChem 4.0.4 solver](eos/FastChem.md) to compute abundances, specific internal energy,
equilibrium heat capacity and the first adiabatic exponent Γ₁ for the same gas.

The [standard sample](sample/README.md) uses the same
[0.1 eV minimum binding energy for H I](eos/FastChem.md#hydrogen-and-gas-thermodynamics)
in the EOS and opacity calculations. If you used an earlier version,
regenerate the FastChem input tables and EOS before computing opacities.

<a href="./sample/README.md#gas-thermodynamics"><img src="./sample/figures/fastchem4/eint.png" width="160" alt="Specific internal energy"><img src="./sample/figures/fastchem4/cv.png" width="160" alt="Specific heat at constant volume"><img src="./sample/figures/fastchem4/gamma1.png" width="160" alt="First adiabatic exponent"></a>

<a href="./sample/README.md"><img src="./sample/figures/fastchem4/ross.png" width="160" alt="Rosseland mean"><img src="./sample/figures/fastchem4/pla.png" width="160" alt="Planck mean"><img src="./sample/figures/fastchem4/pla2.png" width="160" alt="Two-temperature Planck mean"><img src="./sample/figures/fastchem4/mono_00053.png" width="160" alt="Layer 53"><img src="./sample/figures/fastchem4/mono_00588.png" width="160" alt="Layer 588"></a>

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

Optab used the bundled FastChem 4.0.4 solver and the same **0.1 eV
minimum binding energy for H I** as the standard sample. We included
the 152-ion CHIANTI/APAP supplement and used the EOS partition functions
to normalize TOPbase photoionization. The right column shows
$\log_{10}(\kappa_{\rm Optab}/\kappa_{\rm OPCD})$. Blue indicates lower opacity in Optab.

![Rosseland and Planck mean opacities from Optab and OPCD 3.3, with their ratios and the ideal-gas EOS caution boundary](sample/figures/opcd_comparison.png)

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
| Below the boundary | 1,002 | 2.99% | 5.20% |
| Above the boundary | 737 | 75.24% | 65.90% |

We drew the boundary independently of the opacity differences. It is a
guide for this mixture and grid. We flagged a point if any of the following
conditions held.

- Applying occupation probabilities to the retained H I levels changed
  the equilibrium gas pressure by at least 1% at fixed temperature and
  mass density.
- The estimated pressure correction from neutral-particle excluded volume
  reached 1%.
- The electron Coulomb coupling parameter Γₑ or the electron degeneracy
  parameter $n_e \lambda_e^3 / 2$ reached 0.1, where $\lambda_e$ is the
  electron thermal de Broglie wavelength.
- The hydrogen test exceeded its adopted density limit of 0.01 g cm⁻³
  or the Q-MHD fit required $a > 0.8$.

Only the diagnostic uses occupation probabilities. The opacity calculation
uses the ideal-gas composition with the fixed H I cutoff. This cutoff
does not model pressure ionization, and the diagnostic cannot assess the
effect of levels already excluded by the cutoff.

## Author
Shigenobu Hirose (JAMSTEC, shirose@jamstec.go.jp)

## Reference
Hirose, S., Hauschildt, P., Minoshima, T., Tomida, K., and Sano, T.
- Astronomy and Astrophysics 659, A87 (2022): https://doi.org/10.1051/0004-6361/202141076 
- arXiv: https://arxiv.org/abs/2112.05689

---
## Quick start

Start in the Optab root. Check the Open MPI and HDF5 paths in the Makefiles.
Use GNU Fortran, Open MPI and HDF5 with Fortran support.

```bash
export OPTAB="$PWD"
make -C src
mkdir -p database/h5
make -C database/src
```

1. [Build the bundled FastChem solver and EOS tools](eos/FastChem.md#build).
   CMake fetches Boost.Math headers automatically. No separate FastChem
   checkout, MPFR or GMP installation is needed. When upgrading, use a
   fresh build directory and regenerate the FastChem configuration.
2. Prepare the [equilibrium and opacity inputs](database/README.md).
3. [Run the 41 × 21 sample](sample/README.md) with `bash sample/sample.sh`.
   It runs FastChem, computes internal energy, heat capacity and Γ₁, and
   generates opacity tables and eight figures in `sample/run/`.

For a custom composition or grid, see the [standalone EOS workflow](eos/FastChem.md#prepare-and-run).
You can also supply an [existing abundance table](eos/README.md#hdf5-format-for-optab).
