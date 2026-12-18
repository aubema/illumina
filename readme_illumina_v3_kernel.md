# ILLUMINA v3.0 kenel

**ILLUMINA** is a 3D radiative transfer model written in Fortran 90 designed to simulate artificial sky glow, light pollution propagation, and obtrusive light in heterogeneous environments.

Version 3.0 (`v3.0`) introduces major performance optimizations—including an adaptive step ray-marching algorithm for terrain horizon blocking, a precomputed second-scattering cache, compressed sparse row (CSR) ground reflection indexing, and multi-order scattering filtering—while preserving full physical fidelity.

---

## Key Features

- **Multi-Order Atmospheric Scattering**: Computes 1st, 2nd, and 3rd orders of scattering along the line of sight (LOS) using an adaptive octree spatial discretization (`zone_scat` / `zone_scat_dual`).
- **Complex Topography & Sub-Grid Obstacles**:
  - Accounts for digital elevation models (`_topogra.bin`), terrain slopes, shadows, and apparent emitting surfaces.
  - Models sub-grid obstacles (buildings, trees) via obstacle height (`_obsth.bin`), mean free path toward the ground (`_obstd.bin`), and filling/transparency factor (`_obstf.bin`).
- **Heterogeneous Light Sources & Ground Reflection**:
  - Supports multiple luminaire types (`_lumlp_XXX.bin`), heights (`_altlp.bin`), spectral dependence, and custom angular photometry (`_fctem_XXX.dat`).
  - Handles VIIRS satellite-derived upward radiance corrections (`origin.bin`).
  - Computes Lambertian ground reflections (`srefl`, `reflsiz`) using CSR indexing.
- **Two-Layer Aerosol & Molecular Optics**:
  - Exponential vertical concentration profiles (`haer`, `hlay`) with Ångström wavelength scaling (`taua`, `alpha`, `layaod`, `layalp`).
  - Custom phase functions and scattering probabilities for two aerosol layers plus Rayleigh molecular scattering and ozone/molecular absorption.
- **Cloud Layer Radiative Transfer**:
  - Supports 5 cloud models (`cloudt` 1–5) defined by base height (`cloudbase`), top height (`cloudtop`), and cloud fraction (`cloudfrac`), including ballistic and diffuse cloud transmission/reflection.
- **Obtrusive Light & Spatial Contribution Maps**:
  - Calculates direct irradiance and direct radiance from both luminaires and reflected ground facets within the observer's field of view (`dfov`).
  - Exports spatial contribution maps (`_contrib_tot.bin`) identifying which ground pixels contribute most to the observed sky radiance.

---

## What's New in v3

- **Adaptive Horizon Ray-Marching (`horizon.f90`)**: Replaces fixed-step terrain horizon checks with an adaptive step size coupled with a direct-mapped ray cache, significantly accelerating oblique viewing angles.
- **Precomputed 2nd-Scattering Cache (`precompute_c2_cache` / `secondscat_cached`)**: Caches LOS-to-voxel geometry, transmittances, and phase functions along the line of sight, with distance-based striding (`d_far`, `stride_step`).
- **Optimized 3rd-Scattering Kernel (`thirdscat.f90`)**: Filters valid atmospheric voxels upfront, precomputes $O(N)$ source-to-voxel fluxes and voxel-to-observer gains, and short-circuits terrain blocking above maximum relief (`z_max_terr`).
- **Dual-Zone Octree Subdivision (`zone_scat_dual`)**: Simultaneously builds 2nd- and 3rd-order scattering voxel grids in a single octree pass.
- **Cloud Layer Radiative Transfer**

---

## Installation & Compilation

### Prerequisites
- A Fortran 90/2003+ compiler (`gfortran` recommended)
- Standard POSIX shell (`bash`)

### Clone & Build

```bash
mkdir -p ~/git
cd ~/git
git clone https://github.com/aubema/illumina.git
cd illumina
git checkout v3.0
bash ./bin/makeILLUMINA
```

> **Note**: Compilation produces temporary module files (`illumina_dims_mod.mod`, `illumina_scat_interfaces.mod`) which are automatically used during linking and can be safely cleaned up afterward.

---

## Input Files

ILLUMINA reads its main configuration from `illumina.in` in the working directory, along with binary (`width x width` double-precision grids, up to `512 x 512`) and ASCII files prefixed by `<basenm>`:

| File | Format | Description |
| :--- | :--- | :--- |
| `illumina.in` | ASCII | Main run configuration (geometry, observer, wavelength, AOD, clouds, scattering level) |
| `<basenm>_topogra.bin` | Binary | Digital Elevation Model (DEM) terrain altitude (m) |
| `<basenm>_obsth.bin` | Binary | Mean sub-grid obstacle height (m) |
| `<basenm>_obstd.bin` | Binary | Mean free path between sub-grid obstacles (m) |
| `<basenm>_obstf.bin` | Binary | Sub-grid obstacle filling factor ($0 \le f \le 1$) |
| `<basenm>_altlp.bin` | Binary | Luminaire mounting height above ground (m) |
| `<basenm>_lumlp_XXX.bin` | Binary | Luminaire radiant flux map for lamp type `XXX` (`001`..`ntype`) |
| `<basenm>_fctem_XXX.dat` | ASCII | Angular emission photometry (181 zenith angles, $0^\circ$–$180^\circ$) for lamp type `XXX` |
| `origin.bin` | Binary | Source origin mask (`1` = VIIRS satellite-inverted flux, `0` = ground inventory) |
| `<diffil>` / `<layfile>` | ASCII | Aerosol scattering cross-section and phase function tables (181 angles) |

---

## Outputs

Upon completion, ILLUMINA generates:

- **`<basenm>.out`**: Detailed text log containing run metadata, step-by-step line-of-sight integration diagnostics, scattering ratios (`2nd/1st`, `3rd/1st`), direct irradiances ($\text{W}\,\text{m}^{-2}\,\text{nm}^{-1}$), and direct, cloud, diffuse, and total radiances ($\text{W}\,\text{sr}^{-1}\,\text{m}^{-2}\,\text{nm}^{-1}$).
- **`<basenm>_contrib_tot.bin`**: 2D binary spatial map of each pixel's contribution ($\text{W}\,\text{sr}^{-1}\,\text{m}^{-2}\,\text{nm}^{-1}$) to the total observed radiance.

---

## License & Citation

Copyright © 2026 **Martin Aubé, PhD**

This program is free software: you can redistribute it and/or modify it under the terms of the **GNU General Public License v3.0** (`GPL-3.0`). See the `LICENSE` file or [gnu.org/licenses](https://www.gnu.org/licenses/) for details.

### Contributors
- **Lead Developer**: Martin Aubé
- **Past Contributors**: Loïc Franchomme-Fossé, Mathieu Provencher, André Morin, Alex Néron, Étienne Rousseau, William Desroches, Maxime Girardin, Tom Néron

### Contact
For questions, bug reports, or scientific collaboration: `aubema@gmail.com`
