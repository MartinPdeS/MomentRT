# Changelog

User-visible changes and scientific corrections are recorded here. Historical
entries start at 0.9.0; earlier changes remain available in the repository tags.
The compatibility and deprecation policy is in [CONTRIBUTING.rst](CONTRIBUTING.rst).

## [Unreleased]

## [0.21.0] - 2026-12-29

- Solve PN and SPN with quadratic tetrahedra, two-level Schwarz, residual callbacks, reusable plans and optional warm starts. Require OptiFEM 0.39.3.
- Refine moment and index-interface models using detector-weighted spatial variation. Adapt transient P1 steps by step doubling.
- Transfer absorbed power into steady heat conduction. Export spectral and transient arrays in compressed NPZ files.
- Select candidate receivers by regional sensitivity and rim spacing, initialize absorption fits from previous solutions and validate instrument dimensions.

## [0.20.0] - 2026-12-28

- Select detector channels against the worst of several sensitivity scenarios. Estimate parameter changes and uncertainties from noise-weighted detector power differences.
- Reuse only compatible LDLT factors between wavelengths with newer OptiFEM releases.
- Check signed fluence, linear residuals, power balance, aperture areas and detector references with user-defined tolerances via SimulationResult.verify().

## [0.19.1] - 2026-12-23

- Add coverage, browser asset and README checks to the development workflow.
- Include test configuration, supporting tools and example scripts in the source distribution.

## [0.19.0] - 2026-12-18

- Share one solver setup across independent monochromatic P1, SP3 and P3 source batches.
- Integrate angular boundary traces for fiber receivers and support tilt, shaped emission and single-pass Fresnel transmission. P1 retains its Lambertian approximation.
- Monitor individual source and detector channels during adaptive refinement with stagnation detection and node budgets.
- Document Monte Carlo comparisons and near-source accuracy limits. Negative angular predictions raise an error.
- Require OptiFEM 0.12 or later. GPU execution requires a device-enabled build.

## [0.18.1] - 2026-12-17

- Preserve custom launch fiber names so named source batches keep one entry per emitter. This is the first published 0.18 release and includes the launch-cone features below.

## [0.18.0] - 2026-12-17

- Add optional numerical aperture and coupling index to SurfaceSource.fiber_on_face. SP3, P3 and the higher-order moment solvers now project uniform launch cones onto their angular boundary moments.
- Support multiple launch cones on the same face while conserving injected power. Omitting both angular parameters preserves diffuse illumination. P1 still uses coupled power alone.

## [0.17.0] - 2026-12-16

- Require OptiFEM 0.4 or newer for planned assembly, additional direct and iterative P1 solvers and detector-guided refinement.
- Add frequency-domain P1 and experimental higher angular orders, dielectric stacks and internal partial-current interfaces.
- Add tissue mixtures, signed sensitivity metrics, sensor subset selection and grouped absorption inversion.
- Add Cartesian cuts, field and mesh sliders, layer views, flux lines, VTK export and a four-illumination reconstruction tutorial.
- Derive harmonic transport, angular order, interface currents, adjoint refinement, noise-weighted sensor selection and regularized inversion in the theory guide.

## [0.16.1] - 2026-12-16

- Add interactive 3D sensitivity banana examples with adjustable isosurfaces,
  horizontal depth slices and predicted detector power loss for a moving absorber.

## [0.16.0] - 2026-12-16

- Require Python 3.12+, NumPy 2+ and OptiFEM 0.3.0+. All finite models use
  OptiFEM for sparse assembly and solves. SciPy is now a development extra.
- Replace Gmsh generation and refinement with OptiFEM. Regenerate meshes and
  check source and detector convergence when comparing with earlier results.

## [0.15.4] - 2026-12-15

## [0.15.3] - 2026-12-15

## [0.15.2] - 2026-12-15

- `StructuredMedium.plot(opacity=1)` now renders a solid sample. Explicit opacity applies to the background and every region. Omitting it keeps the translucent defaults.
- Matte faces and grouped outlines distinguish layers, boxes and spheres. Later regions draw shared rectangular patches once, so hiding a region also hides its shared patch.
- The layered sample gallery now compares the 3D fluence rate with three depth profiles through the sample.

## [0.15.1] - 2026-12-14

- The README and documentation now share the same light and dark SVG logos.

## [0.15.0] - 2026-12-14

### Added

- `SimulationResult.sensitivities()` builds a reusable `SensitivityStudy` for named detectors on a steady-state P1 solution with `retain_adjoint=True`. Compare fractional absorption and reduced-scattering responses by material region.
- Select a detector by name with `result.sensitivity(detector=...)`, inspect its nodal adjoint and compute cell-averaged absorption sensitivity on Cartesian meshes.
- Explore the sensitivity banana and detector adjoint in interactive 3D views with independent layer controls. The updated skin example checks regional derivatives against forward perturbations.

## [0.14.1] - 2026-12-14

### Added

- Two steady-state P1 adjoint examples map absorption sensitivity in three-layer skin and compare detector spacings of 2, 4 and 6 mm. Central differences check the dermal derivatives.

### Changed

- The documentation homepage now shows a simulated 850 nm light field in layered skin, the Radiance logo and featured examples. The searchable gallery uses compact cards with figures from each example.

## [0.14.0] - 2026-12-12

### Added

- Steady-state P1 results can reuse the forward factorization to compute
  elementwise detector-power derivatives for absorption and reduced scattering.
  The new gallery example checks a layer prediction against a forward solve.
- A sparse ordering benchmark compares time, fill, memory and solution accuracy
  across P1, SP3 and P3 systems.

### Changed

- P3 requests the MMD_AT_PLUS_A ordering from SuperLU to reduce factorization
  fill on the benchmark meshes.

## [0.13.1] - 2026-12-10

## [0.13.0] - 2026-12-03

### Added

- Four offline NIRFASTerFF steady-state P1 reference cases, with regression
  tests for nodal fluence and signed annular power and an executable gallery
  comparison. Development scripts reproduce the FEM and MCDataset benchmarks.

### Changed

- Surface detectors raise `NegativeDetectorPowerError` when integrated power
  is negative beyond roundoff. Signed boundary fields remain available for
  diagnosis, and mesh-convergence reports retain the rejected aperture area.

## [0.12.2] - 2026-11-17

### Added

- Two biomedical contact-fiber studies comparing layer-specific absorption
  changes and dermis thickness across source-detector distance, with
  mesh-sensitivity diagnostics and gallery cards.

## [0.12.1] - 2026-11-17

### Added

- Executable two-fiber reflectance study on three-layer skin, comparing
  collected power across source-detector separations and dermal absorption
  levels, with mesh-refinement diagnostics and an interactive gallery preview.

### Changed

- Clarify package descriptions and discovery keywords across Python, Conda,
  citation, and archive metadata.

## [0.12.0] - 2026-11-16

## [0.11.1] - 2026-11-07

## [0.11.0] - 2026-11-07

### Added

- `TransientP1` for time-dependent coupled fluence and element-centered
  current, with sampled diffuse pulses, layered materials, time-resolved
  contact-detector power, and energy-storage diagnostics. The model requires
  an explicit uniform energy speed and zero initial fields; its early-time and
  near-source predictions require independent transport validation.
- Reusable skin and layered-phantom models, Gaussian and Lorentzian source
  spectra, and biomedical contact-sensor examples with 3D visualizations.
- Domain-level imports such as `MomentRT.transport.TransientP1` and
  `MomentRT.materials.Epidermis`, alongside existing top-level imports.

### Changed

- Organize FEM and phase-function implementations into packages while retaining
  their established public import paths. Prepare finite-element geometry and
  source quadrature together for each solve or sweep.
- Use TypedUnit for dimensional validation. This release requires
  `TypedUnit>=0.3.0,<0.4` and Pint `>=0.24,<0.26`.
- Reorganize the executable example gallery by task. Links to examples moved
  to different gallery sections need to be updated.

## [0.10.0] - 2026-11-03

### Fixed

- Correct the standalone Monte Carlo sensor reference: stop at every layer
  interface and sample scattering events using the scattering coefficient while
  applying continuous absorption along traveled segments.
- Regenerate the sensor reference JSON and error plots using reference revision
  2. Earlier reference data distributed with 0.9.0 and 0.9.1 are superseded and
  must not be used to judge P1, SP3, or P3 accuracy. The correction concerns the
  independent reference generator; it does not change the moment solvers.
- Remove obsolete `viz` extras from the README's setup commands and use the
  development environment's interpreter consistently.

### Added

- `MeshConvergence` studies with incremental progress tables, timing,
  diagnostic assessments, and shaded power and footprint tolerances.
- Executable inverse and mesh-convergence examples for a layered sample,
  including a documented synthetic fit and numerical convergence limits.
- Public `P1` and `InfiniteP1` solver names and dedicated transport modules.

- Independent reference checks for absorbing-layer transmission, unscattered
  transmission, a layered isotropic RTE solution, artificial-interface
  invariance, Henyey–Greenstein moments, and all-face energy accounting.
- Reference diagnostics for face escape, unscattered power, absorption, and
  the uncertainty of the correlated energy-balance residual.
- A contributor guide covering setup, verification, documentation, packaging,
  releases, and the API compatibility policy.
- Changelog integration with the shared maintenance release tools.


### Changed

- Organize result containers into a `results` package while retaining public
  imports. Preserve `Diffusion` and `InfiniteDiffusion` as P1 aliases.
- Draw all tetrahedral and Cartesian mesh overlay edges instead of sampling
  a fixed number; very fine mesh overlays can take longer to render.

## [0.9.1]

### Added

- Source spectral densities and detector responsivity on the existing source and
  detector classes, with explicit broadband optical power and photocurrent
  integration and retained monochromatic reference solves.
- Spectrum plotting and resampling, shared face-placement conventions, and
  direct aperture-area access on broadband measurements.
- `mesh_convergence` and `spectral_convergence`, including explicit refinement
  grids, failure records, and recommendations from stable final refinements.
- Executable solver-scaling and expanded sensor-validation examples.

### Compatibility

- Keep `convergence_study` and `full_hemisphere_on_face` as supported entry points.
- Preserve monochromatic source configuration and independent wavelength sweeps.
- The Monte Carlo reference dataset in this release is superseded by the
  correction under Unreleased above.

## [0.9.0]

### Added

- Detector convergence studies using tetrahedral target resolutions and contact
  refinement, with sampled footprint and detector-power diagnostics.
- A P1, SP3, and P3 solver-scaling benchmark utility.
- An initial layered-sensor Monte Carlo comparison and published reference
  report. Its reference data are superseded by the correction under Unreleased.

[Unreleased]: https://github.com/MartinPdeS/MomentRT/compare/v0.21.0...HEAD
[0.21.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.21.0
[0.20.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.20.0
[0.19.1]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.19.1
[0.19.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.19.0
[0.18.1]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.18.1
[0.18.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.18.0
[0.17.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.17.0
[0.16.1]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.16.1
[0.16.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.16.0
[0.15.4]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.15.4
[0.15.3]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.15.3
[0.15.2]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.15.2
[0.15.1]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.15.1
[0.15.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.15.0
[0.14.1]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.14.1
[0.14.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.14.0
[0.13.1]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.13.1
[0.13.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.13.0
[0.12.2]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.12.2
[0.12.1]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.12.1
[0.12.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.12.0
[0.11.1]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.11.1
[0.11.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.11.0
[0.10.0]: https://github.com/MartinPdeS/MomentRT/releases/tag/v0.10.0
[0.9.1]: https://github.com/MartinPdeS/MomentRT/compare/v0.9.0...v0.9.1
[0.9.0]: https://github.com/MartinPdeS/MomentRT/compare/v0.8.4...v0.9.0
