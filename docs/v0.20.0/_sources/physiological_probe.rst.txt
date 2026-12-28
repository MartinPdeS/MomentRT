Perfused dermis and fiber probes
================================

The :doc:`fiber probe example <gallery/spectral/perfused_probe>` follows a
signal from an illumination fiber through a perfused sample to a filtered
photodiode. The tissue fractions, probe dimensions, electrical parameters
and source powers in that example are illustrative. They do not describe
a calibrated instrument or a patient.

From blood composition to absorption
------------------------------------

Use ``rt.PerfusedDermis`` for a spectral material between 400 and 1000 nm.
Use ``rt.Dermis`` for the original single-wavelength hydration model.
Both can fill the dermal layer in ``rt.models.skin.TwoLayerSkin``.

.. code-block:: python

   import MomentRT as rt

   u = rt.ureg
   dermis = rt.PerfusedDermis(
       blood_volume_fraction=0.03,
       oxygen_saturation=0.80,
       hydration=0.65,
       hemoglobin_concentration=150 * u.g / u.L,
       reduced_scattering_at_500nm=2 / u.mm,
       scattering_power=1.2,
       refractive_index=1.4,
       anisotropy=0.9,
   )
   print(dermis.at(wavelength=850 * u.nm).absorption.to("1/mm"))

Let :math:`B` be blood volume fraction, :math:`S` oxygen saturation,
:math:`H` the water fraction **outside blood**, and :math:`C` the mass of
hemoglobin in grams per litre of blood. Fractions run from zero to one.
The following equations give absorption in inverse millimetres.

.. math::

   \mu_{a,b} &= \frac{\ln(10) C}{64500 \times 10}
       [ S\epsilon_{\mathrm{HbO_2}} + (1-S)\epsilon_{\mathrm{Hb}} ], \\
   \mu_a &= B\mu_{a,b}+(1-B)[H\mu_{a,w}+(1-H)0.1].

The molar mass converts mass concentration to molarity. The logarithm
converts decadic extinction to exponential attenuation, and dividing by
ten converts inverse centimetres to inverse millimetres. At 850 nm the
example gives about 0.05248 inverse mm. Reduced scattering follows
:math:`\mu_s'(\lambda)=\mu_s'(500\,\mathrm{nm})(\lambda/500\,\mathrm{nm})^{-b}`.
The solver interpolates the coefficients linearly on the combined spectral
grid. It rejects extrapolation.

Data and model provenance
~~~~~~~~~~~~~~~~~~~~~~~~~

* **Hemoglobin.** Scott Prahl's
  `OMLC molar extinction table <https://omlc.org/spectra/hemoglobin/summary.html>`_
  credits W. B. Gratzer and N. Kollias. The packaged
  ``MomentRT/materials/hemoglobin.csv`` contains the 301 rows from 400 to
  1000 nm at 2 nm intervals. Columns are vacuum wavelength in nm, then
  oxygenated and deoxygenated extinction in L/(mol cm). The table gives
  319.6 and 3226.56 at 660 nm, and 1058 and 691.32 at 850 nm.
  Prahl gives 64500 g/mol and an example concentration of 150 g/L.
* **Water.** The model reuses ``MomentRT/materials/water_absorption.csv``,
  the project's water absorption table in inverse centimetres, based on
  `Hale and Querry (1973) <https://doi.org/10.1364/AO.12.000555>`_.
  See also the `OMLC water data <https://omlc.org/spectra/water/abs/hale73.html>`_.
* **Mixture and scattering.** See
  `Jacques (2013) <https://doi.org/10.1088/0031-9155/58/11/R37>`_
  for tissue chromophores and scattering power laws, and the
  `OMLC skin spectroscopy model <https://omlc.org/news/apr08/skinspectra/index.html>`_
  for blood fraction and oxygen saturation. The compartment weighting here
  is a MomentRT modelling choice. The dry baseline of 0.1 inverse mm comes
  from the existing Dermis preset. The example scattering amplitude,
  exponent, refractive index and anisotropy are user inputs.
  The homogeneous mixture omits vessel packaging and changes in scattering
  with perfusion. It treats blood absorption as hemoglobin only.

Relating an adjoint to oxygenation
-----------------------------------

With ``rt.P1(retain_adjoint=True)``, call the following on a monochromatic
result that measured named detectors.

.. code-block:: python

   study = result.sensitivities(batch_size=4)
   loss = study.physiological_sensitivities(parameter="oxygen_saturation")
   fractional_change = -0.01 * loss
   print(study.region_names, fractional_change)

Each entry is :math:`-\partial\ln P/\partial S` for one detector and region,
computed by multiplying the regional absorption derivative by
:math:`\partial\mu_a/\partial S`. The example predicts a **one percentage
point** increase in saturation. The same method supports
``blood_volume_fraction`` and ``hydration``. Other materials contribute zero.
A positive loss means less collected power. The oxygen response reverses
sign between 660 and 850 nm because the two extinction spectra cross.
A derivative checks the local response of the chosen model. Assess
mesh convergence and compare with independent transport data before
interpreting the result as a physical measurement.

From optical power to photocurrent
----------------------------------

``SurfaceSource.fiber_on_face`` applies an explicit coupling efficiency to
the launched power or spectrum and illuminates a disk of the core diameter.
By default this is diffuse input. Supply both ``numerical_aperture`` and
``coupling_index`` to specify constant radiance inside a normal launch
cone. The half-angle in the coupling medium is
:math:`\arcsin(\mathrm{NA}/n)`. A 1 mW launch with 80% efficiency injects
0.8 mW at any NA with interface losses disabled. Changing NA at fixed injected power affects SP3 and P3
through their angular boundary moments. P1 retains only the incoming
partial current, so its fluence is independent of launch NA at fixed
footprint and coupled power. The model omits modal structure.

A Gaussian spectrum from ``rt.models.spectrum.Gaussian``
approximates an LED on a finite wavelength grid.

``SurfaceDetector.fiber_on_face`` uses the geometric half-angle
:math:`\arcsin(\mathrm{NA}/n)` for a normal multimode fiber, with external
coupling index :math:`n`. The Lambertian power fraction is
:math:`(\mathrm{NA}/n)^2`. See R. Paschotta,
`Acceptance Angle in Fiber Optics <https://www.rp-photonics.com/acceptance_angle_in_fiber_optics.html>`_,
RP Photonics Encyclopedia. This baseline assumes no mode overlap or Fresnel loss.
See :doc:`detectors` for angular profiles and optional interface transmission.

``Photodiode.read`` starts with accepted optical power, ignoring any previous
electrical conversion. It integrates spectral power times the filter's
power transmission and responsivity using the measurement grid. Include
filter edges and refine the grid to resolve sharp features. For a single
wavelength the three quantities multiply directly.

.. math::

   I = \int P_\lambda T(\lambda) R(\lambda)\,d\lambda,
   \qquad \sigma_I = \sqrt{[2q(I+I_d)+i_n^2]\Delta f}.

Here :math:`I_d` is dark current, :math:`i_n` is independent input noise
density in A per square root Hz and :math:`\Delta f` is the one-sided
equivalent noise bandwidth in Hz. The shot-noise relation follows
`Hamamatsu's photodiode technical note, section 1-2
<https://hep.hamamatsu.com/content/dam/hamamatsu-photonics/sites/documents/99_SALES_LIBRARY/ssd/compound_kird9004e.pdf>`_.
The reported SNR is signal current divided by RMS current noise, not the
SNR of a change in oxygenation. At saturation the result flags overload
and returns no SNR. It does not simulate clipping, gain or correlated noise.

Scanning multiple sources on a CPU
----------------------------------

.. code-block:: python

   launches = {"left": left_fiber, "right": right_fiber}
   transfer = simulation.transfer_matrix(sources=launches, batch_size=2)
   for name, result in simulation.iter_sources(sources=launches, batch_size=2):
       print(name, result.detector_power)

Use one of these calls per scan. Each call factors one steady-state P1
matrix for the common wavelength, mesh, materials and boundaries. Different
source footprints, powers and faces have independent right-hand sides.
Transfer rows follow the source mapping and columns follow detector order,
normalized by **coupled** power. Use ``run_sources`` to keep every field,
or ``iter_sources`` to process and discard fields. Passing a list directly
to the simulation still illuminates all its members simultaneously.

The adjoint batch size bounds temporary transpose loads. The returned study
still stores the per-detector derivatives and fields. Different wavelengths
require separate solves. Timing depends on the mesh, batch size, memory
and CPU. This path uses OptiFEM sparse LU.

Run ``python tools/benchmark_source_scan.py`` to compare eight independent
launches with two blocks of four. It checks all 24 accepted powers at a
relative tolerance of 1e-10 and prints median times for three measured
runs after warmup.
