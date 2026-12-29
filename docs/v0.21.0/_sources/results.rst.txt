Results and visualization
==========================

Simulation results keep fields, units, and provenance together. Plotting is a
view of the computed arrays; it does not modify the numerical result.

Fluence rate
------------

``result.fluence`` is a :class:`~MomentRT.ScalarField` of nodal fluence rate
:math:`\Phi`, with units of watts per square metre. ``values`` is a Pint
quantity shaped like its associated Cartesian mesh. Infinite and finite
solutions also carry metadata describing the transport model, wavelength, and
source configuration.

The default Plotly view uses a volume trace. Its opacity slider changes the
volume transparency in the browser; ``opacity=...`` chooses the starting
value. ``scale="log"`` colors points by :math:`\log_{10}(\Phi)` while hover
labels and stored values remain in physical units. Log rendering rejects
nonpositive data instead of silently clipping it.

.. figure:: _static/images/infinite-fluence-volume.png
   :align: center
   :alt: Interactive MomentRT volume rendering captured as a static image, showing point-source fluence decreasing radially.
   :width: 85%

   A screenshot of the Plotly volume generated from a MomentRT
   ``ScalarField``. In a live figure the opacity control remains interactive.

Other scalar-field views are:

* ``view="slices"`` shows the actual central grid plane along each Cartesian
  axis. Values are not interpolated onto arbitrary section locations.
* ``view="isosurfaces"`` displays surfaces of constant field value. This can
  expose spatial structure, though nested surfaces can occlude each other.
* ``view="volume"`` integrates translucent samples through the volume. It
  gives an overall spatial impression; crowded or dense grids can take longer
  to redraw as opacity changes. ``isosurface_count`` controls the number of
  iso levels used for this rendering.

In isosurface mode, ``isosurface_count`` sets how many surface levels Plotly
extracts between the minimum and maximum display values. A larger count shows
more levels and can add detail, though nested surfaces may occlude each other
and rendering can take longer. If omitted, MomentRT keeps six levels for
``view="isosurfaces"`` and eight for ``view="volume"``.

For example:

.. code-block:: python

   figure = result.fluence.plot(
       view="volume",
       scale="log",
       opacity=0.12,
       show=False,
   )

   figure.write_html("fluence.html")

For example, request more constant-fluence surfaces:

.. code-block:: python

   figure = result.fluence.plot(
       view="isosurfaces",
       scale="log",
       opacity=0.28,
       isosurface_count=12,
       show=False,
   )

The volume view is a rendering of sampled nodal values, not a geometric
boundary or a claim that every displayed contour is resolved. Mesh refinement
and model validation remain numerical tasks.

Source and detector overlays
-----------------------------

Use ``overlays`` to place instrument geometry on the same 3D axes as a
scalar field. Sources draw their illumination marker, disk, or full-face
patch. Contact detectors draw an aperture and an outward collection axis.
For example:

.. code-block:: python

   figure = result.fluence.plot(
       view="volume",
       scale="log",
       overlays=[source, reflection_detector, transmission_detector],
       show=False,
   )

The sequence order determines drawing and legend order. Set ``name`` and
``color`` on each source or detector to control its legend entry and color:

.. code-block:: python

   figure = result.fluence.plot(
       overlays=[source, reflection_detector],
       length_unit="mm",
       show=False,
   )

All overlays use the displayed coordinate unit. Each object's related
traces share a legend group: hiding a detector hides both its aperture and
collection axis. The volume opacity slider changes only the fluence trace.
Overlays do not change the field, detector power, source configuration, or
energy accounting.

Full-face illumination needs physical sample bounds. The finite solver
records those bounds in the fluence metadata, so its fields can place a
``UniformSurfaceSource`` on the correct face. The observation window of an
infinite-medium field is not a sample boundary and is not used as one.
Explicit point, disk, and aperture coordinates can be drawn without those
physical bounds.

``simulation.plot_system()`` uses the same object-owned
``_add_to_figure(figure=..., context=...)`` hooks, keeping source and
detector styling consistent across views. These hooks are internal; the
public entry point for composing field figures is ``overlays``.

Collected-power spectra use wavelength and power axes, so geometric
overlays belong on a constituent spatial field:
``spectrum.results[2].fluence.plot(overlays=[source, detector])``.
See the :doc:`spectral detector example
<gallery/spectral/spectral_detectors>` for both figures.

Diffusive flux
--------------

For finite FEM simulations, ``result.flux`` is an element-centered
:class:`~MomentRT.VectorField` with units of :math:`\mathrm{W\,m^{-2}}`:

.. math::

   \mathbf J_e=-D_e\nabla\Phi\vert_e.

The gradient is constant inside each linear tetrahedron. Values are not
averaged across element faces or optical interfaces. ``result.flux.plot()``
shows a sampled set of 3D arrows; ``max_vectors`` controls how many arrows are
drawn. Their lengths are scaled for visibility and should be read as direction
and relative magnitude, not a calibrated length scale.

Sample geometry and sections
----------------------------

``sample.plot()`` displays the rectangular extent and transparent construction
surfaces for layers, boxes, and spheres. This is helpful for checking names,
placement, and overlap order, but it is not the resolved Boolean material
map. A cross-section is sampled at cell centers and resolves the same
insertion-order precedence used by material lookup.

.. figure:: _static/images/sample-geometry.png
   :align: center
   :alt: MomentRT 3D construction view of a layered rectangular sample with a spherical inclusion.
   :width: 85%

   Named geometry primitives are shown as transparent surfaces. Later regions
   replace earlier materials in overlaps; the display is not Boolean
   subtraction.

Use ``sample.section(...)`` for numerical section data or
``sample.plot_section(...)`` for an interactive Plotly view. ``normal``
selects the plane normal and ``position`` is an absolute coordinate with
length units. Resolution gives horizontal and vertical cell counts. Thin
features may be missed unless the resolution is fine enough.

Finite-field view
-----------------

.. figure:: _static/images/finite-fluence-slices.png
   :align: center
   :alt: Logarithmic fluence on three central planes in a finite sample under circular surface illumination.
   :width: 85%

   The planes show the same finite-element nodal field through a bounded
   sample. This plot is useful for inspecting penetration with physical axes;
   it does not add detector optics or measurement apertures.

Energy and solver diagnostics
-----------------------------

For finite samples, ``result.energy_balance`` contains ``incoming_power``,
``absorbed_power``, ``escaping_power``, and ``residual_power`` as unit-bearing
quantities. ``result.outgoing_power_by_face`` separates escaping power by
sample face. This is total face-integrated power, not a detector collection
efficiency.

Configured :doc:`detectors` have a separate output:
``result.detectors[name]`` is a ``DetectorResult``, and
``result.detector_power[name]`` is its collected power.
The result includes sampled and geometric aperture areas and the angular
acceptance fraction. These are passive readouts of the escaping field;
they are not subtracted again from the energy balance.

``result.boundary_fields[face]`` contains the boundary quadrature positions,
area weights, and escaping irradiance used for collection. Its
``escaping_power`` integrates the full face. Boundary arrays are snapshots,
so later edits to source or material configurations do not change them.

For a :doc:`wavelength sweep <spectral>`, the returned spectral result keeps
one ordinary result per wavelength in ``results`` and stacked detector
powers in ``detector_power``. The wavelength vector preserves the requested
ordering; the sweep does not integrate these independent powers into a
broadband signal.

For a source configured with ``SourceSpectrum``, ``simulation.run()`` returns
``BroadbandSimulationResult``. Its detector entries provide ``spectral_power``,
integrated ``collected_power``, and optional ``spectral_photocurrent`` and
``photocurrent`` when responsivity is supplied. ``reference_results`` retains
the one-watt monochromatic fields and footprint diagnostics used to compute
the spectral transfer response. See :doc:`spectral` for their units and
integration interval; those reference fields are not spectral densities.

``result.diagnostics`` includes:

* ``linear_relative_residual``: relative residual of the sparse algebraic
  system after solving.
* ``minimum_fluence``: smallest nodal value; nonpositive values are reported,
  not clipped.
* ``tetrahedron_count``: number of linear tetrahedral elements.
* ``source_quadrature_area``: disk area sampled by triangle quadrature, or the
  entire face for uniform illumination.
* ``source_geometric_area``: the configured disk or face area.
* ``preparation_reused``: whether this solve reused the prepared geometry
  from an earlier wavelength in the same sweep.

These diagnostics help identify algebraic errors and under-resolved
discretization. Energy conservation is necessary for a consistent solve, but
it does not establish agreement with radiative transfer or an experiment.

The :doc:`detector convergence study <convergence>` organizes these area
diagnostics and collected-power comparisons across explicit mesh levels.
It preserves failed resolution checks and returns no recommended mesh when
the supplied fine levels do not satisfy the requested criteria.

Interpreting a result summary
-----------------------------

``result.summary()`` includes available model provenance, wavelength, mesh,
energy balance, footprint areas, and negative-value warnings. It says when no
convergence study is supplied. Pass a separately computed detector study using
``result.summary(convergence=study)`` to include its outcome; the caller must
check that the study applies to that result. Area agreement and a converged
mesh do not establish transport-model accuracy.

Detector sensitivity on a fixed mesh
-------------------------------------

Use the :doc:`adjoint example <gallery/inverse_problems/adjoint_sensitivity>`
to estimate how changes in absorption or reduced scattering affect collected
optical power. Set ``retain_adjoint=True`` on the steady-state P1 solver before
running the simulation. Each monochromatic result then retains its own solver
state and finite-element data. Leave this option off to save memory when
running large sweeps.

.. code-block:: python

   sensitivity = result.sensitivity(detector=detector)
   depth = sensitivity.positions[:, 2] - sample.origin[2]
   top = depth < 1 * ureg.mm
   change = sensitivity.absorption[top].sum() * (0.001 / ureg.mm)

For the discrete system :math:`Au=b`, the measured power is
:math:`P=c^T u + P_0`. The vector :math:`c` uses the same face quadrature,
aperture, Robin leakage and angular acceptance as the forward measurement.
The incident contribution :math:`P_0` stays fixed. One transpose solve
:math:`A^T\lambda=c` gives both derivatives via

.. math::

   \frac{\partial P}{\partial \theta_e}
   = -\lambda_e^T \frac{\partial A_e}{\partial \theta_e} u_e .

Here :math:`e` denotes one tetrahedron. Both coefficients change the
diffusion length by :math:`\partial D / \partial \theta_e = -3D^2`.
Absorption also changes the consistent mass term. Each signed derivative
has units of W m and already includes element volume. Divide by the element
volume to compare sensitivity densities on meshes with unequal cell sizes.

The prediction is local to the solved coefficients. Keep the mesh, source,
interfaces, boundary conditions and detector fixed. A small adjoint residual
checks the linear solve only. Check mesh convergence and the suitability of
P1 for your experiment separately.

For a spatial map, the :doc:`three-layer sensitivity banana
<gallery/inverse_problems/adjoint_banana>` groups elements into bins.
For a bin of volume :math:`V` and baseline power :math:`P`, it plots

.. math::

   K = -\frac{1}{P V} \sum_{e \in \mathrm{bin}}
       \frac{\partial P}{\partial \mu_{a,e}} .

A uniform absorption increase :math:`\Delta\mu_a` in the bin gives a
first-order fractional power loss :math:`K V \Delta\mu_a`. The white
markers trace the depth of peak sensitivity within a central strip.
The :doc:`detector spacing example <gallery/inverse_problems/adjoint_spacing>`
instead sums derivatives over whole layers and checks the dermal response
against two additional forward solves.

Explore the banana in 3D
~~~~~~~~~~~~~~~~~~~~~~~~

Start with the :doc:`interactive 3D banana <gallery/inverse_problems/banana_depth>`.
Rotate it to see the width perpendicular to the source–detector axis.
At a lower threshold of 0.26 mm⁻² the two ends are connected. Raise
it to 0.50 mm⁻² to see the bridge disappear. The central cells peak
near 0.45 mm⁻² in this particular 6 mm geometry. The missing bridge
still contributes to the measured response.

Use the depth slider below the 3D view to inspect horizontal sections
through the same cells. The dotted circles project the contacts onto
each slice. For a quantitative comparison, :doc:`move a small absorber
<gallery/inverse_problems/banana_absorber>` along three depth scans.
That example integrates the signed density over a fixed volume and
reports the predicted power loss in picowatts.

Compare named detectors and layers
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Pass a dictionary of detectors to the simulation and use
``rt.P1(retain_adjoint=True)``. For one detector, use
``result.sensitivity(detector="6 mm")`` with its configured name.
For all detectors, build a study once and reuse it.

.. code-block:: python

   study = result.sensitivities()
   losses = study.region_sensitivities().to("mm")
   print(tuple(study.detectors), study.region_names, losses)
   study.plot_regions()
   study.plot_banana()
   study.plot_adjoint()

Each row corresponds to one detector in measurement order. Each column
gives the fractional power loss per unit absorption increase in one region.
For example, multiply the Dermis column in mm by a small absorption increase
in inverse mm to predict the fractional loss at each detector. Use
``parameter="reduced_scattering"`` for the corresponding scattering response.
Both quantities require positive collected power. The solver assigns each
element to a single region, including background where present.

Regional sums work on both mesh types. On a Cartesian mesh,
``study.sensitivities["6 mm"].absorption_density()`` gives the signed cell
density defined above. The two 3D views use a common scale across detectors
within each view. Select a detector and click layer names to toggle the
interfaces. Use ``layers=False`` to omit them. The logarithmic adjoint view
requires positive values throughout the field.

Each detector costs one transpose solve and stores its own fields.
Plotting reuses those fields. You can release the forward result and its
factorization after creating the study.

Inspect the detector adjoint
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

With ``retain_adjoint=True``, the same transpose solve also returns
``sensitivity.adjoint``, a dimensionless scalar field at the forward mesh nodes.

.. code-block:: python

   sensitivity = result.sensitivity(detector=detector)
   figure = sensitivity.adjoint.plot(
       view="volume",
       overlays=[detector],
       show=False,
   )

For a change in the nodal power load at fixed detector and direct incident
term, :math:`\Delta P = \lambda^T \Delta b`. The adjoint shows which
nodal sources contribute most to the detector. The absorption sensitivity
also depends on the forward field. Compare all three adjoints in the
:doc:`detector spacing example <gallery/inverse_problems/adjoint_spacing>`.

Compare fields and inspect the interior
---------------------------------------

Use :doc:`theory/detector_math` for the sign and units of sensitivity
density. See :doc:`advanced` for runnable plotting examples.

* ``plot_planes`` samples real Cartesian nodal fields by trilinear
  interpolation on parallel planes. Positions are signed offsets from
  the common grid center. The interpolated view can differ from the
  piecewise linear tetrahedral solution.
* ``plot_clip`` draws six opaque faces. Corners are absolute coordinates
  and snap inward to grid nodes. The full-field color range stays fixed,
  so changes in brightness reflect the exposed values.
* ``plot_sequence`` uses one color scale over all frames. A faint late
  frame can reflect an actual drop in signal. ``plot_layers`` adds a
  display gap between planar layers without changing the solved geometry.
* ``plot_streamlines`` takes Euler steps along normalized cell currents,
  each one tenth of the smallest Cartesian spacing. Line density depends
  on the seeds. It cannot quantify power or individual photon paths.
* ``result.export_vtk`` writes the tetrahedra, nodal fluence and cell
  currents in SI units. A refracting interface uses averaged nodal values
  for display. Inspect ``diagnostics["element_fluence"]`` for each trace.
