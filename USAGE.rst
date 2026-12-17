MomentRT usage guide
====================

Skin contact-sensor example
---------------------------

This complete example constructs a finite skin sample and a source and detector
on its upper face, refines a tetrahedral mesh around the contacts, and solves
with P1. The preset contains coefficients near **850 nm** interpolated from
one ex vivo skin dataset; its dimensions and optical properties are
illustrative rather than patient-specific.

.. code-block:: python

   import MomentRT as rt
   from MomentRT.models.skin import ShimojoThreeLayer850nm

   ureg = rt.ureg

   sample = ShimojoThreeLayer850nm(
       origin=(-3, -3, 0) * ureg.mm,
       size=(6, 6, 4) * ureg.mm,
   )

   source = rt.SurfaceSource.on_face(
       sample=sample,
       face="z_min",
       coordinates={"x": -1 * ureg.mm, "y": 0 * ureg.mm},
       radius=0.8 * ureg.mm,
       wavelength=850 * ureg.nm,
       optical_power=1 * ureg.mW,
   )

   detector = rt.SurfaceDetector.full_hemisphere_on_face(
       sample=sample,
       face="z_min",
       coordinates={"x": 1 * ureg.mm, "y": 0 * ureg.mm},
       radius=0.8 * ureg.mm,
   )

   mesh = rt.TetrahedralMesh.from_sample(
       sample=sample,
       resolution=0.4 * ureg.mm,
   )
   mesh.refine_near(
       objects=[source, detector],
       resolution=0.2 * ureg.mm,
       distance=0.3 * ureg.mm,
   )

   solver = rt.P1(
       boundaries=rt.Boundaries.uniform(
           condition=rt.RobinBoundary(effective_reflectance=0),
       ),
   )
   simulation = rt.Simulation(
       medium=sample,
       source=source,
       mesh=mesh,
       solver=solver,
       detectors={"contact": detector},
   )

   result = simulation.run()
   measurement = result.detectors["contact"]

   print(f"Collected power: {measurement.collected_power.to('uW'):~P}")

Check the setup
---------------

Before a run, inspect the solver assumptions and sampled contact areas.

.. code-block:: python

   print(simulation.validate().summary())

Inspect the solution
--------------------

After a run, review the detector measurements, energy balance, and diagnostics.

.. code-block:: python

   print(result.summary())

.. code-block:: python

   system_figure = simulation.plot_system(show=False)
   mesh_figure = mesh.plot(max_edges=4000, show=False)
   fluence_figure = result.fluence.plot(
       view="volume",
       scale="log",
       display_resolution=0.3 * ureg.mm,
       opacity=0.3,
       overlays=[source, detector],
       show=False,
   )
   fluence_figure.show()

The figure objects are Plotly figures; call ``.show()`` on any of them to
rotate, zoom, and inspect values interactively. The complete `executable
example <https://martinpdes.github.io/MomentRT/docs/latest/gallery/getting_started/skin_contact.html>`_
includes the same configuration and generated figures.

.. figure:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/master/docs/images/readme-skin-system.png
   :width: 720
   :align: center
   :alt: Three-dimensional skin sample with surface source and detector.

   The skin construction and contact footprints. Positive z points into the
   sample. Transparent layer surfaces show the construction geometry.

.. figure:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/master/docs/images/readme-skin-mesh.png
   :width: 720
   :align: center
   :alt: Tetrahedral mesh of the skin sample with refinement near the surface contacts.

   Tetrahedral mesh refined near the source and detector. Only a subset of
   edges is displayed; the solve uses the full mesh.

Interpreting the result
-----------------------

* **Skin properties:** the preset uses a shared refractive index and fixed
  coefficients interpolated to 850 nm from Shimojo et al. (2020),
  doi:10.1117/1.JBO.25.4.045002. Individual skin properties, blood content,
  and optical behavior vary. Use explicit or spectral materials when needed.
* **Source and boundaries:** surface-source power is diffuse power already
  coupled into the sample. The model does not simulate collimated LED
  propagation or specular entry losses. Robin effective reflectance is a
  supplied diffuse partial-current coefficient, not a Fresnel value inferred
  from refractive index. Finite solvers currently reject internal index jumps.
* **Detector:** the circular aperture integrates escaping irradiance using a
  Lambertian angular approximation. It is not a Fresnel-resolved radiance or
  a simulation of external detector optics.
* **Accuracy:** P1, SP3, and P3 are distinct approximations to transport, not
  full radiative transfer. Check mesh and source/detector footprint convergence,
  and compare the intended geometry against an independent transport reference
  or measurements. Energy balance and footprint-area agreement alone do not
  establish physical accuracy, especially near illumination. Negative nodal
  values can occur as numerical artifacts; they are reported, not clipped.

The `scientific guide <https://martinpdes.github.io/MomentRT/docs/latest/theory.html>`_
explains the equations and limitations, and the `detector convergence guide
<https://martinpdes.github.io/MomentRT/docs/latest/convergence.html>`_ shows how
to examine mesh refinement.

Explore further
---------------

* `Example gallery <https://martinpdes.github.io/MomentRT/docs/latest/gallery/index.html>`_:
  sample construction, meshes, contact sensors, spectral calculations, and
  comparisons of transport models.
* `Seven-fiber skin probe <https://martinpdes.github.io/MomentRT/docs/latest/gallery/sources_and_detectors/seven_fiber_skin.html>`_:
  six illumination fibers and one collection aperture on layered skin.
* `Spectral modeling <https://martinpdes.github.io/MomentRT/docs/latest/spectral.html>`_:
  spectral materials, source power density, detector responsivity, and
  wavelength-integration convergence.
* `Model selection <https://martinpdes.github.io/MomentRT/docs/latest/model_selection.html>`_:
  choose between the available approximations and review their limits.

MomentRT Studio
---------------

Run ``python -m MomentRT.studio`` to open the local editor. Use
``--no-browser --port 8765`` to start the server without opening a window.
Open the printed loopback address in a WebGL-enabled browser. Stop the
server with Ctrl+C.

Choose a contact example, edit the sample and disks, inspect the fitted
mesh, then select **Validate** and **Run simulation**. The inspector
reports detector power, sampled areas, energy balance and model limitations.
Inspect the fluence plot and repeat with smaller mesh steps before
interpreting the readings. Studio caps FEM nodes at 25,000 for P1, 9,000
for SP3 and 2,500 for P3 to bound interactive solves.

**Save JSON** downloads the project settings for reopening or dropping
onto the workspace. Older projects saved in this browser remain accessible
on the home screen at the same address. Use **Save material** to keep an absorption and reduced
scattering pair locally at the active wavelength.

Edits update the geometry without launching a solve. **Run simulation**
starts a calculation with stage updates in the status bar. **Cancel**
stops the current simulation worker. After physical edits, **Previous
solution** opens the last solved settings and results in a separate tab.
Use Ctrl or Command with C and V to copy an object between tabs, S to save JSON, Z to undo
and Shift+Z to redo. Ctrl+Enter or Command+Enter runs the simulation.

Editing the scene
~~~~~~~~~~~~~~~~~

Use the top tabs to edit objects, inspect the mesh or configure the
solver. On narrow screens, the tabs wrap onto two rows.
Select **Sample** to return to the system view. Choose **Layered** under
**Medium** to add the upper layer.

Use **Add** in the **Sources**, **Detectors** or **Inclusions** tab.
Choose an object in the list. Its colored dot toggles visibility and
its menu offers renaming, duplication, copying and deletion. Select a disk or inclusion and drag
it in the x-y plane. Set the depth of a sphere in its inspector. The
top face is z = 0 and positive z points into the sample. All sources
share one wavelength. Each disk supplies its own incoming diffuse power.
Each detector integrates a full outward hemisphere with the Lambertian
model. Overlapping apertures may count the same escaping power.

The system view shows construction geometry. Later spheres take precedence.
Visibility switches affect the drawing only. Drag empty space to orbit,
scroll to zoom or select **Top** for placement. Double-click an object
to center it or right-click to hide it. Reset the camera with **3D**.
Use **Perspective** to change the projection. Drag the left viewport edge
to resize the inspector. Use the arrow on that edge to hide or show it. Undo and redo apply to edits.
The browser can restore unsaved settings on the next visit. Version 1
projects open with contacts at y = 0. Versions 1 and 2 retain their
Cartesian mesh. New saves use version 3.

Choosing a mesh
~~~~~~~~~~~~~~~

New simulations use a conforming tetrahedral mesh with a global target
of 0.5 mm. The default local target is 0.35 mm near both sources and
detectors. Select **Mesh** to adjust the targets or limit refinement to
one contact type. The distance (initially 0.3 mm) controls the fine
neighborhood and transition around the disk. OptiFEM uses an enclosing
ball. The actual edge lengths vary. Keep local size at or below global
size when running mesh studies.

Choose **Coarse**, **Medium** or **Fine** to update the mesh preview.
The table gives global and contact targets in millimeters. Only the
global target applies to Cartesian meshes or when refinement is off.

======  ===========  ===========  ===========
Solver  Coarse       Medium       Fine
======  ===========  ===========  ===========
P1      0.75 / 0.45  0.50 / 0.35  0.35 / 0.20
SP3     0.75 / 0.45  0.50 / 0.35  0.43 / 0.27
P3      0.90 / 0.60  0.65 / 0.45  0.50 / 0.35
======  ===========  ===========  ===========

Enter other sizes for a **Custom** mesh. Check the node count against
the solver limit, especially for complex geometries. Compare detector
readings across resolutions to check convergence. **Display grid**
controls interpolation for viewing results. Changing the mesh does
not start a solve.

The wireframe shows up to 25,000 edges from the generated mesh. Statistics
use every element. Select **Top face** to inspect all boundary triangles
under the source and detector disks. Select **3D edges** to return to the
wireframe. The mean ratio is 12 (3 V)^(2/3) divided by the sum of
the six squared edge lengths for volume V. It ranges from zero for a
degenerate element to one for a regular tetrahedron. Shape quality alone
cannot establish convergence. The Cartesian option retains its grid-line
preview and six tetrahedra per cell.

Inspecting results
~~~~~~~~~~~~~~~~~~

Choose **Fluence** under **Results** and use the selector above the scene
to switch between **Volume**, **Single isosurface**, **Isosurfaces** and
**Slices** without another solve. Slices show the three central display
grid planes. Volume and single isosurface are also available for the
adjoint and absorption sensitivity. Set the single threshold beside the
selector in the legend units, or leave it blank for the scale midpoint.

The default volume uses WebGL 2 with floating-point linear texture
filtering. **Display step** sets the maximum spacing of a separate grid
(default 0.25 mm, at most 100,000 samples and 256 per axis). Studio uses
the original tetrahedral basis functions to interpolate fluence onto
this grid. The renderer uses trilinear filtering between samples. The
default asinh scale maps each value F to asinh(100 F / max(abs(F)))
before color normalization, retaining the sign of negative values.
Linear scaling is available for all fields. Log scaling requires
strictly positive values. Cut sliders remove the low-coordinate portion
of the volume. Hover to inspect the nearest display sample on the selected
z cut. The Plotly fallback uses linear scaling. The Flux view shares the camera and depth convention of the volume.
Select **Front** to put the contact face at the top and positive depth
downward. Select a source under **Region** to restrict arrows to a band
around its y coordinate. Other sources remain active.

Arrowheads show projected flux direction. Dots indicate vectors nearly
parallel to the viewing axis. Color represents the full magnitude in W/m²
on an asinh scale. Arrow length is for legibility. Studio samples actual
element centers without averaging across interfaces, retaining stronger
arrows where projections overlap. Hover to read signed Cartesian components.
The flux CSV includes all spatially sampled vectors before display thinning.

After a solve, choose **Fluence** or **Flux** in the **Results** tab. The energy panel distinguishes injected, absorbed and escaping power.
The **Detector coupling** table in the **Results** inspector shows each
aperture's collected power in µW and its percentage of total injected power
across all active sources. These fractions can overlap for overlapping apertures.
Select a detector row to highlight it in 3D and choose it for the adjoint
and absorption sensitivity. The bar lengths compare the magnitudes of
collected powers with the strongest reading. The **Share** column uses
total injected power as its denominator.

**Raw data** exports the active field as CSV independently of the chart
or comparison on screen. Expand **Diagnostics** for sampling warnings,
mesh counts, residuals and the full report.

For fitted meshes, ordinary fluence depth profiles evaluate the original FEM field at
101 depths beneath each source center with all sources active. Cartesian
profiles use the nearest grid column. In Fluence, **Raw data** writes the original nodal coordinates in mm
and fluence in W/m². Inspect sampling warnings and the full report.

The **Studies** tab varies one or two parameters, including the solver and mesh size.
Enter up to 12 comma-separated values and select **Run study**. Switch
between coupling and collected power without repeating the solves.
The CSV contains both quantities for every detector. Results stay with
the open project until you change its model or study inputs. Separation
places D1 along +x from S1 at the same y. Other contacts remain active.
Each estimate is independent. A failed level remains unresolved. Compare
sampled areas and detector power on successively finer grids before
drawing conclusions. The study chart alone cannot certify convergence.

Detector sensitivity
~~~~~~~~~~~~~~~~~~~~

Run **Off-center absorber** and compare D1 and D2 against **Symmetric
control**. Both experiments place identical detectors 2 mm from the source.
The first adds an absorbing sphere on the D2 side. Refine the mesh to check
how much of the difference comes from discretization.

After a P1 solve, select **Adjoint** or **Absorption sensitivity** in Results and choose
a detector row in the inspector. Studio repeats the solve on demand with
adjoint support. Both views share the same detector calculation.
Try **Deep banana** with the **Front** camera for a side view.

* **Adjoint** shows the dimensionless response to a unit source at each
  node. The CSV exports the original FEM values.
* **Absorption sensitivity** shows signed fractional absorption loss density in mm⁻²
  for all active sources. Each tetrahedron contributes its negative
  detector power derivative divided by detected power and element volume.
  Multiply by volume and a small absorption increase in mm⁻¹, then sum
  to estimate fractional power loss. Positive values indicate a decrease
  in power. Normalization requires positive power.

The term “banana” describes the shape of the sensitivity map in some geometries. Studio averages
the element densities onto nodes by volume for display and interpolates
tetrahedral fields onto the display grid. The sensitivity CSV contains the original
centroids, volumes and signed densities. On a diverging scale, blue indicates
negative values and orange indicates positive values.

Seeing the effect of inclusions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In **Off-center absorber**, run the simulation and enable **Inclusion
effect** next to **Volume** in the Results toolbar. This requests a
reference solve. The inspector compares the field at each inclusion
center with and without all inclusions. Center values use trilinear
interpolation on the display grid. Change is the signed difference
divided by the magnitude of the reference, shown as a percentage.
A dash indicates an undefined percentage.

Select **I1** to open the nearest XZ grid section. The dotted outline
shows the sphere's intersection with that plane. In Fluence, the
detector table replaces the dB column with the change in collected
power. Toggle the effect off to return to the original readings.
For **Adjoint** and **Absorption sensitivity**, select D2 to
inspect the detector nearest the absorber. The sphere lies on the y = 0
plane, so mirror symmetry across that plane is expected.

The volume shows the original field minus a reference field computed
without the spheres, retaining the mesh, layer stack and contacts.
Blue indicates a decrease and orange an increase. Each banana is normalized
by its own detected power before subtraction. Hover values and the legend
follow the displayed difference. Measurements and raw field CSV exports
still describe the original simulation. The comparison is available in
the 3D volume views. Turning it off restores the original field.


Editing and inspecting experiments
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Select an object to expose its axis handles. Drag **R** to change its
radius. A sphere also has a depth handle. The distance labels show
center-to-center separation in mm. In **Arrange & align**, select object
IDs or Shift-click objects of the same kind. Mirror the selection or
space three or more centers evenly along an axis. Snap to the global mesh
spacing or to axes and contact coordinates. In **Detectors**, **Create
array** replaces the selected aperture with a centered circular or
rectangular array. Inspect positions and overlaps before solving.

Click a face or edge of the orientation cube to align the camera. In a
volume result, drag the upper or lower half of the vertical color scale to
narrow the range. Double-click to reset. Signed differences use a symmetric
scale with zero centered. The palette menu uses five color stops per ramp.
**Single isosurface** shows the first crossing of a threshold along each viewing
ray, in the legend units. Use **Scale** and **Palette** in the upper-right
plot toolbar to adjust the colors. The X, Y and Z sliders below the
volume position the clipping planes. The mesh overlay uses the preview edges.

In **Flux**, **Streamlines** estimates directions by inverse-distance
weighting nearby sampled vectors and stepping along their normalized
direction. This display can blend directions at material interfaces and
miss fine structure. The original flux arrows and CSV retain sampled
element values.

The status bar shows mesh counts and, after solving, the solve time,
available linear residual, absolute energy imbalance relative to input
and warning count. Select it for the report. Timing covers the simulation
run only. The **Python** button opens a downloadable script that rebuilds
the active physical setup and runs it using the MomentRT API. The script
requires MomentRT in the target environment.

Profiles and comparisons
~~~~~~~~~~~~~~~~~~~~~~~~

Drag the divider above the lower charts to resize them, or collapse the
panel with its arrow. Detector coupling in dB is ten times the base-10
logarithm of collected power divided by total injected power. Select a
detector in the volume, coupling table or chart to highlight it.
**Separation** plots the response of the active detectors against their
distance from one selected source. All sources still contribute.

Choose **Matrix** to see individual source contributions. For multiple
sources, select **Run matrix** to solve once per emitting disk while
retaining all contacts for refinement. Each cell reports collected µW
or the percentage of that row's injected power. Select a cell to highlight
its detector. **Matrix CSV** includes both units.

**Section** displays an XY, XZ or YZ plane sampled on the display grid.
Its 3D outline and hover marker track the chosen plane in volume mode.
The bottom panel groups power and detector measurements on the left
and field profiles on the right. **Energy** shows absolute power and
the absorbed and escaping shares of injected power. Drag the divider to
resize a chart. Each tab remembers its height within the open project.
The arrow collapses the panel. **Expand** gives it the whole viewport. In **Line**,
choose **Draw line** and pick two positions on the Z cut. The depth
can change between clicks. Escape cancels the selection. Hover over the
graph to locate a sample in 3D. **Normalize** divides each curve by its
peak magnitude. The log axis requires positive values. Charts support
PNG and SVG export.

**Line** samples between arbitrary endpoints in mm. **Radial** averages
64 equally spaced angles at each radius around a center at fixed depth.
These profiles and the depth profiles of the adjoint, sensitivity and
difference fields use trilinear interpolation on the display grid.
Flux profiles use the corresponding fluence.

To compare solvers, inclusions or mesh resolutions, open a copy, change
the desired parameters and solve both projects. In a volume view, choose a
reference under **Compare** below the cut sliders. Sample dimensions must match. **Split**
links the cameras and uses shared color limits. **Difference** subtracts
the reference interpolated onto the active display grid. **Relative**
divides this difference by the reference and multiplies by 100. It requires
nonzero reference values. Sensitivity comparisons use the same detector
ID in each project. Check that the selected contacts correspond. CSV
exports of fields retain the original data. Use **Inclusion effect**
for a reference computed on the same fitted mesh.

Study maps and archives
~~~~~~~~~~~~~~~~~~~~~~~

Choose **List**, **Linear** or **Log** spacing. For generated values,
enter start, end and count separated by commas. Logarithmic endpoints
must be positive. **Also vary** adds a second axis, with up to 12 values
per axis. **Map** selects the detector shown. Pause and stop take effect
after the active solve. For a convergence study, refine the global size,
check the contact sizes, and compare successive detector powers and
diagnostics. Single-axis mesh sweeps show the percentage change in each
detector power relative to the preceding row. The chart cannot establish convergence on its own.

**Save study** downloads the project, study configuration, completed
readings and reports. **Open study** restores them in a new tab.
**View 3D** reruns a selected parameter combination in a separate project.
Study archives omit the large field arrays. Use **Play** to step through
the chart and table without recomputing. Available parameters include
inclusion size, depth and coefficients, background coefficients and disk
radii. When several objects of a kind exist, choose the target in the
study inspector. The separation sweep uses S1 and D1.

Geometry in Results
~~~~~~~~~~~~~~~~~~~

Open **Scene** in the viewport toolbar to show or hide layers, inclusions,
sources, detectors and the mesh overlay. **All geometry** toggles the
whole list. **Opacity** starts at 30% for each result and adjusts the
visible geometry, including mesh edges. Labels stay readable as you
lower the opacity. Layers appear as outlines so the field stays visible.
Choose **Front** to see the layer depths.
The overlays show the original design, including geometry outside the
field cuts. They do not mask the solved field or change detector readings.
Visibility choices carry across results for the same solve. Split views
have separate controls for the active and reference projects.
