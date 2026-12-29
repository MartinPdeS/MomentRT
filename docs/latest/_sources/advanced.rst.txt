From a detector signal to an absorption map
============================================

Start with the :doc:`four-site experiment <gallery/inverse_problems/hidden_absorber>`.
It uses four illuminations and four detectors to locate a buried perturbation.
The same small model can answer three different questions. Is the measured
power numerically stable? Which tissue contributes to it? Which changes can
the chosen channels distinguish?

For the mathematics behind the examples, see
:doc:`theory/detector_math`, :doc:`theory/inference` and
:doc:`theory/transport_extensions`.

Check the detector first
------------------------

The following example uses millimetres for geometry, watts for power and a
diffuse contact source. Both contacts must intersect quadrature samples on
the initial mesh. Use the same refractive index throughout this example.

.. code-block:: python

    import numpy as np
    import MomentRT as rt

    u = rt.ureg
    sample = rt.StructuredMedium(origin=(-3, -3, 0) * u.mm, size=(6, 6, 3) * u.mm)
    sample.add_background(material=rt.Material(
        absorption=0.04 / u.mm, reduced_scattering=1 / u.mm,
        refractive_index=1.4, phase_function=rt.Isotropic(),
    ))
    source = rt.SurfaceSource.on_face(
        sample=sample, face="z_min", coordinates=(-1, 0) * u.mm,
        radius=0.6 * u.mm, wavelength=850 * u.nm, optical_power=1 * u.mW,
    )
    probe = rt.SurfaceDetector.full_hemisphere_on_face(
        sample=sample, face="z_min", coordinates=(1, 0) * u.mm, radius=0.6 * u.mm,
    )
    faces = rt.Boundaries.uniform(condition=rt.RobinBoundary(effective_reflectance=0))
    mesh = rt.CartesianMesh.from_sample(sample=sample, shape=(17, 17, 9))
    simulation = rt.Simulation(
        medium=sample, source=source, mesh=mesh, detectors={"probe": probe},
        solver=rt.P1(boundaries=faces, retain_adjoint=True),
    )
    result = simulation.run()
    print(result.detector_power["probe"].to("uW"))
    scan = simulation.run_adaptive(
        detector="probe", max_iterations=4, tolerance=0.005, retain_meshes=True,
    )
    print(scan.cells, scan.powers.to("uW"), scan.converged)
    refinement = scan.plot(show=False)

With this short four-solve budget the example reports ``False``. The
last two powers still differ by about 5%. Extend the scan and check the
sampled areas before quoting a detector value.

The scan marks cells using the product of forward and adjoint residual
indicators. Facet averages guide marking. Every solve samples the disks
again. Two successive changes must meet the relative tolerance and the
sampled source and detector areas must meet the area tolerance. Check
``scan.converged`` before using ``scan.result``. A stable sequence can
still miss an unresolved inclusion. Compare with uniform refinement and
inspect the geometry independently. Retaining meshes costs extra memory.

For larger models, compare P1's default LU with ``linear_solver="ldlt"``,
``"cg"`` or ``"matrix_free"``. The ``"auto"`` setting selects CG.
Assembled CG accepts Jacobi, incomplete Cholesky and AMG using
``preconditioner="jacobi"``, ``"incomplete_cholesky"`` or ``"amg"``.
Matrix-free CG is unpreconditioned. ``workers`` sets the planned assembly
worker limit. Retaining adjoints across wavelengths may keep many factors
alive. Run ``python tools/benchmark_transport.py`` from the repository to
compare power, relative residual and median time over three solves. The
separate traced allocation peak excludes untracked native solver memory.

Read a sensitivity map
----------------------

Use the original Cartesian result for gridded views. Positive density
represents a local loss of detected power as the coefficient increases.
Positive and negative contributions can cancel in a depth integral.

.. code-block:: python

    study = result.sensitivities()
    overlap, volumes = study.spatial_metrics(parameter="absorption")
    depths, cumulative = study.depth_profile(parameter="reduced_scattering", cumulative=True)
    print(volumes.to("mm**3"), depths.to("mm"), cumulative.to("mm"))
    shells = study.plot_overlap(level=0.01 / u.mm**2, show=False)
    cuts = rt.plotting.plot_planes(
        fields={"Fluence": result.fluence}, normal=(1, 0, 1),
        positions=np.array([-0.5, 0, 0.5]) * u.mm, show=False,
    )
    clipped = rt.plotting.plot_clip(
        field=result.fluence, lower=(-3, -3, 0) * u.mm, upper=(1, 3, 2) * u.mm, show=False,
    )

Add more named detectors to compare signed, volume-weighted cosine
overlaps. The effective volume is the squared integral of absolute density
divided by the integral of density squared. It describes spatial spread.
The cumulative profile integrates from the low-z face. Multiply the
profile by a small, uniform coefficient increment in inverse length to
predict fractional loss over that depth range.

Plane offsets are measured from the mesh center. Clip corners are absolute
and snap inward to grid nodes. ``plot_sequence`` accepts a mapping of time
or wavelength labels to real Cartesian fields and keeps a fixed color
scale. ``plot_layers`` separates planar layers for display. Flux lines from
``plot_streamlines`` approximate the local current direction. They cannot
track individual photons. Use ``result.export_vtk(path="sample.vtk")``
for a ParaView mesh with SI coordinates, nodal fluence and cell flux.

Choose measurements and recover a change
-----------------------------------------

Compare candidate wavelengths, separations or apertures using predicted
changes in watts. Each column represents one specified parameter step.
Here the first two channels respond proportionally to both parameters.
The third helps separate the target from its nuisance parameter.

.. code-block:: python

    design = rt.SensorOptimization(
        names=["short", "middle", "long"],
        jacobian=np.array([[1., 1.], [2., 2.], [1., 0.]]) * u.pW,
        noise=np.ones(3) * u.pW,
    )
    print(design.optimize(count=2, target=0))
    print(design.rank, design.singular_values)

The target score is the signal-to-noise ratio after projecting away
nuisance columns. Omit ``target`` to maximize the log determinant of the
Fisher information. The search enumerates up to one million subsets.
``SensorOptimization.from_studies`` accepts a mapping of study names to
perfused-dermis sensitivity studies. Specify the region, positive absolute
fraction increments and independent RMS noise in study and detector order.

For inversion, group tetrahedra with integer labels and use -1 for fixed
cells. Supply measured powers and positive RMS errors in that same order.
``Reconstruction.solve`` supports Tikhonov regularization, nonnegative
increments, and smoothed graph total variation on neighboring groups.
For nonlinear Gauss–Newton or Levenberg–Marquardt fits, pass ``model``
returning powers in W and the refreshed derivative in W m. Without this
callback the Jacobian stays fixed. Check the unregularized rank, objective
history, convergence and residuals. Unknown depth, calibration drift and
correlated noise can all change identifiability.

Change the transport assumptions
--------------------------------

**Modulated illumination.** The complex amplitudes use the real part of
exp(+iωt). Wrapped phase is in radians and undefined at zero signal.
Both the fluence and current equations retain their time derivatives.
The energy speed is spatially uniform.

.. code-block:: python

    simulation.solver = rt.FrequencyDomainP1(
        boundaries=faces, modulation_frequency=100 * u.MHz, energy_speed=2e8 * u.m / u.s,
    )
    harmonic = simulation.run()
    print(harmonic.amplitude["probe"], harmonic.phase["probe"], harmonic.balance)
    print(harmonic.absorption_derivative["probe"].sum())

The final sum differentiates complex power with respect to a uniform
absorption increment at fixed reduced scattering. Check the zero-frequency
limit against steady P1.

**Angular resolution.** Try ``rt.SPN(order=5, boundaries=faces)`` or
``rt.PN(order=5, boundaries=faces, linear_solver="gmres")`` on a small
grid first. Both require positive odd order and a uniform index. Full PN
requires matched Robin faces. SPN also permits reflecting walls. Dense
coupling between harmonic blocks makes high full orders expensive.
Refine space and angular order separately. For a nearly scattering-free
slab of optical thickness one, the hemispherical transmission integral is
about 0.219384. With 65 depth nodes, SP5 gives 0.219202 and SP7 gives
0.219907. Higher order alone gives no guarantee of smaller error.

**Interfaces.** ``rt.InterfaceStack(indices=[1.4, 1.33, 1.46])`` models
lossless parallel dielectric interfaces. ``diffuse_fraction(numerical_aperture=0.22)``
includes transmission and angular acceptance. Avoid applying the same
acceptance twice. ``boundary()`` uses all exit angles. The model omits
coherent interference, lateral displacement and absorption in the gap.
For internal index jumps, use experimental ``rt.InterfaceP1(boundaries=faces)``
on an interface-aligned mesh. Use ``result.diagnostics["element_fluence"]``
for the four one-sided vertex values per tetrahedron. The nodal display
and VTK export average the traces. A planar transfer test checks the
partial-current equations. Its scope excludes general refracting geometries.

**Tissue spectra.** ``rt.SpectralTissue`` combines water and hemoglobin
absorption with scattering fits from
`Jacques (2013), Table 1 <https://omlc.org/news/dec14/Jacques_PMB2013/Jacques_PMB2013.pdf>`_.
Supply extra absorption spectra already weighted by concentration on the
same 400–1000 nm grid and record each source in ``provenance``. A tissue
name selects a scattering fit. The user supplies composition, index and
anisotropy. Whole blood needs a custom scattering fit.

Spatial order, solver diagnostics and transfer
----------------------------------------------

Use **PN** or **SPN** with spatial_order=2 and linear_solver="schwarz"
for quadratic tetrahedra and two-level Schwarz CG. Pass progress=print
for residuals. The matched-index restriction remains. Detector integration
uses the enriched trace. The fluence values retain the corner grid.
Call **sample_points** on tetrahedral fields to evaluate the full basis.
Higher polynomial order cannot resolve a missed disk.

For CG P1 pass initial=previous.fluence. For Schwarz PN pass initial=previous.
Transfer uses previous vertex fields and linear interpolation for new edges.
PN sweeps reuse a factorization for consecutive identical coefficients.
Changed coefficients rebuild it. Use refine_interfaces=True for adaptive
scans. InterfaceP1 marks index interfaces automatically. Moment and split-trace
indicators weight spatial variation by detector distance. Only ordinary P1
uses an adjoint residual indicator.

For TransientP1 use time_rtol=0.001 to compare a full interval with two
half steps in the combined RMS fluence and current norm. Accepted half
steps appear in result.times. At the maximum subdivision depth an
unresolved trial raises an error. **save_fields** writes compressed SI
arrays one frame at a time for time or wavelength scans. Open NPZ files
with numpy.load and allow_pickle=False.

**photothermal** accepts a simulation, conductivity in W/(m K), ambient
temperature in K and convection in W/(m² K). All absorbed power becomes
heat. The thermal solve uses cell averages and convection on every exterior
face. Negative cell heating is rejected. For sensor selection use
**SensorOptimization.from_probe** with regional absorption increments
and RMS power noise, then **optimize** with a unit-bearing minimum_gap
between receiver rims. **Reconstruction.solve** accepts an initial vector
of grouped absorption changes in inverse metres.
