"""Small independent checks for optical transport extensions."""

from __future__ import annotations
import numpy as np
import OptiFEM
import pytest
import MomentRT as rt

u = rt.ureg


@pytest.fixture
def slab() -> rt.Simulation:
    """Return a homogeneous slab with a displaced top detector."""
    medium = rt.StructuredMedium(origin=(-2, -2, 0) * u.mm, size=(4, 4, 2) * u.mm)
    medium.add_background(material=rt.Material(absorption=0.1 / u.mm, reduced_scattering=1 / u.mm, refractive_index=1.4, phase_function=rt.Isotropic()))
    source = rt.SurfaceSource.on_face(sample=medium, face="z_min", coordinates=(-0.8, 0) * u.mm, radius=0.65 * u.mm, wavelength=850 * u.nm, optical_power=1 * u.mW)
    detector = rt.SurfaceDetector.full_hemisphere_on_face(sample=medium, face="z_min", coordinates=(0.8, 0) * u.mm, radius=0.65 * u.mm)
    return rt.Simulation(medium=medium, source=source, detectors={"probe": detector}, mesh=rt.CartesianMesh.from_sample(sample=medium, shape=(7, 7, 5)), solver=rt.P1(boundaries=rt.Boundaries.uniform(condition=rt.RobinBoundary(effective_reflectance=0)), retain_adjoint=True))


@pytest.mark.parametrize(("method", "preconditioner"), [("ldlt", "auto"), ("cg", "jacobi"), ("auto", "amg"), ("matrix_free", "none")])
def test_prepared_solver(slab, method, preconditioner):
    baseline = slab.run()
    slab.solver = rt.P1(boundaries=slab.solver.boundaries, linear_solver=method, preconditioner=preconditioner, workers=2, retain_adjoint=True)
    result = slab.run()
    np.testing.assert_allclose(result.fluence.values.magnitude, baseline.fluence.values.magnitude, rtol=1e-8)
    np.testing.assert_allclose(result.sensitivity(detector="probe").absorption.magnitude, baseline.sensitivity(detector="probe").absorption.magnitude, rtol=1e-7, atol=1e-19)


@pytest.mark.parametrize("backend", getattr(OptiFEM, "available_backends", lambda: ())())
def test_device_detector(slab, backend):
    """Match mixed-precision fluence, detector power and adjoint against direct LU."""
    reference = slab.run()
    slab.solver = rt.P1(boundaries=slab.solver.boundaries, backend=backend, precision="mixed", retain_adjoint=True)
    result = slab.run()
    assert result.diagnostics["backend"] == backend
    assert result.linear_relative_residual <= 1e-12
    np.testing.assert_allclose(result.detector_power["probe"].magnitude, reference.detector_power["probe"].magnitude, rtol=1e-9)
    np.testing.assert_allclose(result.fluence.values.magnitude, reference.fluence.values.magnitude, rtol=1e-8)
    np.testing.assert_allclose(result.sensitivity(detector="probe").absorption.magnitude, reference.sensitivity(detector="probe").absorption.magnitude, rtol=1e-7, atol=1e-19)


def test_detector_adaptation(slab):
    scan = slab.run_adaptive(detector="probe", max_iterations=3, tolerance=1e-8, retain_meshes=True)
    assert len(scan.plot(show=False).layout.sliders[0].steps) == 3
    assert np.all(np.diff(scan.cells) > 0)
    assert not scan.converged and scan.powers.check("W")
    assert slab.mesh.shape == (7, 7, 5)
    assert scan.powers[0] == slab.run().detector_power["probe"]


@pytest.mark.parametrize("parameter", ["absorption", "reduced_scattering"])
def test_spatial_metrics(slab, parameter):
    slab.detectors["copy"] = slab.detectors["probe"]
    study = slab.run().sensitivities()
    overlap, volume = study.spatial_metrics(parameter=parameter)
    np.testing.assert_allclose(overlap, 1)
    assert np.all(volume.to("mm**3").magnitude <= 32)
    depths, loss = study.depth_profile(parameter=parameter, cumulative=True)
    np.testing.assert_allclose(loss.magnitude[:, -1], study.region_sensitivities(parameter=parameter).magnitude.sum(axis=1))
    assert depths[-1].to("mm").magnitude == pytest.approx(2)
    assert len(study.plot_overlap(parameter=parameter, level=0.01 / u.mm**2, show=False).data) >= 2


def test_frequency_dc_and_derivative(slab):
    baseline = slab.run()
    for frequency in (0, 100):
        slab.solver = rt.FrequencyDomainP1(boundaries=slab.solver.boundaries, modulation_frequency=frequency * u.MHz, energy_speed=2e8 * u.m / u.s)
        result = slab.run()
        assert abs(result.balance.to("W").magnitude) < 1e-15
        if not frequency:
            np.testing.assert_allclose(result.detector_power["probe"].magnitude, baseline.detector_power["probe"].to("W").magnitude)
        else:
            assert result.phase["probe"].magnitude < 0
        reference = slab.medium.background.absorption
        powers = []
        for sign in (-1, 1):
            slab.medium.background.absorption = reference + sign * 0.001 / u.m
            powers.append(slab.run().detector_power["probe"].magnitude)
        slab.medium.background.absorption = reference
        np.testing.assert_allclose(result.absorption_derivative["probe"].sum().magnitude, (powers[1] - powers[0]) / 0.002, rtol=1e-6)


@pytest.mark.parametrize("family,reference", [(rt.PN, rt.P3), (rt.SPN, rt.SP3)])
def test_angular_hierarchy(slab, family, reference):
    boundaries = slab.solver.boundaries
    slab.solver = reference(boundaries=boundaries)
    expected = slab.run()
    slab.solver = family(boundaries=boundaries, order=3, linear_solver="gmres")
    result = slab.run()
    np.testing.assert_allclose(result.fluence.values.magnitude, expected.fluence.values.magnitude, atol=1e-6)
    np.testing.assert_allclose(result.flux.values.magnitude, expected.flux.values.magnitude, atol=1e-6)
    np.testing.assert_allclose(result.detector_power["probe"].magnitude, expected.detector_power["probe"].magnitude, rtol=1e-7)
    slab.solver = rt.P1(boundaries=boundaries)
    steady = slab.run()
    slab.solver = family(boundaries=boundaries, order=1)
    np.testing.assert_allclose(slab.run().fluence.values.magnitude, steady.fluence.values.magnitude, atol=1e-9)
    for order in (5, 7):
        model = family(boundaries=boundaries, order=order)
        result = model.solve(medium=slab.medium, source=rt.UniformSurfaceSource(face="z_min", optical_power=1 * u.mW, wavelength=850 * u.nm), mesh=rt.CartesianMesh.from_sample(sample=slab.medium, shape=(3, 3, 3)))
        assert abs(result.energy_balance["residual_power"].to("W").magnitude) < 1e-14


def test_interface_stack_and_split_traces(slab):
    stack = rt.InterfaceStack(indices=[1, 1.5])
    reverse = rt.InterfaceStack(indices=[1.5, 1])
    assert stack.transmission(cosine=1) == pytest.approx(0.96)
    assert reverse.transmission(cosine=0.1) == 0
    assert stack.diffuse_fraction() == pytest.approx(1.5**2 * reverse.diffuse_fraction())
    assert rt.InterfaceStack(indices=[1, 1]).diffuse_fraction(numerical_aperture=0.3) == pytest.approx(0.09)
    expected = slab.run()
    slab.solver = rt.InterfaceP1(boundaries=slab.solver.boundaries)
    np.testing.assert_allclose(slab.run().fluence.values.magnitude, expected.fluence.values.magnitude, atol=1e-9)
    slab.medium.add_layer(name="top", thickness=1 * u.mm, material=rt.Material(absorption=0.1 / u.mm, reduced_scattering=1 / u.mm, refractive_index=1.2, phase_function=rt.Isotropic()))
    result = slab.run()
    assert result.diagnostics["interface_faces"] == 72
    assert abs(result.energy_balance["residual_power"].to("W").magnitude) < 1e-14


def test_spectral_mixture():
    options = dict(tissue="muscle", wavelengths=np.array([500, 850]) * u.nm, water_fraction=0.6, blood_fraction=0.02, oxygen_saturation=0.8, hemoglobin_concentration=150 * u.g / u.L, refractive_index=1.4, anisotropy=0.9)
    material = rt.SpectralTissue(**options, contributions={"myoglobin": np.array([0.01, 0.02]) / u.mm}, provenance={"myoglobin": "synthetic"})
    assert material.reduced_scattering[0].to("1/mm").magnitude == pytest.approx(1.3)
    assert material.at(wavelength=850 * u.nm).absorption.to("1/mm").magnitude > 0.02
    with pytest.raises(ValueError):
        rt.SpectralTissue(**options, contributions={"myoglobin": np.array([0.01, 0.02]) / u.mm}, provenance={})


def test_design_nuisance_rejection():
    study = rt.SensorOptimization(names=["a", "b", "c"], jacobian=np.array([[1.0, 1.0], [2.0, 2.0], [1.0, 0.0]]) * u.pW, noise=np.ones(3) * u.pW)
    assert study.rank == 2
    assert study.optimize(count=2)[0] == ("b", "c")
    assert study.optimize(count=2, target=0)[1] == pytest.approx(1)
    with pytest.raises(ValueError):
        study.optimize(count=1)


def test_reconstruct_against_forward(slab):
    study = slab.run().sensitivities()
    slab.medium.background.absorption += 0.01 / u.m
    measured = slab.run().detector_power["probe"]
    problem = rt.Reconstruction(studies=[study], labels=np.zeros_like(study.labels), measurements=np.array([measured.to("W").magnitude]) * u.W, noise=np.ones(1) * u.pW, scale=1 / u.m)
    result = problem.solve(strength=0, positive=True)
    assert result.change.magnitude[0] == pytest.approx(0.01, rel=1e-3)
    assert result.rank == 1 and result.converged
    assert result.objectives[-1] < result.objectives[0]


@pytest.mark.parametrize("method", ["lm", "gauss_newton"])
def test_nonlinear_recovery(slab, method):
    study = slab.run().sensitivities()
    problem = rt.Reconstruction(studies=[study], labels=(study.sensitivities["probe"].positions.magnitude[:, 2] > 0.001).astype(int), measurements=np.array([4.0]) * u.W, noise=np.ones(1) * u.W, scale=1 / u.m)

    def forward(change):
        shifted = 1 + change.magnitude.sum()
        return np.array([shifted**2]) * u.W, np.full((1, 2), 2 * shifted) * u.W * u.m

    result = problem.solve(strength=0, positive=True, model=forward, method=method, edges=[[0, 1]], tv_strength=0.001)
    assert result.rank == 1
    np.testing.assert_allclose(result.change.magnitude, 0.5, atol=1e-6)


def test_field_views_and_vtk(slab, tmp_path):
    result = slab.run()
    fields = {"first": result.fluence, "second": result.fluence}
    clipped = rt.plotting.plot_clip(field=result.fluence, lower=(-2, -2, 0) * u.mm, upper=(0, 2, 1) * u.mm, show=False)
    assert len(clipped.data) == 6
    np.testing.assert_allclose(clipped.data[1].surfacecolor, result.fluence.values.magnitude[3, :, :3])
    view = rt.plotting.plot_planes(fields=fields, normal=[0, 0, 1], positions=np.array([0, 0.5]) * u.mm, resolution=7, show=False)
    np.testing.assert_allclose(view.data[0].z, result.fluence.values.magnitude[:, :, 2].T, atol=1e-10)
    assert len(rt.plotting.plot_sequence(fields=fields, show=False).data) == 2
    lines = rt.plotting.plot_streamlines(result=result, seeds=np.array([[-0.8, 0, 0.1]]) * u.mm, show=False)
    assert len(lines.data[0].x) > 1
    path = result.export_vtk(path=tmp_path / "field.vtk")
    assert "CELL_DATA 864" in path.read_text()
    slab.medium.add_layer(name="top", material=slab.medium.background, thickness=0.5 * u.mm)
    assert len(rt.plotting.plot_layers(medium=slab.medium, gap=0.2 * u.mm, show=False).data) == 2


def test_small_power_change_converges(slab):
    study = slab.run().sensitivities()
    reading = study.sensitivities["probe"].collected_power
    problem = rt.Reconstruction(studies=[study], labels=np.zeros_like(study.labels), measurements=np.array([reading.to("W").magnitude - 1e-9]) * u.W, noise=np.array([1.0]) * u.pW, scale=2 / u.m)
    result = problem.solve(strength=1, positive=True)
    assert result.converged and result.change.magnitude[0] > 0
    assert result.objectives[-1] < 1


def test_disk_reciprocity(slab):
    responses = []
    for a, b in [(-0.8, 1.0), (1.0, -0.8)]:
        slab.source = rt.SurfaceSource.on_face(sample=slab.medium, face="z_min", coordinates=(a, 0) * u.mm, radius=0.65 * u.mm, wavelength=850 * u.nm, optical_power=1 * u.mW)
        slab.detectors["probe"] = rt.SurfaceDetector.full_hemisphere_on_face(sample=slab.medium, face="z_min", coordinates=(b, 0) * u.mm, radius=0.65 * u.mm)
        result = slab.run()
        responses.append((result.detector_power["probe"] / result.detectors["probe"].sampled_area).to("W/m**2").magnitude)
    np.testing.assert_allclose(*responses, rtol=1e-11)


@pytest.mark.parametrize("solver", [rt.P1, rt.SP3, rt.P3])
def test_launch_cone(*, slab: rt.Simulation, solver: type) -> None:
    """Check flux normalization, angular response and linearity for mixed cones.

    Parameters
    ----------
    slab : Simulation
        Homogeneous Cartesian test problem.
    solver : type
        Angular closure to test.
    """
    slab.solver = solver(boundaries=slab.solver.boundaries)
    diffuse = slab.run().fluence.values.magnitude
    options = dict(sample=slab.medium, face="z_min", coordinates=(-0.8, 0) * u.mm, core_diameter=1.3 * u.mm, wavelength=850 * u.nm, launched_power=2 * u.mW, coupling_efficiency=0.5, coupling_index=1.4)
    slab.source = rt.SurfaceSource.fiber_on_face(**options, numerical_aperture=1.4)
    np.testing.assert_allclose(slab.run().fluence.values.magnitude, diffuse, atol=1e-10)
    narrow = rt.SurfaceSource.fiber_on_face(**options, numerical_aperture=0.22, name="Narrow")
    assert narrow.name == "Narrow"
    slab.source = narrow
    result = slab.run()
    assert result.energy_balance["incoming_power"].to("mW").magnitude == pytest.approx(1)
    assert abs(result.energy_balance["residual_power"].to("W").magnitude) < 1e-12
    field = result.fluence.values.magnitude
    assert np.allclose(field, diffuse) == (solver is rt.P1)
    if solver is rt.SP3:
        slab.solver = rt.SPN(order=3, boundaries=slab.solver.boundaries)
        np.testing.assert_allclose(slab.run().fluence.values.magnitude, field, atol=1e-9)
        slab.solver = solver(boundaries=slab.solver.boundaries)
    second = rt.SurfaceSource.fiber_on_face(**{**options, "coordinates": (-0.8, 1) * u.mm}, numerical_aperture=1.1, name="Wide")
    assert second.name == "Wide"
    slab.source = second
    other = slab.run().fluence.values.magnitude
    slab.source = rt.SurfaceSourceGroup(sources=[narrow, second])
    np.testing.assert_allclose(slab.run().fluence.values.magnitude, field + other, atol=1e-9)


def test_launch_constraints(*, slab: rt.Simulation) -> None:
    """Reject incomplete and impossible cones.

    Parameters
    ----------
    slab : Simulation
        Sample supporting a 1 mm fiber.
    """
    for options in ({"numerical_aperture": 0.3}, {"coupling_index": 1.4}, {"numerical_aperture": 1.5, "coupling_index": 1.4}, {"numerical_aperture": 0, "coupling_index": 1.4}):
        with pytest.raises(ValueError):
            rt.SurfaceSource.fiber_on_face(sample=slab.medium, face="z_min", coordinates=(0, 0) * u.mm, core_diameter=1 * u.mm, wavelength=850 * u.nm, launched_power=1 * u.mW, coupling_efficiency=1, **options)


@pytest.mark.parametrize("model", [rt.P1, rt.SP3, rt.P3])
def test_fiber_hemisphere(slab, model):
    """Check flux normalization and off-axis collection at an isolated receiver."""
    slab.solver = model(boundaries=slab.solver.boundaries)
    settings = dict(sample=slab.medium, face="z_min", coordinates=(0.8, 0) * u.mm, core_diameter=1.3 * u.mm, coupling_index=1.4)
    slab.detectors["full"] = rt.SurfaceDetector.fiber_on_face(**settings, numerical_aperture=1.4)
    for sign in (-1, 1):
        slab.detectors[str(sign)] = rt.SurfaceDetector.fiber_on_face(**settings, numerical_aperture=0.5, collection_axis=(0.25 * sign, 0, -1))
    readings = slab.run().detector_power
    assert readings["full"].magnitude == pytest.approx(readings["probe"].magnitude, rel=1e-10)
    if model is rt.P3:
        assert not np.isclose(readings["1"].magnitude, readings["-1"].magnitude, atol=0)
    else:
        np.testing.assert_allclose(readings["1"].magnitude, readings["-1"].magnitude, rtol=1e-10)


def test_fiber_interface_and_profiles(slab):
    """Recover normal Fresnel transmission and verify profile normalization."""
    settings = dict(sample=slab.medium, face="z_min", core_diameter=1.3 * u.mm, coupling_index=1.4)
    launch = dict(**settings, coordinates=(-0.8, 0) * u.mm, wavelength=850 * u.nm, launched_power=1 * u.mW, coupling_efficiency=1)
    transmission = 1 - ((1.4 - 1.6) / 3) ** 2
    slab.source = rt.SurfaceSource.fiber_on_face(**launch, core_index=1.6, numerical_aperture=0.01)
    detector = rt.SurfaceDetector.fiber_on_face(**settings, coordinates=(0.8, 0) * u.mm, core_index=1.6, numerical_aperture=0.01)
    assert detector.angular_fraction == pytest.approx(transmission * (0.01 / 1.4) ** 2, rel=1e-9)
    assert slab.run().energy_balance["incoming_power"].to("mW").magnitude == pytest.approx(transmission, rel=1e-9)
    slab.solver = rt.P3(boundaries=slab.solver.boundaries)
    powers = []
    for profile in ({}, dict(gaussian_width=5 * u.degree), dict(angular_profile=[0, 0.5, 1])):
        slab.source = rt.SurfaceSource.fiber_on_face(**launch, numerical_aperture=1, launch_axis=(0.25, 0, 1), **profile)
        result = slab.run()
        assert result.energy_balance["incoming_power"].to("mW").magnitude == pytest.approx(1)
        powers.append(result.detector_power["probe"].to("uW").magnitude)
    assert len(set(np.round(powers, 6))) == 3
    for invalid in (dict(angular_profile=[0, 0]), dict(launch_axis=(0, 0, -1)), dict(gaussian_width=0 * u.degree)):
        with pytest.raises(ValueError):
            rt.SurfaceSource.fiber_on_face(**launch, numerical_aperture=1, **invalid)


@pytest.mark.parametrize("model", [rt.SP3, rt.P3])
def test_shared_moment_system(slab, model):
    """Compare independent and shared solves with distinct angular loads."""
    slab.solver = model(boundaries=slab.solver.boundaries)
    sources = {
        "disk": slab.source,
        "fiber": rt.SurfaceSource.fiber_on_face(sample=slab.medium, face="z_min", coordinates=(-1, 0) * u.mm, core_diameter=1.2 * u.mm, numerical_aperture=0.5, coupling_index=1.4, launch_axis=(0.2, 0, 1), wavelength=850 * u.nm, launched_power=2 * u.mW, coupling_efficiency=0.75),
    }
    results = slab.run_sources(sources=sources)
    for name, source in sources.items():
        slab.source = source
        reference = slab.run()
        np.testing.assert_allclose(results[name].fluence.values.magnitude, reference.fluence.values.magnitude, rtol=1e-10, atol=1e-12)
        np.testing.assert_allclose(results[name].detector_power["probe"].magnitude, reference.detector_power["probe"].magnitude, rtol=1e-10)


def test_adaptive_channels_and_preallocation(slab, monkeypatch):
    """Require one trace per channel and reject a full mesh before refinement."""
    slab.detectors["other"] = rt.SurfaceDetector.full_hemisphere_on_face(sample=slab.medium, face="z_min", coordinates=(1, 0.6) * u.mm, radius=0.6 * u.mm)
    slab.source = rt.SurfaceSourceGroup(sources=[slab.source, rt.SurfaceSource.on_face(sample=slab.medium, face="z_min", coordinates=(-1, 0.6) * u.mm, radius=0.5 * u.mm, wavelength=850 * u.nm, optical_power=0.05 * u.mW)])
    scan = slab.run_adaptive(detector="probe", per_source=True, all_detectors=True, max_iterations=3)
    assert len(scan.channel_powers) == 6
    for name in slab.detectors:
        np.testing.assert_allclose(scan.channel_powers["Total / " + name], np.array(scan.channel_powers["S1 / " + name]) + scan.channel_powers["S2 / " + name], rtol=1e-10)
    values = np.asarray(list(scan.channel_powers.values()))
    assert scan.estimated_error == pytest.approx(np.max(np.abs(np.diff(values)) / values[:, 1:]))
    monkeypatch.setattr(OptiFEM.FunctionSpace, "refine", lambda self, *, marked: pytest.fail("Allocated a mesh beyond budget"))
    scan = slab.run_adaptive(detector="probe", max_nodes=int(np.prod(slab.mesh.shape)))
    assert scan.budget_reached and len(scan.cells) == 1 and scan.estimated_error is None


@pytest.mark.parametrize("backend", getattr(OptiFEM, "available_backends", lambda: ())())
def test_device_source_batch(slab, backend):
    """Match mixed-precision independent columns and their sum against direct CPU."""
    sources = {"left": slab.source, "lower": rt.SurfaceSource.on_face(sample=slab.medium, face="z_min", coordinates=(-1, -0.75) * u.mm, radius=0.55 * u.mm, wavelength=850 * u.nm, optical_power=0.7 * u.mW)}
    direct = slab.run_sources(sources=sources)
    slab.solver = rt.P1(boundaries=slab.solver.boundaries, backend=backend, precision="mixed", linear_solver="cg")
    results = slab.run_sources(sources=sources, batch_size=2)
    for name in sources:
        assert results[name].diagnostics["backend"] == backend
        np.testing.assert_allclose(results[name].fluence.values.magnitude, direct[name].fluence.values.magnitude, rtol=1e-8, atol=1e-12)
    slab.source = rt.SurfaceSourceGroup(sources=list(sources.values()))
    assert slab.run().detector_power["probe"].magnitude == pytest.approx(sum(row.detector_power["probe"].magnitude for row in results.values()), rel=1e-9)


def test_robust_sensor_selection_and_inverse_units() -> None:
    """A fragile high-gain channel loses to a stable one in the worst case."""
    nominal = rt.SensorOptimization(names=["near", "far"], jacobian=np.array([[4.0], [2.0]]) * u.pW, noise=np.ones(2) * u.pW)
    shifted = rt.SensorOptimization(names=["near", "far"], jacobian=np.array([[0.0], [2.0]]) * u.pW, noise=np.ones(2) * u.pW)
    assert nominal.optimize(count=1)[0] == ("near",)
    assert nominal.optimize(count=1, scenarios=[shifted])[0] == ("far",)
    assert nominal.optimize(count=1, target=0, scenarios=[shifted]) == (("far",), 2.0)
    estimate, covariance, loss = nominal.fit(changes=np.array([0.009, 0.002]) * u.nW)
    np.testing.assert_allclose(estimate, [2.0])
    np.testing.assert_allclose(covariance, [[0.05]])
    assert loss == pytest.approx(5.0)
    with pytest.raises(ValueError):
        nominal.fit(changes=np.array([np.nan, 1]) * u.pW)
    singular = rt.SensorOptimization(names=["far"], jacobian=np.array([[2.0, 2.0]]) * u.pW, noise=np.ones(1) * u.pW)
    with pytest.raises(ValueError):
        singular.fit(changes=np.ones(1) * u.pW)
    with pytest.raises(ValueError):
        nominal.optimize(count=1, scenarios=[singular])


@pytest.mark.parametrize(("order", "degree"), [(1, 2), (3, 2), (5, 1), (7, 1)])
def test_two_level_transport(slab, order, degree):
    """Match direct detector power within 1e-7 and verify true residual reporting."""
    slab.mesh = rt.CartesianMesh.from_sample(sample=slab.medium, shape=(4, 4, 3))
    options = dict(order=order, spatial_order=degree, boundaries=slab.solver.boundaries)
    slab.solver = rt.PN(**options)
    direct = slab.run()
    history = []
    slab.solver = rt.PN(**options, linear_solver="schwarz", progress=history.append)
    result = slab.run()
    assert history == list(result.diagnostics["residual_history"])
    assert history[-1] < 1e-9 and history[0] == pytest.approx(1)
    assert abs(result.energy_balance["residual_power"].to("W").magnitude) < 1e-12
    assert result.detector_power["probe"].magnitude == pytest.approx(direct.detector_power["probe"].magnitude, rel=1e-7)
    if degree == 2:
        assert len(result.diagnostics["quadratic_fluence"]) > 48


@pytest.mark.parametrize("model", [rt.P3, rt.SP3, rt.InterfaceP1])
def test_angular_refinement(slab, model):
    """Refine real detector fields including an index discontinuity."""
    if model is rt.InterfaceP1:
        slab.medium.add_layer(name="top", thickness=1 * u.mm, material=rt.Material(absorption=0.1 / u.mm, reduced_scattering=1 / u.mm, refractive_index=1.2, phase_function=rt.Isotropic()))
    slab.solver = model(boundaries=slab.solver.boundaries, **({"linear_solver": "schwarz"} if model is rt.P3 else {}))
    scan = slab.run_adaptive(detector="probe", max_iterations=2, refine_interfaces=True)
    assert scan.cells[1] > scan.cells[0]
    assert not scan.converged
    assert abs(scan.result.energy_balance["residual_power"].to("W").magnitude) < 1e-11


def test_reuse_and_storage(slab, tmp_path):
    """Recover fields from a spectral archive and reuse only identical plans."""
    slab.solver = rt.P3(boundaries=slab.solver.boundaries)
    result = slab.sweep(wavelengths=np.array([810, 850]) * u.nm)
    assert [r.diagnostics["plan_reused"] for r in result.results] == [False, True]
    with np.load(rt.save_fields(result=result, path=tmp_path / "s.npz"), allow_pickle=False) as data:
        np.testing.assert_allclose(data["wavelength_m"], [810e-9, 850e-9])
        np.testing.assert_array_equal(data["fluence_W_m2_1"], result.results[1].fluence.values.magnitude.ravel())


def test_heat_design(slab):
    """Check power transfer, scaling, dimensions, geometry constraints and warm starts."""
    settings = dict(conductivity=0.5 * u.W / u.m / u.K, ambient=300 * u.K, convection=10 * u.W / u.m**2 / u.K)
    heat = rt.photothermal(simulation=slab, **settings)
    assert heat.heat_loss.magnitude == pytest.approx(heat.optical.energy_balance["absorbed_power"].magnitude, rel=1e-8)
    settings["conductivity"] = 5 * u.mW / u.cm / u.K
    np.testing.assert_allclose(rt.photothermal(simulation=slab, **settings).temperature.values.magnitude, heat.temperature.values.magnitude)
    with pytest.raises((TypeError, ValueError)):
        rt.photothermal(simulation=slab, **dict(settings, ambient=300 * u.W))
    slab.detectors["copy"] = slab.detectors["probe"]
    study = slab.run().sensitivities()
    design = rt.SensorOptimization.from_probe(study=study, increments={study.region_names[0]: 1 / u.m}, noise=np.ones(2) * u.nW)
    assert len(design.optimize(count=1)[0]) == 1
    with pytest.raises(ValueError):
        design.optimize(count=2, minimum_gap=0 * u.mm)
    problem = rt.Reconstruction(studies=[study], labels=np.zeros_like(study.labels), measurements=np.array([heat.optical.detector_power["probe"].magnitude] * 2) * u.W, noise=np.ones(2) * u.nW, scale=1 / u.m)
    assert abs(problem.solve(initial=np.array([0.1]) / u.m, strength=0).change.magnitude[0]) < 1e-8


def test_field_transfer(slab):
    """Match a fresh solve on a refined mesh and sample a quadratic edge."""
    start = slab.run()
    slab.mesh = slab.run_adaptive(detector="probe", max_iterations=2).result.fluence.mesh
    direct = slab.run()
    slab.solver = rt.P1(boundaries=slab.solver.boundaries, linear_solver="cg", initial=start.fluence)
    np.testing.assert_allclose(slab.run().fluence.values.magnitude, direct.fluence.values.magnitude, rtol=1e-8, atol=1e-9)
    slab.solver = rt.PN(order=1, boundaries=slab.solver.boundaries, spatial_order=2)
    result = slab.run()
    points = result.diagnostics["quadratic_points"][-10:]
    np.testing.assert_allclose(result.fluence.sample_points(points=points).magnitude, result.diagnostics["quadratic_fluence"].magnitude[-10:], atol=1e-9)
