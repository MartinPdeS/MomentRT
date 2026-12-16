"""Independent optical, detector and P1 block-solve checks."""

from __future__ import annotations
from unittest.mock import patch
import numpy as np
import pytest
import OptiFEM
import MomentRT as rt

u = rt.ureg


def tissue(**changes: float) -> rt.PerfusedDermis:
    """Return a spectral dermis with the specified fractional overrides."""
    parameters = dict(blood_volume_fraction=0.03, oxygen_saturation=0.8, hydration=0.65)
    parameters.update(changes)
    return rt.PerfusedDermis(**parameters, hemoglobin_concentration=150 * u.g / u.L, reduced_scattering_at_500nm=2 / u.mm, scattering_power=1.2, refractive_index=1.4, anisotropy=0.9)


def experiment(**changes: float) -> rt.Simulation:
    """Create a small slab with three finite receiving apertures."""
    sample = rt.StructuredMedium(origin=(-3, -2, 0) * u.mm, size=(6, 4, 3) * u.mm)
    sample.add_background(material=tissue(**changes))
    mesh = rt.CartesianMesh.from_sample(sample=sample, shape=(13, 9, 7))
    source = rt.SurfaceSource.fiber_on_face(sample=sample, face="z_min", coordinates=(-1.5, 0) * u.mm, core_diameter=1.2 * u.mm, wavelength=850 * u.nm, launched_power=2 * u.mW, coupling_efficiency=0.5)
    detectors = {str(x): rt.SurfaceDetector.fiber_on_face(sample=sample, face="z_min", coordinates=(x, 0) * u.mm, core_diameter=1 * u.mm, numerical_aperture=0.22, coupling_index=1.4) for x in (0, 1, 2)}
    return rt.Simulation(medium=sample, mesh=mesh, source=source, detectors=detectors, solver=rt.P1(boundaries=rt.Boundaries.uniform(condition=rt.RobinBoundary(effective_reflectance=0)), retain_adjoint=True))


@pytest.mark.parametrize("nm,oxy,deoxy", [(660, 319.6, 3226.56), (850, 1058, 691.32)])
def test_extinction(*, nm: int, oxy: float, deoxy: float) -> None:
    """Check Prahl table rows, saturation endpoints and molar conversion."""
    for fraction, extinction in enumerate((deoxy, oxy)):
        m = tissue(blood_volume_fraction=1, oxygen_saturation=fraction)
        expected = np.log(10) * extinction * 150 / 64500
        assert m.at(wavelength=(nm / 1000) * u.um).absorption.to("1/cm").magnitude == pytest.approx(expected)
    assert tissue(blood_volume_fraction=0, hydration=1).at(wavelength=850 * u.nm).absorption.to("1/mm").magnitude == pytest.approx(0.0043)
    assert tissue().at(wavelength=500 * u.nm).reduced_scattering.to("1/mm").magnitude == pytest.approx(2)
    with pytest.raises(ValueError):
        tissue().at(wavelength=399 * u.nm)
    with pytest.raises(ValueError):
        tissue(oxygen_saturation=1.1)


@pytest.mark.parametrize("parameter,baseline", [("oxygen_saturation", 0.8), ("blood_volume_fraction", 0.03), ("hydration", 0.65)])
def test_physiological_derivative(*, parameter: str, baseline: float) -> None:
    """Compare fractional power loss against two perturbed forward models."""
    step = 1e-5
    study = experiment().run().sensitivities(batch_size=2)
    predicted = study.physiological_sensitivities(parameter=parameter)
    assert predicted.dimensionless and predicted.shape == (3, 1)
    powers = []
    for sign in (-1, 1):
        result = experiment(**{parameter: baseline + sign * step}).run()
        powers.append([p.to("W").magnitude for p in result.detector_power.values()])
    np.testing.assert_allclose(predicted.magnitude[:, 0], np.log(np.divide(*powers)) / (2 * step), rtol=1e-6)


def test_batches() -> None:
    """Compare different faces, powers and incomplete batches to independent runs."""
    sim = experiment()
    assert sim.source.optical_power.to("mW").magnitude == pytest.approx(1)
    assert sim.detectors["0"].angular_fraction == pytest.approx((0.22 / 1.4) ** 2)
    bottom = rt.SurfaceSource.on_face(sample=sim.medium, face="z_max", coordinates=(0, 0) * u.mm, radius=0.75 * u.mm, optical_power=3 * u.mW, wavelength=0.85 * u.um)
    sources = {"top": sim.source, "bottom": bottom, "repeat": sim.source}
    with patch.object(OptiFEM.SparseMatrix, "factorize", autospec=True, side_effect=OptiFEM.SparseMatrix.factorize) as factor:
        results = sim.run_sources(sources=sources, batch_size=2)
        factor.assert_called_once()
    ratios = sim.transfer_matrix(sources=sources, batch_size=1)
    for row, (name, source) in enumerate(sources.items()):
        reference = rt.Simulation(medium=sim.medium, mesh=sim.mesh, source=source, solver=sim.solver, detectors=sim.detectors).run()
        solved = results[name]
        np.testing.assert_allclose(solved.fluence.values.magnitude, reference.fluence.values.magnitude, rtol=1e-11)
        study = solved.sensitivities(batch_size=2)
        for column, key in enumerate(sim.detectors):
            assert ratios.magnitude[row, column] == pytest.approx(float(reference.detector_power[key] / source.optical_power))
            single = reference.sensitivity(detector=key)
            multi = study.sensitivities[key]
            for field in ("absorption", "reduced_scattering"):
                np.testing.assert_allclose(getattr(multi, field).magnitude, getattr(single, field).magnitude, rtol=1e-9, atol=1e-22)
            np.testing.assert_allclose(multi.adjoint.values.magnitude, single.adjoint.values.magnitude)
    with pytest.raises(ValueError, match="batch_size"):
        sim.run_sources(sources=sources, batch_size=0)
    bottom.wavelength = 660 * u.nm
    with pytest.raises(ValueError, match="same wavelength"):
        sim.run_sources(sources=sources)


def test_photodiode() -> None:
    """Check integrated photocurrent, shot noise, bandwidth and overload."""
    grid = [800, 850, 900] * u.nm
    diode = rt.Photodiode(responsivity=rt.DetectorResponsivity(wavelengths=grid, responsivity=[0.5, 0.5, 0.5] * u.A / u.W), dark_current=1 * u.nA, noise_density=2 * u.pA / u.Hz**0.5, bandwidth=100 * u.Hz, optical_filter=rt.OpticalFilter(wavelengths=grid, transmission=[0, 1, 0]))
    broadband = rt.BroadbandDetectorResult(wavelengths=grid, spectral_power=np.ones(3) * u.nW / u.nm)
    reading = diode.read(measurement=broadband)
    assert reading.photocurrent.to("nA").magnitude == pytest.approx(25)
    expected = np.sqrt(2 * 1.602176634e-19 * 26e-9 * 100 + 4e-24 * 100)
    assert reading.noise.to("A").magnitude == pytest.approx(expected, abs=1e-20)
    assert reading.snr == pytest.approx(25e-9 / expected)
    mono = experiment().run().detectors["0"]
    assert diode.read(measurement=mono).photocurrent.to("A").magnitude == pytest.approx(mono.collected_power.to("W").magnitude * 0.5)
    diode.saturation_current = 26 * u.nA
    assert diode.read(measurement=broadband).snr is None
    with pytest.raises(ValueError):
        diode.optical_filter.at(wavelength=750 * u.nm)
    with pytest.raises(ValueError):
        rt.OpticalFilter(wavelengths=grid, transmission=[0, 1.1, 0])


def test_sweep_derivative_and_spectral_launch() -> None:
    """Keep the wavelength for each adjoint and normalize Gaussian launch once."""
    sim = experiment()
    results = sim.sweep(wavelengths=[660, 850] * u.nm).results
    red, infrared = [result.sensitivities().physiological_sensitivities(parameter="oxygen_saturation") for result in results]
    assert np.all(red.magnitude < 0)
    assert np.all(infrared.magnitude > 0)

    spectrum = rt.models.spectrum.Gaussian(wavelengths=[830, 850, 870] * u.nm, center=850 * u.nm, fwhm=20 * u.nm, optical_power=5 * u.mW)
    launch = rt.SurfaceSource.fiber_on_face(
        sample=sim.medium,
        face="z_min",
        coordinates=(-1.5, 0) * u.mm,
        core_diameter=1.2 * u.mm,
        spectrum=spectrum,
        coupling_efficiency=0.4,
    )
    assert launch.optical_power.to("mW").magnitude == pytest.approx(2)
    assert spectrum.optical_power.to("mW").magnitude == pytest.approx(5)
    with pytest.raises(ValueError, match="monochromatic"):
        sim.run_sources(sources={"led": launch})
    with pytest.raises(ValueError, match="numerical aperture"):
        rt.SurfaceDetector.fiber_on_face(sample=sim.medium, face="z_min", coordinates=(1, 0) * u.mm, core_diameter=1 * u.mm, numerical_aperture=1.5, coupling_index=1.4)


def test_spectral_design_against_forward_changes() -> None:
    """Check acquisition order, physical scaling and independent channel noise."""
    studies = {}
    differences = []
    for wavelength in (660, 850):
        reference = experiment()
        reference.source.wavelength = wavelength * u.nm
        studies[str(wavelength)] = reference.run().sensitivities()
        powers = []
        for sign in (-1, 1):
            shifted = experiment(oxygen_saturation=0.8 + sign * 1e-5)
            shifted.source.wavelength = wavelength * u.nm
            powers.append([power.to("pW").magnitude for power in shifted.run().detector_power.values()])
        differences.extend(np.subtract(powers[1], powers[0]) / (2e-5) * 0.01)
    sigma = np.arange(1, 7)
    design = rt.SensorOptimization.from_studies(studies=studies, region="Background", increments={"oxygen_saturation": 0.01, "blood_volume_fraction": 0.001}, noise=sigma * u.pW)
    np.testing.assert_allclose(design.whitened[:, 0], np.asarray(differences) / sigma, rtol=1e-6)
    names, score = design.optimize(count=2, target=0)
    assert score > 0 and {name.split("/")[0] for name in names} == {"660", "850"}
