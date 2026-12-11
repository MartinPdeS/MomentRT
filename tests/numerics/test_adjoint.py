"""Check discrete detector sensitivities against independent forward perturbations."""

from __future__ import annotations
from unittest.mock import patch
import numpy as np
import pytest
from scipy.sparse import linalg
import MomentRT as rt

ureg = rt.ureg


def solve_layer(
    *,
    absorption: float = 0.08,
    scattering: float = 1.25,
    retain: bool = False,
    tetrahedral: bool = False,
) -> tuple[rt.SimulationResult, rt.SurfaceDetector]:
    """Solve a two-layer slab with upper coefficients in inverse millimetres."""
    sample = rt.StructuredMedium(
        origin=(-2, -2, 0) * ureg.mm,
        size=(4, 4, 2) * ureg.mm,
    )
    sample.add_background(
        material=rt.Material(
            absorption=0.02 / ureg.mm,
            reduced_scattering=0.9 / ureg.mm,
            refractive_index=1.4,
            phase_function=rt.Isotropic(),
        )
    )
    sample.add_layer(
        name="top",
        thickness=1 * ureg.mm,
        material=rt.Material(
            absorption=absorption / ureg.mm,
            reduced_scattering=scattering / ureg.mm,
            refractive_index=1.4,
            phase_function=rt.Isotropic(),
        ),
    )
    source = rt.SurfaceSource.on_face(
        sample=sample,
        face="z_min",
        coordinates=(-0.8, 0) * ureg.mm,
        radius=0.65 * ureg.mm,
        wavelength=850 * ureg.nm,
        optical_power=2 * ureg.mW,
    )
    detector = rt.SurfaceDetector.on_face(
        sample=sample,
        face="z_min",
        coordinates=(0.9, 0.2) * ureg.mm,
        radius=0.55 * ureg.mm,
        acceptance_angle=35 * ureg.degree,
    )
    mesh = rt.TetrahedralMesh.from_sample(sample=sample, resolution=0.45 * ureg.mm) if tetrahedral else rt.CartesianMesh.from_sample(sample=sample, shape=(9, 9, 5))
    result = rt.Simulation(
        medium=sample,
        mesh=mesh,
        source=source,
        solver=rt.P1(
            boundaries=rt.Boundaries.uniform(
                condition=rt.RobinBoundary(effective_reflectance=0.25),
            ),
            retain_adjoint=retain,
        ),
        detectors={"contact": detector},
    ).run()
    return result, detector


@pytest.mark.parametrize("parameter", ["absorption", "scattering"])
def test_layer_derivative(parameter: str) -> None:
    """Compare top-layer sums with centered differences at two step sizes."""
    result, detector = solve_layer(retain=True)
    sensitivity = result.sensitivity(detector=detector)
    top = sensitivity.positions[:, 2] < 1 * ureg.mm
    derivative = sensitivity.absorption if parameter == "absorption" else sensitivity.reduced_scattering
    prediction = derivative[top].sum().to("W mm").magnitude
    baseline = 0.08 if parameter == "absorption" else 1.25
    errors = []
    for step in (0.002, 0.0002):
        powers = []
        for sign in (-1, 1):
            perturbed, _ = solve_layer(**{parameter: baseline + sign * step})
            powers.append(perturbed.detectors["contact"].collected_power.to("W").magnitude)
        difference = (powers[1] - powers[0]) / (2 * step)
        errors.append(abs(difference - prediction))
    assert errors[1] < errors[0] / 50
    np.testing.assert_allclose(prediction, difference, rtol=2e-6)


@pytest.mark.parametrize("tetrahedral", [False, True])
def test_reuse_and_angular_acceptance(*, tetrahedral: bool) -> None:
    """Check one factorization, centroid order, and Lambertian cone scaling."""
    with patch.object(linalg, "splu", wraps=linalg.splu) as factorize:
        result, detector = solve_layer(retain=True, tetrahedral=tetrahedral)
        cone = result.sensitivity(detector=detector)
        detector.acceptance_angle = 90 * ureg.degree
        hemisphere = result.sensitivity(detector=detector)
        factorize.assert_called_once()

    assert cone.linear_relative_residual < 1e-10
    np.testing.assert_allclose(cone.volumes.sum().to("mm**3").magnitude, 32)
    np.testing.assert_allclose(cone.positions.to("m").magnitude, result.flux.positions.to("m").magnitude)
    np.testing.assert_allclose(
        cone.absorption.to("W m").magnitude,
        hemisphere.absorption.to("W m").magnitude * np.sin(np.deg2rad(35)) ** 2,
        atol=1e-22,
    )


def test_retention_and_unresolved_aperture() -> None:
    """Require opt-in and propagate the detector's sampling error."""
    result, detector = solve_layer()
    with pytest.raises(ValueError, match="retain_adjoint"):
        result.sensitivity(detector=detector)
    retained, detector = solve_layer(retain=True)
    detector.radius = 1 * ureg.nm
    with pytest.raises(rt.DetectorResolutionError):
        retained.sensitivity(detector=detector)
