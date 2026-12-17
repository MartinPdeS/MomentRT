"""Independent projected-solid-angle checks for overlapping fiber apertures."""

from __future__ import annotations
import numpy as np
import pytest
from scipy.integrate import quad
from MomentRT._fiber import Cone


def test_nested_caps():
    """Random nested cones recover the analytic projected area at arbitrary tilt."""
    rng = np.random.default_rng(413)
    for _ in range(60):
        tilt = rng.uniform(0, 0.6)
        azimuth = rng.uniform(0, 2 * np.pi)
        axis = (np.sin(tilt) * np.cos(azimuth), np.sin(tilt) * np.sin(azimuth), -np.cos(tilt))
        options = dict(face="z_min", axis=axis, index=1.4, core_index=None)
        launch, stop = 10 ** rng.uniform(-5, -0.25, 2)
        source = Cone.integrate(**options, extent=launch**2)
        detector = Cone.integrate(**options, extent=stop**2)
        assert source.overlap(receiver=detector) == pytest.approx(min(1, (stop / launch) ** 2), rel=2e-10, abs=1e-16)


def test_partial_overlap():
    """Compare tilted, partially intersecting caps with independent polar integration."""
    options = dict(face="z_min", index=1.4, core_index=None)
    launch, stop, tilt = 0.6, 0.35, 0.5
    source = Cone.integrate(**options, axis=None, extent=np.sin(launch) ** 2)
    detector = Cone.integrate(**options, axis=(np.sin(tilt), 0, -np.cos(tilt)), extent=np.sin(stop) ** 2)
    integral, _ = quad(lambda theta: 2 * np.arccos(np.clip((np.cos(stop) - np.cos(tilt) * np.cos(theta)) / (np.sin(tilt) * np.sin(theta)), -1, 1)) * np.cos(theta) * np.sin(theta), tilt - stop, launch, epsabs=1e-12)
    assert source.overlap(receiver=detector) == pytest.approx(integral / (np.pi * np.sin(launch) ** 2), rel=1e-9)
    assert source.overlap(receiver=detector) * source.weights.sum() == pytest.approx(detector.overlap(receiver=source) * detector.weights.sum(), rel=1e-9)


def test_profile_quadrature():
    """Compare Gaussian, cusped and rim-weighted emission to independent quadrature."""
    options = dict(face="z_min", index=1.4, core_index=None, axis=None)
    for profile in (None, [1, 0, 1], [0, 0, 1]):
        width = 0.1 if profile is None else None
        source = Cone.integrate(**options, extent=np.sin(0.7) ** 2, gaussian_width=width, profile=profile)
        integrals = []
        for angle in (0.25, 0.7):
            integral, _ = quad(lambda t: np.sin(t) * np.cos(t) * (np.exp(-50 * t * t) if profile is None else np.interp(t, [0, 0.35, 0.7], profile)), 0, angle, points=[0.35] if angle > 0.35 else None)
            integrals.append(integral)
        receiver = Cone.integrate(**options, extent=np.sin(0.25) ** 2)
        assert source.overlap(receiver=receiver) == pytest.approx(integrals[0] / integrals[1], abs=1e-10)


def test_fresnel_gaussian_monte_carlo():
    """Check a tilted Gaussian and normal receiver against uniform-solid-angle samples."""
    launch_angle = 0.58
    receiver_angle = 0.31
    tilt = 0.42
    axis = np.array([np.sin(tilt), 0, -np.cos(tilt)])
    options = dict(face="z_min", index=1.4, core_index=1.6)
    source = Cone.integrate(**options, axis=axis, extent=np.sin(launch_angle) ** 2, gaussian_width=0.22)
    receiver = Cone.integrate(**options, axis=None, extent=np.sin(receiver_angle) ** 2)
    rng = np.random.default_rng(9521)
    mu = rng.uniform(np.cos(tilt + launch_angle), 1, 400000)
    phi = rng.uniform(0, 2 * np.pi, len(mu))
    theta = np.arccos(mu * np.cos(tilt) + np.sqrt(1 - mu**2) * np.sin(tilt) * np.cos(phi))
    transmitted = np.sqrt(1 - (1.4 / 1.6) ** 2 * (1 - mu**2))
    reflection = 0.5 * (((1.4 * mu - 1.6 * transmitted) / (1.4 * mu + 1.6 * transmitted)) ** 2 + ((1.6 * mu - 1.4 * transmitted) / (1.6 * mu + 1.4 * transmitted)) ** 2)
    incident = mu * np.exp(-0.5 * (theta / 0.22) ** 2) * (theta <= launch_angle) * (1 - reflection)
    accepted = incident * (mu >= np.cos(receiver_angle)) * (1 - reflection)
    estimate = accepted.mean() / incident.mean()
    error = (accepted - estimate * incident).std(ddof=1) / np.sqrt(len(mu)) / incident.mean()
    assert abs(source.overlap(receiver=receiver) - estimate) < 5 * error


@pytest.mark.parametrize("index,core", [(1.5, 1.0), (1.4, 1.3), (1.4, 1.4), (1.4, 1.6)])
def test_critical_angle(index, core):
    """Match the independent diffuse stack integral including total internal reflection."""
    cone = Cone.integrate(face="z_min", axis=None, index=index, core_index=core, extent=1)
    assert cone.throughput == pytest.approx(cone.interface.diffuse_fraction(), abs=1e-10)
