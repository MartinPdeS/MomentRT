"""Harmonic P1 with current relaxation and complex detector derivatives."""

from __future__ import annotations
from collections.abc import Mapping
import numpy as np
from pint import Quantity
import TypedUnit
import MomentRT


class FrequencyResult:
    """
    Complex phasors for the real part of exp(+i omega t).

    Parameters
    ----------
    frequency : pint.Quantity
        Modulation frequency in Hz.
    fluence, flux : pint.Quantity
        Nodal fluence in mesh shape and cell currents (T,3) in W/m².
    detector_power : dict
        Complex accepted optical power by detector in W.
    absorption_derivative : dict
        Complex detector power derivative in W m per cell, shape (T,).
    residual : float
        Relative linear system residual.
    balance : pint.Quantity
        Complex incoming minus escaping, absorbed and stored power in W.
    """

    def __init__(self, *, frequency: Quantity, fluence: Quantity, flux: Quantity, detector_power: dict[str, Quantity], absorption_derivative: dict[str, Quantity], residual: float, balance: Quantity) -> None:
        """
        Store harmonic fields and power diagnostics.

        Parameters
        ----------
        frequency : pint.Quantity
            Modulation frequency in Hz.
        fluence, flux : pint.Quantity
            Nodal fluence in mesh shape and cell currents (T,3) in W/m².
        detector_power : dict
            Complex accepted optical power by detector in W.
        absorption_derivative : dict
            Complex detector power derivative in W m per cell, shape (T,).
        residual : float
            Relative linear system residual.
        balance : pint.Quantity
            Complex incoming minus escaping, absorbed and stored power in W.
        """
        self.frequency = frequency
        self.fluence = fluence
        self.flux = flux
        self.detector_power = detector_power
        self.absorption_derivative = absorption_derivative
        self.residual = residual
        self.balance = balance

    @property
    def phase(self) -> dict[str, Quantity]:
        """Return wrapped detector phases in radians, undefined at zero signal."""
        return {key: (np.angle(value.magnitude) if abs(value.magnitude) > 0 else np.nan) * MomentRT.units.ureg.rad for key, value in self.detector_power.items()}

    @property
    def amplitude(self) -> dict[str, Quantity]:
        """Return detector modulation amplitudes in watts."""
        return {key: MomentRT.units.ureg.Quantity(abs(value.magnitude), value.units) for key, value in self.detector_power.items()}


class FrequencyDomainP1:
    """
    Solve harmonic P1 with a uniform energy speed.

    Parameters
    ----------
    boundaries : mapping
        Explicit P1 conditions on all six faces.
    modulation_frequency : pint.Quantity
        Nonnegative frequency in Hz, distinct from optical frequency.
    energy_speed : pint.Quantity
        Positive energy transport speed in m/s.
    """

    model_notes = ("Harmonic P1 uses a uniform speed and instantaneous Lambertian collection.",)

    def __init__(self, *, boundaries: Mapping[MomentRT.boundary.Face, MomentRT.boundary.RobinBoundary | MomentRT.boundary.ReflectingBoundary], modulation_frequency: Quantity, energy_speed: Quantity) -> None:
        """
        Validate the frequency, speed and boundary conditions.

        Parameters
        ----------
        boundaries : mapping
            Explicit P1 conditions on all six faces.
        modulation_frequency : pint.Quantity
            Nonnegative frequency in Hz, distinct from optical frequency.
        energy_speed : pint.Quantity
            Positive energy transport speed in m/s.
        """
        for value, unit, name in ((modulation_frequency, "Hz", "modulation_frequency"), (energy_speed, "m/s", "energy_speed")):
            TypedUnit.validate_quantity(value=value, unit=unit, name=name, registry=MomentRT.units.ureg, shape=())
            if not np.isfinite(value.magnitude) or value.magnitude < 0:
                raise ValueError(f"Invalid {name}.")
        if energy_speed.magnitude == 0:
            raise ValueError("Energy speed must be positive.")
        self.boundaries = MomentRT.transport.P1(boundaries=boundaries).boundaries
        self.modulation_frequency = modulation_frequency.copy()
        self.energy_speed = energy_speed.copy()

    def solve(self, *, medium: MomentRT.medium.StructuredMedium, source: MomentRT.source.UniformSurfaceSource, mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh, detectors: Mapping[str, MomentRT.detector.SurfaceDetector] | None = None) -> FrequencyResult:
        """
        Compute complex fields for a monochromatic source.

        Parameters
        ----------
        medium : StructuredMedium
            Finite equal-index sample.
        source : UniformSurfaceSource
            Optical power specifies the amplitude in W.
        mesh : CartesianMesh or TetrahedralMesh
            Linear FEM discretization.
        detectors : mapping, optional
            Passive circular apertures. Electrical responsivity is excluded.

        Returns
        -------
        FrequencyResult
            Optical phasors referenced to the source.
        """
        if not isinstance(source, MomentRT.source.UniformSurfaceSource) or source.spectrum is not None:
            raise ValueError("Harmonic P1 requires one monochromatic surface drive.")
        units = MomentRT.units.ureg
        prepared = MomentRT.transport.p1._PreparedDiffusion(medium=medium, mesh=mesh, source=source, boundaries=self.boundaries)
        geometry = prepared.geometry
        materials = MomentRT.transport.p1._finite_materials_at(medium=medium, wavelength=source.wavelength)
        shift = 2j * np.pi * self.modulation_frequency.to("Hz").magnitude / self.energy_speed.to("m/s").magnitude
        reaction = np.array([item.absorption.to("1/m").magnitude for item in materials]) + shift
        diffusion = 1 / (3 * (reaction + np.array([item.reduced_scattering.to("1/m").magnitude for item in materials])))
        operator = prepared.boundary_matrix
        for label, (stiffness, mass) in prepared.region_matrices.items():
            operator = operator + stiffness * diffusion[label] + mass * reaction[label]
        power = source.optical_power.to("W").magnitude
        drive = prepared.unit_load * power
        factors = operator.factorize()
        values = factors.solve(rhs=drive)
        residual = float(np.linalg.norm(operator @ values - drive) / np.linalg.norm(drive))
        if not np.isfinite(residual) or residual > 1e-8:
            raise RuntimeError("Harmonic P1 residual exceeded tolerance.")
        local = values[geometry.tetrahedra]
        gradient = np.einsum("ti,tij->tj", local, geometry.gradients)
        coefficient = diffusion[prepared.labels]
        balance = power - np.sum(geometry.volumes * reaction[prepared.labels] * local.mean(axis=1))
        balance -= sum(weights @ values for weights in prepared.nodal_leakage.values())
        balance += 2 * self.boundaries[source.face].leakage_coefficient * power
        signals = {}
        derivatives = {}
        for name, detector in (detectors or {}).items():
            detector._validate_sample(sample_origin=medium.origin, sample_size=medium.size)
            face = detector.face
            points, basis, weights = geometry.quadrature[face]
            inside = np.linalg.norm(points - detector.position.to("m").magnitude, axis=-1) <= detector.radius.to("m").magnitude
            if not inside.any():
                raise MomentRT.detector.DetectorResolutionError("Resolve the detector aperture.")
            accepted = weights * inside * detector.angular_fraction * self.boundaries[face].leakage_coefficient
            load = np.zeros_like(drive)
            np.add.at(load, geometry.faces[face].ravel(), (accepted @ basis).ravel())
            incident = 2 * power * np.sum(accepted * prepared.unit_irradiance) if face == source.face else 0
            signals[name] = (load @ values - incident) * units.W
            # The derivative is complex linear. A transpose, without conjugation,
            # reuses the complex symmetric factorization.
            dual = factors.solve(rhs=load)[geometry.tetrahedra]
            dual_gradient = np.einsum("ti,tij->tj", dual, geometry.gradients)
            mass_term = ((local * dual).sum(axis=1) + local.sum(axis=1) * dual.sum(axis=1)) / 20
            derivatives[name] = geometry.volumes * (3 * coefficient**2 * (gradient * dual_gradient).sum(axis=1) - mass_term) * units.W * units.m
        return FrequencyResult(frequency=self.modulation_frequency.copy(), fluence=values.reshape(mesh.shape) * units.W / units.m**2, flux=-coefficient[:, None] * gradient * units.W / units.m**2, detector_power=signals, absorption_derivative=derivatives, residual=residual, balance=balance * units.W)
