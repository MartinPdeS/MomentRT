"""Simulation result containers."""

from __future__ import annotations
import copy
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Literal, cast
import numpy as np
from pint import Quantity
import MomentRT


def _energy_accounting(
    *,
    incoming_power: Quantity,
    absorbed_watts: float,
    escaping_watts: Mapping[MomentRT.boundary.Face, float],
) -> tuple[dict[str, Quantity], dict[str, Quantity]]:
    """Package finite-solver power accounting without changing signed outputs.

    Parameters
    ----------
    incoming_power : pint.Quantity
        Incoming coupled power, with power units.
    absorbed_watts : float
        Integrated absorption in watts.
    escaping_watts : mapping of str to float
        Signed escaping power by face in watts.

    Returns
    -------
    tuple of dict
        Energy balance and per-face escaping powers, both with power units.
    """
    watt = MomentRT.units.ureg.watt

    escaping_total = sum(escaping_watts.values())

    balance = {
        "incoming_power": incoming_power.copy(),
        "absorbed_power": absorbed_watts * watt,
        "escaping_power": escaping_total * watt,
        "residual_power": (incoming_power.to("W").magnitude - absorbed_watts - escaping_total) * watt,
    }

    by_face: dict[str, Quantity] = {face: value * watt for face, value in escaping_watts.items()}

    return balance, by_face


@dataclass(kw_only=True)
class DetectorSensitivity:
    """
    Signed derivatives of collected optical power on a fixed P1 mesh.

    Parameters
    ----------
    positions : pint.Quantity
        Tetrahedron centroids in metres, shape (T, 3), in flux field order.
    volumes : pint.Quantity
        Element volumes in cubic metres, shape (T,).
    absorption : pint.Quantity
        Power derivatives with respect to element absorption, shape (T,), in W m.
    reduced_scattering : pint.Quantity
        Power derivatives with respect to element reduced scattering, shape (T,), in W m.
    linear_relative_residual : float
        Relative adjoint residual, or absolute residual for a zero detector load.
    adjoint : ScalarField or None, optional
        Dimensionless detector importance at the forward mesh nodes. P1
        supplies this field with shape mesh.shape. Defaults to None for
        manually constructed sensitivities.
    collected_power : pint.Quantity or None, optional
        Baseline power in W from the same aperture quadrature. Required for
        fractional sensitivities. Defaults to None for manual construction.

    Notes
    -----
    Each derivative already includes the element volume. Sum over a region
    for a uniform coefficient change there. Divide by volumes for a density.
    """

    positions: Quantity
    volumes: Quantity
    absorption: Quantity
    reduced_scattering: Quantity
    linear_relative_residual: float
    adjoint: MomentRT.fields.ScalarField | None = None
    collected_power: Quantity | None = None

    @property
    def relative_absorption(self) -> Quantity:
        """
        Return signed contributions to fractional power loss per absorption increase.

        Returns
        -------
        pint.Quantity
            Negative absorption derivative divided by positive baseline
            power, shape (T,), in metres. Element volume is included.

        Raises
        ------
        ValueError
            If the measured power is missing, nonfinite or nonpositive.
        """
        return self._relative_loss(parameter="absorption")

    def _relative_loss(self, *, parameter: Literal["absorption", "reduced_scattering"]) -> Quantity:
        """Normalize an integrated coefficient derivative by the measured power."""
        if self.collected_power is None or not np.isfinite(self.collected_power.magnitude) or self.collected_power.magnitude <= 0:
            raise ValueError("Relative sensitivity requires positive finite collected power.")

        derivative = self.absorption if parameter == "absorption" else self.reduced_scattering
        return (-derivative / self.collected_power).to("m")

    def absorption_density(self) -> Quantity:
        """
        Return signed absorption density in inverse square metres on Cartesian cells.

        Returns
        -------
        pint.Quantity
            Cell averages with shape (nx-1, ny-1, nz-1).
        """
        return self.density(parameter="absorption")

    def density(self, *, parameter: Literal["absorption", "reduced_scattering"] = "absorption") -> Quantity:
        """
        Average fractional sensitivity over Cartesian cells.

        Parameters
        ----------
        parameter : str
            Absorption or reduced_scattering in inverse metres.

        Returns
        -------
        pint.Quantity
            Signed density in inverse square metres, shape (nx-1, ny-1, nz-1).
            Multiply by cell volume and absorption change to predict the
            first-order fractional loss contributed by a cell.

        Raises
        ------
        ValueError
            If the adjoint has no Cartesian mesh or the power is invalid.
        """
        if parameter not in ("absorption", "reduced_scattering"):
            raise ValueError("Invalid sensitivity parameter.")
        if self.adjoint is None or not isinstance(self.adjoint.mesh, MomentRT.mesh.CartesianMesh):
            raise ValueError("Cell averaging requires a Cartesian adjoint mesh.")

        mesh = self.adjoint.mesh
        axes = [
            start + step * np.arange(count)
            for start, step, count in zip(
                mesh.origin.to("m").magnitude,
                mesh.spacing.to("m").magnitude,
                mesh.shape,
            )
        ]
        positions = self.positions.to("m").magnitude
        volumes, _ = np.histogramdd(
            positions,
            bins=axes,
            weights=self.volumes.to("m**3").magnitude,
        )
        contributions, _ = np.histogramdd(
            positions,
            bins=axes,
            weights=self._relative_loss(parameter=parameter).magnitude,
        )
        if np.any(volumes <= 0):
            raise ValueError("Every Cartesian cell must contain positive element volume.")

        return contributions / volumes / MomentRT.units.ureg.meter**2


class SimulationResult:
    """
    Monochromatic transport fields, energy accounting, and measurements.

    Parameters
    ----------
    fluence : ScalarField
        Nodal fluence rate, with power-per-area units.
    flux : VectorField or None, optional
        Element-centered diffuse current density, with power-per-area units.
        Default is None.
    moments : mapping of str to ScalarField, or None, optional
        Additional solver-specific nodal moment fields.
    energy_balance : mapping of str to pint.Quantity, or None, optional
        Incoming, absorbed, net outward, and residual power accounting.
        Default is None.
    outgoing_power_by_face : mapping of str to pint.Quantity, or None, optional
        Escaping transmitted power per complete sample face; not a finite
        aperture measurement.
        Default is None.
    diagnostics : mapping of str to object, or None, optional
        Numerical provenance, residuals, geometry statistics, or timing quantities.
        Default is None.
    boundary_fields : mapping of str to BoundaryField, or None, optional
        Per-face snapshots of escaping-irradiance quadrature samples.
        Default is None.
    detectors : mapping of str to DetectorResult, or None, optional
        Named finite-aperture measurements already evaluated on this solution.
        Default is None.

    Attributes
    ----------
    fluence : ScalarField
        Nodal fluence rate with power-per-area units.
    flux : VectorField or None
        Element-centered current density, absent for the infinite Green function.
    boundary_fields : dict of str to BoundaryField
        Quadrature snapshots for finite-sample contact measurements.
    detectors : dict of str to DetectorResult
        Evaluated measurements, keyed by detector name.
    diagnostics : dict of str to object
        Solver provenance, residuals, and resolution statistics.
    """

    def __init__(
        self,
        *,
        fluence: MomentRT.fields.ScalarField,
        flux: MomentRT.fields.VectorField | None = None,
        moments: Mapping[str, MomentRT.fields.ScalarField] | None = None,
        energy_balance: Mapping[str, Quantity] | None = None,
        outgoing_power_by_face: Mapping[str, Quantity] | None = None,
        diagnostics: Mapping[str, object] | None = None,
        boundary_fields: Mapping[str, MomentRT.fields.BoundaryField] | None = None,
        detectors: Mapping[str, MomentRT.results.DetectorResult] | None = None,
    ) -> None:
        """
        Initialize the SimulationResult configuration.

        Parameters
        ----------
        fluence : ScalarField
            Nodal fluence rate, with power-per-area units.
        flux : VectorField or None, optional
            Element-centered diffuse current density, with power-per-area units.
            Default is None.
        moments : mapping of str to ScalarField, or None, optional
            Additional solver-specific nodal moment fields.
        energy_balance : mapping of str to pint.Quantity, or None, optional
            Incoming, absorbed, net outward, and residual power accounting.
            Default is None.
        outgoing_power_by_face : mapping of str to pint.Quantity, or None, optional
            Escaping transmitted power per complete sample face; not a finite
            aperture measurement.
            Default is None.
        diagnostics : mapping of str to object, or None, optional
            Numerical provenance, residuals, geometry statistics, or timing quantities.
            Default is None.
        boundary_fields : mapping of str to BoundaryField, or None, optional
            Per-face snapshots of escaping-irradiance quadrature samples.
            Default is None.
        detectors : mapping of str to DetectorResult, or None, optional
            Named finite-aperture measurements already evaluated on this solution.
            Default is None.
        """

        self.fluence = fluence

        self.flux = flux

        self.moments = dict(moments or {})

        self.energy_balance = dict(energy_balance or {})

        self.outgoing_power_by_face = dict(outgoing_power_by_face or {})

        self.diagnostics = dict(diagnostics or {})

        self.boundary_fields = dict(boundary_fields or {})

        self.detectors = dict(detectors or {})

        self._adjoint: MomentRT.transport.p1._P1Adjoint | None = None

    def sensitivity(self, *, detector: MomentRT.detector.SurfaceDetector | str) -> DetectorSensitivity:
        """
        Compute both elementwise power derivatives with one transpose solve.

        Parameters
        ----------
        detector : SurfaceDetector or str
            Explicit aperture or the name of a detector measured in this result.

        Returns
        -------
        DetectorSensitivity
            Dimensionless nodal adjoint and signed element derivatives in W m.
            Source, mesh, boundary conditions and detector geometry stay fixed.

        Raises
        ------
        ValueError
            If the result lacks a retained steady-state P1 factorization or
            the aperture measurement is invalid.
        """
        if self._adjoint is None:
            raise ValueError("Detector sensitivities require P1(retain_adjoint=True).")

        if isinstance(detector, str):
            if detector not in self.detectors:
                raise ValueError(f"Unknown detector {detector!r}.")
            detector = self.detectors[detector].detector

        return self._adjoint.sensitivity(result=self, detector=detector)

    def sensitivities(self, *, batch_size: int = 8) -> MomentRT.results.SensitivityStudy:
        """
        Compute named adjoints in blocks using the retained P1 factors.

        Parameters
        ----------
        batch_size : int, optional
            Maximum simultaneous transpose loads. Default is eight.
            This bounds temporary storage, not the returned fields.

        Returns
        -------
        SensitivityStudy
            Element derivatives, nodal adjoints and geometry for all
            measured detectors in their original order.

        Raises
        ------
        ValueError
            If no detectors were measured or P1 factors were not retained.
        """
        if self._adjoint is None:
            raise ValueError("Detector sensitivities require P1(retain_adjoint=True).")
        if not self.detectors:
            raise ValueError("Configure at least one named detector before running the simulation.")

        return MomentRT.results.SensitivityStudy(
            sensitivities=self._adjoint.sensitivities(result=self, detectors={name: item.detector for name, item in self.detectors.items()}, batch_size=batch_size),
            detectors={name: copy.deepcopy(item.detector) for name, item in self.detectors.items()},
            medium=copy.deepcopy(self._adjoint.medium),
            source=copy.deepcopy(self._adjoint.source),
            labels=self._adjoint.labels.copy(),
        )

    @property
    def source_sampled_area(self) -> Quantity | None:
        """
        Return the sampled source footprint area, when available.

        Returns
        -------
        pint.Quantity or None
            Sampled area with physical units, or None for an infinite solution.
        """
        return cast(Quantity | None, self.diagnostics.get("source_quadrature_area"))

    @property
    def source_geometric_area(self) -> Quantity | None:
        """
        Return the exact source footprint area, when available.

        Returns
        -------
        pint.Quantity or None
            Geometric area with physical units, or None for an infinite solution.
        """
        return cast(Quantity | None, self.diagnostics.get("source_geometric_area"))

    @property
    def linear_relative_residual(self) -> float | None:
        """
        Return the relative linear-system residual, when available.

        Returns
        -------
        float or None
            Relative residual, or None for an analytical solution.
        """
        return cast(float | None, self.diagnostics.get("linear_relative_residual"))

    @property
    def minimum_fluence(self) -> Quantity | None:
        """
        Return the minimum nodal fluence, when recorded by the solver.

        Returns
        -------
        pint.Quantity or None
            Minimum fluence rate; negative values are not clipped.
        """
        return cast(Quantity | None, self.diagnostics.get("minimum_fluence"))

    def verify(
        self,
        *,
        balance_tolerance: float = 1e-6,
        residual_tolerance: float = 1e-8,
        area_tolerance: float = 0.02,
        reference: Mapping[str, Quantity] | None = None,
        relative_tolerance: float = 0.01,
        absolute_tolerance: Quantity | None = None,
    ) -> dict[str, bool | None]:
        """
        Check steady optical outputs without modifying signed data.

        Parameters
        ----------
        balance_tolerance : float
            Maximum absolute power imbalance divided by positive input power.
        residual_tolerance : float
            Maximum relative linear residual.
        area_tolerance : float
            Maximum relative footprint area error per detector.
        reference : mapping of str to pint.Quantity, optional
            Expected scalar collected powers by detector name.
        relative_tolerance : float
            Maximum fractional deviation relative to the reference magnitude.
        absolute_tolerance : pint.Quantity, optional
            Additional absolute power allowance, default zero watts.

        Returns
        -------
        dict of str to bool or None
            True for passing checks, False for failures and None for unavailable
            diagnostics. A pass cannot establish convergence or model accuracy.
        """
        allowance = 0.0 if absolute_tolerance is None else float(absolute_tolerance.to("W").magnitude)
        for limit in (balance_tolerance, residual_tolerance, area_tolerance, relative_tolerance, allowance):
            if not np.isfinite(limit) or limit < 0:
                raise ValueError("Tolerances must be finite and nonnegative.")

        values = (self.fluence.quadratic[1] if self.fluence.quadratic is not None else self.fluence.values).magnitude
        residual = self.linear_relative_residual
        checks: dict[str, bool | None] = {
            "Finite fluence": bool(np.size(values) and np.isfinite(values).all()),
            "Nonnegative fluence": bool(np.size(values) and np.all(values >= 0)),
            "Linear residual": None if residual is None else bool(0 <= residual <= residual_tolerance),
            "Power balance": None,
        }

        balance = self.energy_balance
        if {"incoming_power", "absorbed_power", "escaping_power"} <= balance.keys():
            incoming = float(balance["incoming_power"].to("W").magnitude)
            absorbed = float(balance["absorbed_power"].to("W").magnitude)
            escaping = float(balance["escaping_power"].to("W").magnitude)
            checks["Power balance"] = bool(np.isfinite(incoming) and incoming > 0 and abs(incoming - absorbed - escaping) <= balance_tolerance * incoming)

        for name, measurement in self.detectors.items():
            ratio = (measurement.sampled_area / measurement.geometric_area).to("").magnitude
            power = measurement.collected_power.to("W").magnitude
            checks[f"{name} footprint"] = bool(abs(ratio - 1) <= area_tolerance)
            checks[f"{name} power"] = bool(np.isfinite(power) and power >= 0)

        for name, expected in (reference or {}).items():
            target = float(expected.to("W").magnitude)
            if not np.isfinite(target) or name not in self.detectors:
                raise ValueError(f"Provide a finite reference for a known detector, got {name}.")
            measured = float(self.detectors[name].collected_power.to("W").magnitude)
            checks[f"{name} reference"] = abs(measured - target) <= allowance + relative_tolerance * abs(target)

        return checks

    def summary(self, *, convergence: MomentRT.results.DetectorConvergenceResult | None = None) -> str:
        """
        Format detector powers, sampling, energy balance, and diagnostics.

        Parameters
        ----------
        convergence : DetectorConvergenceResult or None, optional
            Separately supplied convergence study to summarize. The caller must
            verify it applies to this result; None means none was supplied.
            Default is None.

        Returns
        -------
        str
            Human-readable result summary with the stored physical units.
        """
        lines = ["Transport result"]

        transport = self.fluence.metadata.get("transport")

        if transport is not None:
            lines.append(f"Model: {transport}")

        wavelength = self.fluence.metadata.get("wavelength")

        if isinstance(wavelength, Quantity):
            lines.append(f"Wavelength: {wavelength:~P}")

        lines.append(f"Mesh shape: {self.fluence.mesh.shape}")

        if convergence is None:
            lines.append("Convergence study: not supplied; convergence is not established.")
        else:
            lines.append(f"Supplied convergence study: {'converged' if convergence.converged else 'not converged'}; recommended mesh: {convergence.recommended_shape}. Verify that the study applies to this result.")

        for name, measurement in self.detectors.items():
            lines.append(f"Detector {name}: {measurement.collected_power:~P} (sampled area {measurement.sampled_area:~P}; geometric area {measurement.geometric_area:~P})")

            if measurement.minimum_escaping_irradiance.magnitude < 0:
                lines.append(f"Warning: detector {name} samples negative escaping irradiance.")

            area_error = abs((measurement.sampled_area / measurement.geometric_area).to("").magnitude - 1)

            if area_error > 0.02:
                lines.append(f"Warning: detector {name} sampled area differs from geometric area by {area_error:.1%}.")

        if self.source_sampled_area is not None and self.source_geometric_area is not None:
            lines.append(f"Source sampled area: {self.source_sampled_area:~P}; geometric area: {self.source_geometric_area:~P}")

            area_error = abs((self.source_sampled_area / self.source_geometric_area).to("").magnitude - 1)

            if area_error > 0.02:
                lines.append(f"Warning: source sampled area differs from geometric area by {area_error:.1%}.")

        for name, power in self.energy_balance.items():
            lines.append(f"{name.replace('_', ' ').capitalize()}: {power:~P}")

        if self.linear_relative_residual is not None:
            lines.append(f"Linear relative residual: {self.linear_relative_residual:.3g}")

        if self.minimum_fluence is not None and self.minimum_fluence.magnitude < 0:
            lines.append(f"Warning: minimum fluence is negative: {self.minimum_fluence:~P}")

        return "\n".join(lines)

    @property
    def detector_power(self) -> dict[str, Quantity]:
        """
        Return collected powers keyed by detector name.

        Returns
        -------
        dict of str to pint.Quantity
            Collected optical powers keyed by detector name.
        """

        return {name: measurement.collected_power for name, measurement in self.detectors.items()}

    def export_vtk(self, *, path: str | Path) -> Path:
        """
        Export the tetrahedral mesh, nodal fluence and cell flux for ParaView.

        Parameters
        ----------
        path : str or Path
            Destination legacy ASCII .vtk file.

        Returns
        -------
        Path
            Written file with positions in metres and fields in W/m².
        """
        target = Path(path)
        if target.suffix.lower() != ".vtk" or self.flux is None:
            raise ValueError("Use a .vtk filename and finite FEM solution.")
        mesh = self.fluence.mesh
        nodes = mesh.points.to("m").magnitude.reshape(-1, 3)
        cells = mesh.tetrahedra if isinstance(mesh, MomentRT.mesh.TetrahedralMesh) else MomentRT.fem.tetrahedralize(mesh=mesh)
        flux = self.flux.values.to("W/m**2").magnitude
        if flux.shape != (len(cells), 3):
            raise ValueError("Expected one current per tetrahedron.")
        with target.open("w", encoding="ascii") as stream:
            stream.write("# vtk DataFile Version 3.0\nMomentRT SI\nASCII\nDATASET UNSTRUCTURED_GRID\n")
            stream.write(f"POINTS {len(nodes)} double\n")
            np.savetxt(stream, nodes)
            stream.write(f"CELLS {len(cells)} {5 * len(cells)}\n")
            np.savetxt(stream, np.column_stack((np.full(len(cells), 4), cells)), fmt="%d")
            stream.write(f"CELL_TYPES {len(cells)}\n" + "10\n" * len(cells))
            stream.write(f"POINT_DATA {len(nodes)}\nSCALARS fluence_W_m2 double 1\nLOOKUP_TABLE default\n")
            np.savetxt(stream, self.fluence.values.to("W/m**2").magnitude.ravel())
            stream.write(f"CELL_DATA {len(cells)}\nVECTORS flux_W_m2 double\n")
            np.savetxt(stream, flux)
        return target
