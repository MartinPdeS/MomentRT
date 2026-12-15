"""Multi-detector analysis of steady-state P1 solutions."""

from __future__ import annotations
from dataclasses import dataclass
from typing import Literal
import numpy as np
from numpy.typing import NDArray
from pint import Quantity
import MomentRT


@dataclass(kw_only=True)
class SensitivityStudy:
    """
    Compare detector adjoints and regional power derivatives on one solved mesh.

    Obtain this object with ``result.sensitivities()``. It does not retain
    the sparse factorization. Reusing the study avoids further solves.

    Parameters
    ----------
    sensitivities : dict of str to DetectorSensitivity
        One sensitivity per detector, in measurement order.
    detectors : dict of str to SurfaceDetector
        Matching detector snapshots in measurement order.
    medium : StructuredMedium
        Sample geometry at the time of the solve.
    source : UniformSurfaceSource
        Incident illumination geometry.
    labels : ndarray of int
        Material index for each tetrahedron, shape (T,). Zero denotes
        background and positive indices follow structure insertion order.
    """

    sensitivities: dict[str, MomentRT.results.DetectorSensitivity]
    detectors: dict[str, MomentRT.detector.SurfaceDetector]
    medium: MomentRT.medium.StructuredMedium
    source: MomentRT.source.UniformSurfaceSource
    labels: NDArray[np.int64]

    @property
    def region_names(self) -> tuple[str, ...]:
        """
        Return the column labels of the regional sensitivity matrix.

        Returns
        -------
        tuple of str
            Structure names in insertion order, preceded by Background
            only when at least one element belongs to the background.
        """
        names = tuple(region.name for region in self.medium.structures)
        return ("Background", *names) if np.any(self.labels == 0) else names

    def region_sensitivities(
        self,
        *,
        parameter: Literal["absorption", "reduced_scattering"] = "absorption",
    ) -> Quantity:
        """
        Sum fractional power loss derivatives by material region.

        Parameters
        ----------
        parameter : {'absorption', 'reduced_scattering'}, optional
            Coefficient increased uniformly in one region at a time.
            Default is absorption.

        Returns
        -------
        pint.Quantity
            Negative logarithmic power derivatives in metres, shape
            (detectors, regions). Rows follow detector order and columns
            follow region_names. Unresolved regions have zero contribution.

        Raises
        ------
        ValueError
            If the parameter is unknown or any baseline power is invalid.
        """
        if parameter not in ("absorption", "reduced_scattering"):
            raise ValueError("Choose absorption or reduced_scattering.")

        start = 0 if np.any(self.labels == 0) else 1
        rows = []
        for sensitivity in self.sensitivities.values():
            weights = sensitivity._relative_loss(parameter=parameter)
            sums = np.bincount(
                self.labels,
                weights=weights.to("m").magnitude,
                minlength=len(self.medium.structures) + 1,
            )
            rows.append(sums[start:])

        return np.asarray(rows) * MomentRT.units.ureg.meter

    def physiological_sensitivities(
        self,
        *,
        parameter: Literal["oxygen_saturation", "blood_volume_fraction", "hydration"],
    ) -> Quantity:
        """
        Compute negative log-power derivatives for perfused dermal regions.

        Parameters
        ----------
        parameter : str
            Oxygen saturation, blood volume fraction or hydration field name.
            Other parameters, scattering, geometry and illumination stay fixed.

        Returns
        -------
        pint.Quantity
            Dimensionless signed derivatives per unit fraction, shape
            (detectors, regions). Non-perfused materials contribute zero.
            Multiply by 0.01 for a one percentage point increase.

        Raises
        ------
        ValueError
            If the parameter is unknown or no region uses PerfusedDermis.
        """
        materials = [region.material for region in self.medium.structures]
        if self.medium.background is not None and np.any(self.labels == 0):
            materials.insert(0, self.medium.background)
        if not any(isinstance(material, MomentRT.materials.PerfusedDermis) for material in materials):
            raise ValueError("Physiological sensitivities require PerfusedDermis.")
        derivatives = np.zeros(len(materials))
        for column, material in enumerate(materials):
            if isinstance(material, MomentRT.materials.PerfusedDermis):
                coefficient = material.absorption_derivative(wavelength=self.source.wavelength, parameter=parameter)
                derivatives[column] = coefficient.to("1/m").magnitude
        return (self.region_sensitivities() * derivatives / MomentRT.units.ureg.m).to("dimensionless")

    def plot_regions(
        self,
        *,
        parameter: Literal["absorption", "reduced_scattering"] = "absorption",
        show: bool = True,
    ) -> MomentRT.plotting.Figure:
        """
        Compare regional sensitivities across detectors.

        Parameters
        ----------
        parameter : {'absorption', 'reduced_scattering'}, optional
            Optical coefficient to perturb. Default is absorption.
        show : bool, optional
            Display the plot immediately. Default is True.

        Returns
        -------
        plotly.graph_objects.Figure
            Grouped bars of negative log-power derivatives in mm.
        """
        return MomentRT.plotting.plot_sensitivity_regions(
            study=self, parameter=parameter, show=show
        )

    def plot_banana(
        self,
        *,
        levels: Quantity | None = None,
        layers: bool = True,
        show: bool = True,
    ) -> MomentRT.plotting.Figure:
        """
        Plot the spatial absorption sensitivity for each detector.

        Parameters
        ----------
        levels : pint.Quantity or None, optional
            Two increasing positive isosurface limits in inverse area.
            Default uses the 90th and 99th percentiles of positive cells
            across detectors. These limits affect the display only.
        layers : bool, optional
            Include independently toggleable layer surfaces. Default is True.
        show : bool, optional
            Display the plot immediately. Default is True.

        Returns
        -------
        plotly.graph_objects.Figure
            Cartesian cell densities in inverse square millimetres. Positive
            isosurfaces show where increased absorption reduces power. For
            x-aligned top contacts the ridge follows the peak of the central
            strip between contacts.
        """
        return MomentRT.plotting.plot_sensitivity_volume(
            study=self,
            view="absorption",
            levels=levels,
            layers=layers,
            show=show,
        )

    def plot_adjoint(
        self,
        *,
        layers: bool = True,
        show: bool = True,
    ) -> MomentRT.plotting.Figure:
        """
        Plot the detector importance on a common logarithmic scale.

        Parameters
        ----------
        layers : bool, optional
            Include independently toggleable layer surfaces. Default is True.
        show : bool, optional
            Display the plot immediately. Default is True.

        Returns
        -------
        plotly.graph_objects.Figure
            Dimensionless adjoints on a Cartesian mesh. All values must
            be positive. Use the individual field for a linear display
            or to resample a tetrahedral solution.
        """
        return MomentRT.plotting.plot_sensitivity_volume(
            study=self,
            view="adjoint",
            levels=None,
            layers=layers,
            show=show,
        )
