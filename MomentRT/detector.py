"""Contact detection using angular boundary traces or Lambertian escape."""

from __future__ import annotations
import copy
from collections.abc import Mapping
from typing import Any
import numpy as np
import TypedUnit
from numpy.typing import ArrayLike, NDArray
from pint import Quantity
import MomentRT
from MomentRT._fiber import Cone


class DetectorResolutionError(ValueError):
    """No boundary quadrature point samples the detector aperture."""


class NegativeDetectorPowerError(ValueError):
    """The integrated aperture power is negative beyond floating-point roundoff."""

    def __init__(self, *, detector: SurfaceDetector, power: Quantity, sampled_area: Quantity) -> None:
        """Record the signed accepted power and resolved quadrature area."""
        self.power = power
        self.sampled_area = sampled_area
        message = f"Detector {detector.name!r} on {detector.face} has negative collected power ({power.to('W'):~P}). Inspect the signed boundary field for this aperture."
        if detector._cone is not None:
            message += " Truncated angular moments can predict negative radiance, especially near the launch. Check spatial convergence and compare with photon transport before interpreting this channel."
        super().__init__(message)


class DetectorResponsivity:
    """
    Tabulated detector responsivity with linear interpolation and no extrapolation.

    Parameters
    ----------
    wavelengths : pint.Quantity
        Strictly increasing positive vacuum wavelengths, shape (n,), n >= 2.
    responsivity : pint.Quantity
        Nonnegative electrical responsivity, shape (n,), with A / W units.
        It describes a linear detector without saturation or electronics gain.
    """

    def __init__(self, *, wavelengths: Quantity, responsivity: Quantity) -> None:
        """
        Validate and snapshot the electrical responsivity table.

        Parameters
        ----------
        wavelengths : pint.Quantity
            Increasing positive vacuum wavelengths, shape (n,), n >= 2.
        responsivity : pint.Quantity
            Nonnegative electrical responsivity, shape (n,), with A / W units.
        """
        TypedUnit.validate_quantity(
            registry=MomentRT.units.ureg,
            value=wavelengths,
            unit="m",
            name="wavelengths",
            positive=True,
        )
        if wavelengths.ndim != 1 or len(wavelengths) < 2:
            raise ValueError("wavelengths must be a vector of at least two samples.")
        if np.any(np.diff(wavelengths.to("m").magnitude) <= 0):
            raise ValueError("wavelengths must be strictly increasing.")
        TypedUnit.validate_quantity(
            registry=MomentRT.units.ureg,
            value=responsivity,
            unit="A/W",
            name="responsivity",
            shape=wavelengths.shape,
            nonnegative=True,
        )
        self.wavelengths = wavelengths.copy()
        self.responsivity = responsivity.copy()

    def at(self, *, wavelength: Quantity) -> Quantity:
        """
        Interpolate responsivity within the supplied wavelength interval.

        Parameters
        ----------
        wavelength : pint.Quantity
            Positive scalar or array of vacuum wavelengths with length units.

        Returns
        -------
        pint.Quantity
            Responsivity with A / W units, matching the input shape.

        Raises
        ------
        ValueError
            If any wavelength lies outside the tabulated interval.
        """
        TypedUnit.validate_quantity(
            registry=MomentRT.units.ureg,
            value=wavelength,
            unit="m",
            name="wavelength",
            positive=True,
        )
        requested = wavelength.to("m").magnitude
        grid = self.wavelengths.to("m").magnitude
        tolerance = 8 * np.finfo(float).eps * max(abs(grid[0]), abs(grid[-1]))
        if np.any(requested < grid[0] - tolerance) or np.any(requested > grid[-1] + tolerance):
            raise ValueError("Detector responsivity wavelength is outside its table.")
        # Allow endpoint unit-conversion roundoff without physical extrapolation.
        requested = np.clip(requested, grid[0], grid[-1])
        return (
            np.interp(
                requested,
                grid,
                self.responsivity.to("A/W").magnitude,
            )
            * MomentRT.units.ureg.ampere
            / MomentRT.units.ureg.watt
        )

    def plot(
        self,
        *,
        wavelength_unit: str = "nm",
        responsivity_unit: str = "A/W",
        show: bool = True,
    ) -> MomentRT.plotting.Figure:
        """
        Plot the tabulated linear electrical response.

        Parameters
        ----------
        wavelength_unit : str, optional
            Display length unit. Default is 'nm'.
        responsivity_unit : str, optional
            Display electrical response unit. Default is 'A/W'.
        show : bool, optional
            Display the composable figure immediately. Default is True.

        Returns
        -------
        plotly.graph_objects.Figure
            Response curve with physical wavelength and responsivity labels.
        """
        figure = MomentRT.plotting.go.Figure(
            data=[
                MomentRT.plotting.go.Scatter(
                    x=self.wavelengths.to(wavelength_unit).magnitude,
                    y=self.responsivity.to(responsivity_unit).magnitude,
                    mode="lines+markers",
                    name="Detector responsivity",
                )
            ],
        )
        figure.update_layout(
            title="Detector spectral responsivity",
            xaxis_title=f"Vacuum wavelength ({wavelength_unit})",
            yaxis_title=f"Responsivity ({responsivity_unit})",
        )
        if show:
            figure.show()
        return figure


class SurfaceDetector:
    """
    Circular aperture in a sample face with a cone of accepted outgoing rays.

    collection_axis points along collected ray propagation, out of the sample.
    The aperture lies in the configured face even when the collection axis is
    tilted. acceptance_angle is the cone half-angle, with explicit angular units.
    Fiber contacts integrate available outgoing angular moments. P1 uses a
    Lambertian estimate. The passive contact leaves transport boundaries unchanged.

    Parameters
    ----------
    face : {'x_min', 'x_max', 'y_min', 'y_max', 'z_min', 'z_max'}
        Axis-aligned sample face; min and max refer to outward boundaries.
    position : pint.Quantity
        Absolute Cartesian position, shape (3,), with length units.
    radius : pint.Quantity
        Positive scalar radius with length units.
    collection_axis : array_like of float, shape (3,)
        Nonzero dimensionless direction along accepted outgoing rays.
        It is normalized internally and must point into the outward hemisphere.
    acceptance_angle : pint.Quantity
        Acceptance-cone half-angle, from 0 to 90 degrees, with angular units.
    responsivity : DetectorResponsivity or None, optional
        Linear spectral electrical response in A / W. None reports optical
        power without photocurrent. Default is None.
    name : str, optional
        Legend label. Default is ``"Surface detector"``.
    color : str, optional
        Plotly-compatible color. Default is ``"royalblue"``.

    Notes
    -----
    For Lambertian radiance without interface losses and a cone wholly
    inside the outward hemisphere, the accepted fraction is
    cos(tilt) * sin(acceptance_angle)**2.
    """

    def __init__(
        self,
        *,
        face: MomentRT.boundary.Face,
        position: Quantity,
        radius: Quantity,
        collection_axis: ArrayLike,
        acceptance_angle: Quantity,
        responsivity: DetectorResponsivity | None = None,
        name: str = "Surface detector",
        color: str = "royalblue",
    ) -> None:
        """
        Initialize the SurfaceDetector configuration.

        Parameters
        ----------
        face : {'x_min', 'x_max', 'y_min', 'y_max', 'z_min', 'z_max'}
            Axis-aligned sample face; min and max refer to outward boundaries.
        position : pint.Quantity
            Absolute Cartesian position, shape (3,), with length units.
        radius : pint.Quantity
            Positive scalar radius with length units.
        collection_axis : array_like of float, shape (3,)
            Nonzero dimensionless direction along accepted outgoing rays.
            It is normalized internally and must point into the outward hemisphere.
        acceptance_angle : pint.Quantity
            Acceptance-cone half-angle, from 0 to 90 degrees, with angular units.
        responsivity : DetectorResponsivity or None, optional
            Linear spectral electrical response in A / W. None reports optical
            power without photocurrent. Default is None.
        name : str, optional
            Nonempty legend label.
        color : str, optional
            Nonempty Plotly-compatible color string.
        """

        if face not in MomentRT.boundary.FACES:
            raise ValueError(f"face must be one of {MomentRT.boundary.FACES}.")

        TypedUnit.validate_quantity(
            registry=MomentRT.units.ureg,
            value=position,
            unit="m",
            name="position",
            shape=(3,),
        )

        TypedUnit.validate_quantity(
            registry=MomentRT.units.ureg,
            value=radius,
            unit="m",
            name="radius",
            shape=(),
            positive=True,
        )

        TypedUnit.validate_quantity(
            registry=MomentRT.units.ureg,
            value=acceptance_angle,
            unit="radian",
            name="acceptance_angle",
            shape=(),
            nonnegative=True,
        )

        if acceptance_angle.to("radian").magnitude > np.pi / 2:
            raise ValueError("acceptance_angle must be at most 90 degrees.")

        TypedUnit.validate_annotation(
            collection_axis,
            annotation=TypedUnit.NoUnit[TypedUnit.Vector[3], TypedUnit.Finite],
            name="collection_axis",
        )

        direction = np.asarray(collection_axis)

        if direction.shape != (3,) or direction.dtype.kind not in "iuf" or not np.all(np.isfinite(direction)):
            raise ValueError("collection_axis must contain three finite plain numbers.")

        magnitude = np.linalg.norm(direction)

        if not np.isfinite(magnitude) or magnitude == 0:
            raise ValueError("collection_axis must be nonzero and finite.")

        direction = direction / magnitude

        normal = np.zeros(3)

        normal["xyz".index(face[0])] = -1 if face.endswith("min") else 1

        if np.dot(direction, normal) <= 0:
            raise ValueError("collection_axis must point into the outward hemisphere.")

        if not isinstance(name, str) or not name.strip():
            raise ValueError("name must be a nonempty string.")

        if not isinstance(color, str) or not color.strip():
            raise ValueError("color must be a nonempty Plotly color string.")

        if responsivity is not None and not isinstance(responsivity, DetectorResponsivity):
            raise TypeError("responsivity must be a DetectorResponsivity object.")

        self.responsivity = responsivity

        self.face = face

        self.position = position.copy()

        self.radius = radius.copy()

        self._cone: Cone | None = None
        self.collection_axis = direction.copy()

        self.acceptance_angle = acceptance_angle.copy()

        self.name = name

        self.color = color

    @classmethod
    def on_face(
        cls,
        *,
        sample: MomentRT.medium.StructuredMedium,
        face: MomentRT.boundary.Face,
        coordinates: Quantity | Mapping[str, Quantity],
        radius: Quantity,
        acceptance_angle: Quantity | None = None,
        orientation: str = "outward_normal",
        acceptance: str | None = None,
        responsivity: DetectorResponsivity | None = None,
        name: str = "Surface detector",
        color: str = "royalblue",
    ) -> SurfaceDetector:
        """
        Place an outward-facing detector using absolute in-plane coordinates.

        Parameters
        ----------
        sample : StructuredMedium
            Physical sample used to determine the face position.
        face : str
            Cartesian face name, such as ``z_min``.
        coordinates : pint.Quantity or mapping of str to pint.Quantity
            Absolute in-plane lengths as a pair in Cartesian order or a mapping
            keyed by both in-plane axes (for example, x and z on a y face).
        radius : pint.Quantity
            Positive aperture radius with length units.
        acceptance_angle : pint.Quantity or None, optional
            Cone half-angle from zero to 90 degrees. Supply this or acceptance.
            Default is None.
        orientation : {'outward_normal'}, optional
            Select the outward face normal as the collection axis by default.
            Use the main constructor for a tilted collection axis.
        acceptance : {'full_hemisphere'} or None, optional
            Explicitly collect the complete outward hemisphere. Supply this or
            acceptance_angle. Default is None.
        responsivity : DetectorResponsivity or None, optional
            Linear spectral electrical response in A / W. None reports optical
            power without photocurrent. Default is None.
        name : str, optional
            Legend label. Default is ``"Surface detector"``.
        color : str, optional
            Plotly-compatible color. Default is ``"royalblue"``.

        Returns
        -------
        SurfaceDetector
            Detector with the derived 3D position and collection axis recorded.
        """
        if orientation != "outward_normal":
            raise ValueError("orientation must be 'outward_normal'.")

        if acceptance is not None:
            if acceptance != "full_hemisphere":
                raise ValueError("acceptance must be 'full_hemisphere'.")
            if acceptance_angle is not None:
                raise ValueError("Supply acceptance or acceptance_angle exclusively.")
            acceptance_angle = 90 * MomentRT.units.ureg.degree
        elif acceptance_angle is None:
            raise ValueError("Supply acceptance or acceptance_angle.")

        position = MomentRT._face_geometry.face_position(sample=sample, face=face, coordinates=coordinates)

        axis = np.zeros(3)

        axis["xyz".index(face[0])] = -1 if face.endswith("min") else 1

        detector = cls(
            face=face,
            position=position,
            radius=radius,
            collection_axis=axis,
            acceptance_angle=acceptance_angle,
            responsivity=responsivity,
            name=name,
            color=color,
        )

        detector._validate_sample(sample_origin=sample.origin, sample_size=sample.size)

        return detector

    @classmethod
    def fiber_on_face(
        cls,
        *,
        sample: MomentRT.medium.StructuredMedium,
        face: MomentRT.boundary.Face,
        coordinates: Quantity,
        core_diameter: Quantity,
        numerical_aperture: float,
        coupling_index: float,
        core_index: float | None = None,
        collection_axis: ArrayLike | None = None,
        name: str = "Collection fiber",
    ) -> SurfaceDetector:
        """
        Place a collection fiber with a sample-side acceptance cone.

        Parameters
        ----------
        sample : StructuredMedium
            Finite medium defining the contact plane.
        face : str
            Sample face carrying the fiber.
        coordinates : pint.Quantity
            Two absolute in-plane coordinates in length units.
        core_diameter : pint.Quantity
            Positive active diameter in length units.
        numerical_aperture : float
            Positive dimensionless fiber NA, at most the coupling index.
        coupling_index : float
            Positive index immediately outside the fiber.
        core_index : float, optional
            Enable unpolarized transmission from the sample into this core.
        collection_axis : array_like, optional
            Three outward Cartesian components. Defaults to the face normal.
        name : str, optional
            Display label. Default is Collection fiber.

        Returns
        -------
        SurfaceDetector
            Integrates the outgoing moments where available, with Lambertian fallback for P1.
        """
        MomentRT._face_geometry.validate_fiber_cone(numerical_aperture=numerical_aperture, coupling_index=coupling_index)
        cone = Cone.integrate(face=face, extent=(numerical_aperture / coupling_index) ** 2, index=coupling_index, core_index=core_index, axis=collection_axis)
        detector = cls.on_face(sample=sample, face=face, coordinates=coordinates, radius=core_diameter / 2, acceptance_angle=np.arcsin(numerical_aperture / coupling_index) * MomentRT.units.ureg.radian, name=name)
        detector.collection_axis = cone.axis.copy()
        detector._cone = cone
        return detector

    @classmethod
    def full_hemisphere_on_face(
        cls,
        *,
        sample: MomentRT.medium.StructuredMedium,
        face: MomentRT.boundary.Face,
        coordinates: Quantity | Mapping[str, Quantity],
        radius: Quantity,
        responsivity: DetectorResponsivity | None = None,
        name: str = "Surface detector",
        color: str = "royalblue",
    ) -> SurfaceDetector:
        """
        Collect all escaping irradiance across a circular contact aperture.

        Parameters
        ----------
        sample : StructuredMedium
            Physical sample used to determine and validate the face position.
        face : {'x_min', 'x_max', 'y_min', 'y_max', 'z_min', 'z_max'}
            Axis-aligned sample face.
        coordinates : pint.Quantity or mapping of str to pint.Quantity
            Absolute in-plane lengths as a pair in Cartesian order or a mapping
            keyed by both in-plane axes (for example, x and z on a y face).
        radius : pint.Quantity
            Positive aperture radius with length units.
        responsivity : DetectorResponsivity or None, optional
            Linear spectral electrical response in A / W. None reports optical
            power without photocurrent. Default is None.
        name : str, optional
            Legend label. Default is ``"Surface detector"``.
        color : str, optional
            Plotly-compatible color. Default is ``"royalblue"``.

        Returns
        -------
        SurfaceDetector
            A detector with outward-normal axis and 90-degree acceptance half-angle.

        Notes
        -----
        This ideal contact measurement accepts the entire outward hemisphere.
        It does not model external optics or change the transport boundary.
        """
        return cls.on_face(
            sample=sample,
            face=face,
            coordinates=coordinates,
            radius=radius,
            acceptance="full_hemisphere",
            responsivity=responsivity,
            name=name,
            color=color,
        )

    @property
    def angular_fraction(self) -> float:
        """
        Fraction of Lambertian escaping irradiance inside the acceptance cone.

        Returns
        -------
        float
            Accepted fraction in [0, 1] under Lambertian escaping radiance.
        """

        axis = "xyz".index(self.face[0])

        if self._cone is not None and self._cone.interface is not None:
            return float(self._cone.weights.sum() / np.pi)
        cosine_tilt = self.collection_axis[axis] * (-1 if self.face.endswith("min") else 1)

        half_angle = float(self.acceptance_angle.to("radian").magnitude)

        tilt = np.arccos(np.clip(cosine_tilt, 0, 1))

        if half_angle == 0:
            return 0.0

        if tilt + half_angle <= np.pi / 2:
            return float(cosine_tilt * np.sin(half_angle) ** 2)

        sine_tilt = np.sqrt(max(0.0, 1 - cosine_tilt**2))

        if sine_tilt < 1e-14:
            return float(np.sin(half_angle) ** 2)

        # Project the visible cone onto the face. The horizon cuts the
        # projected ellipse, leaving an elliptical arc and a unit circle arc.
        cosine_half = np.cos(half_angle)
        sine_half = np.sin(half_angle)
        horizon = np.arccos(np.clip(cosine_half / sine_tilt, 0, 1))
        arc = np.arccos(np.clip(-cosine_tilt * cosine_half / (sine_tilt * sine_half), -1, 0))
        chord = np.sqrt(max(0.0, sine_tilt**2 - cosine_half**2))
        fraction = (horizon + cosine_tilt * sine_half**2 * arc - cosine_half * chord) / np.pi

        return float(fraction)

    def _add_to_figure(self, *, figure: MomentRT.plotting.Figure, context: Mapping[str, Any]) -> None:
        """Append this instrument geometry to an existing figure in place.

        Parameters
        ----------
        figure : plotly.graph_objects.Figure
            Figure to modify in place.
        context : mapping of str to object
            Coordinate units, legend labels, and physical sample bounds.
        """

        go = MomentRT.plotting.go

        position = self.position.to(context["length_unit"]).magnitude

        radius = self.radius.to(context["length_unit"]).magnitude

        ring = MomentRT.plotting._circle_points(position=position, radius=radius, face=self.face)

        name = context["name"]

        figure.add_trace(
            go.Scatter3d(
                x=ring[:, 0],
                y=ring[:, 1],
                z=ring[:, 2],
                mode="lines",
                line={"color": self.color, "width": 5},
                name=name,
                legendgroup=context.get("legendgroup"),
            )
        )

        MomentRT.plotting._add_footprint_fill(
            figure=figure,
            position=position,
            ring=ring,
            color=self.color,
            legendgroup=context.get("legendgroup"),
        )

        MomentRT.plotting._add_direction_arrow(
            figure=figure,
            start=position,
            direction=self.collection_axis,
            length=2 * radius,
            color=self.color,
            label=f"Collection axis: {name}",
            legendgroup=context.get("legendgroup"),
        )

    def _validate_sample(self, *, sample_origin: Quantity, sample_size: Quantity) -> None:
        """Require the detector disk to lie completely on its configured face.

        Parameters
        ----------
        sample_origin : pint.Quantity
            Physical sample lower corner, shape (3,), with length units.
        sample_size : pint.Quantity
            Positive physical sample extents, shape (3,), with length units.
        """

        axis = "xyz".index(self.face[0])

        in_plane = [coordinate for coordinate in range(3) if coordinate != axis]

        lower = sample_origin.to("m").magnitude

        upper = lower + sample_size.to("m").magnitude

        position = self.position.to("m").magnitude

        radius = self.radius.to("m").magnitude

        face_coordinate = lower[axis] if self.face.endswith("min") else upper[axis]

        if not np.isclose(position[axis], face_coordinate, rtol=1e-12, atol=1e-15):
            raise ValueError("Detector position must lie on its configured sample face.")

        tolerance = 16 * np.finfo(float).eps * np.maximum(np.abs(lower), np.abs(upper))

        if np.any(position[in_plane] - radius < lower[in_plane] - tolerance[in_plane]) or np.any(position[in_plane] + radius > upper[in_plane] + tolerance[in_plane]):
            raise ValueError(
                MomentRT._face_geometry.disk_bounds_message(
                    face=self.face,
                    position=self.position,
                    radius=self.radius,
                    lower=sample_origin,
                    upper=sample_origin + sample_size,
                    label="detector aperture",
                )
            )

    def _sample_power(self, *, result: MomentRT.results.SimulationResult) -> tuple[NDArray[np.bool_], Quantity, Quantity, float]:
        """Return the aperture mask, sampled area, accepted power and angular fraction."""
        if self.face not in result.boundary_fields:
            raise ValueError("SurfaceDetector requires finite-sample boundary fields from Diffusion, SP3, or P3.")

        field = result.boundary_fields[self.face]

        self._validate_sample(
            sample_origin=field.sample_origin,
            sample_size=field.sample_size,
        )

        axis = "xyz".index(self.face[0])

        in_plane = [coordinate for coordinate in range(3) if coordinate != axis]

        position = self.position.to("m").magnitude

        radius = self.radius.to("m").magnitude

        displacement = field.positions.to("m").magnitude[..., in_plane] - position[in_plane]

        selected = np.linalg.norm(displacement, axis=-1) <= radius

        sampled_area = field.area_weights[selected].sum()

        if sampled_area.to("m^2").magnitude == 0:
            raise DetectorResolutionError("The mesh does not resolve the detector aperture; refine it.")

        fraction = self.angular_fraction

        if field._angular is not None and self._cone is not None:
            accepted = field._angular.accepted(cone=self._cone, fraction=fraction)
            contributions = accepted[selected] * (MomentRT.ureg.W / MomentRT.ureg.m**2) * field.area_weights[selected]
        else:
            contributions = field.escaping_irradiance[selected] * field.area_weights[selected] * fraction
        power = contributions.sum()
        if power.magnitude < 0:
            # Bound cancellation at the scale of this aperture, in its own units.
            tolerance = 8 * np.finfo(float).eps * abs(contributions).sum()
            if -power > tolerance:
                raise NegativeDetectorPowerError(detector=self, power=power, sampled_area=sampled_area)
            power = 0 * power.units

        return selected, sampled_area, power, fraction

    def measure(self, *, result: MomentRT.results.SimulationResult) -> MomentRT.results.DetectorResult:
        """
        Integrate the solved escaping field over the sampled disk aperture.

        Parameters
        ----------
        result : SimulationResult
            Finite-sample solution with escaping-irradiance boundary fields.

        Returns
        -------
        DetectorResult
            Collected power, sampled and exact areas, angular fraction, and
            minimum sampled irradiance. Quadrature area is not renormalized.

        Raises
        ------
        ValueError
            If boundary data are missing or the aperture does not fit on its face.
        DetectorResolutionError
            If no quadrature point samples the aperture; refine the mesh.
        NegativeDetectorPowerError
            If the integrated accepted power is negative beyond cancellation roundoff.
        """

        selected, sampled_area, power, fraction = self._sample_power(result=result)
        field = result.boundary_fields[self.face]

        photocurrent = None if self.responsivity is None else power * self.responsivity.at(wavelength=field.wavelength)

        measurement = MomentRT.results.DetectorResult(
            collected_power=power,
            photocurrent=photocurrent,
            sampled_area=sampled_area,
            geometric_area=np.pi * self.radius**2,
            angular_fraction=fraction,
            wavelength=field.wavelength,
            minimum_escaping_irradiance=field.escaping_irradiance[selected].min(),
            detector=copy.deepcopy(self),
        )
        if self._cone is not None and field._angular is not None:
            measurement.angular_model = "Even-parity boundary radiance"
        return measurement
