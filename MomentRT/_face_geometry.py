"""Shared internal geometry for positions and footprints on sample faces."""

from __future__ import annotations
from collections.abc import Mapping
import numpy as np
import TypedUnit
from pint import Quantity
import MomentRT


def validate_fiber_cone(*, numerical_aperture: float, coupling_index: float) -> None:
    """Check that the numerical aperture defines a real half-angle.

    Parameters
    ----------
    numerical_aperture : float
        Positive dimensionless numerical aperture.
    coupling_index : float
        Refractive index just outside the core, at least the numerical aperture.
    """
    for key, value in (("numerical_aperture", numerical_aperture), ("coupling_index", coupling_index)):
        TypedUnit.validate_annotation(value, annotation=TypedUnit.NoUnit[TypedUnit.Scalar, TypedUnit.Finite], name=key)
    if not 0 < numerical_aperture <= coupling_index:
        raise ValueError("Fiber numerical aperture must be positive and no greater than the coupling index.")


def face_position(
    *,
    sample: MomentRT.medium.StructuredMedium,
    face: MomentRT.boundary.Face,
    coordinates: Quantity | Mapping[str, Quantity],
) -> Quantity:
    """Convert absolute in-plane coordinates to a sample-face position.

    Parameters
    ----------
    sample : StructuredMedium
        Finite rectangular sample providing face bounds.
    face : Face
        Selected Cartesian sample face.
    coordinates : pint.Quantity or mapping of str to pint.Quantity
        Absolute in-plane lengths as a pair in Cartesian order or a mapping
        keyed by both in-plane axes (for example, x and z on a y face).

    Returns
    -------
    pint.Quantity
        Cartesian face position, shape (3,), in the coordinate units.
    """
    if not isinstance(sample, MomentRT.medium.StructuredMedium):
        raise TypeError("sample must be a StructuredMedium.")

    if face not in MomentRT.boundary.FACES:
        raise ValueError(f"face must be one of {MomentRT.boundary.FACES}.")

    if isinstance(coordinates, Mapping):
        axes = [axis_name for axis_name in "xyz" if axis_name != face[0]]
        if set(coordinates) != set(axes):
            raise ValueError(f"coordinates on {face} must have exactly the axes {axes}.")

        for axis_name in axes:
            TypedUnit.validate_quantity(
                registry=MomentRT.units.ureg,
                value=coordinates[axis_name],
                unit="m",
                name=f"coordinates[{axis_name!r}]",
                shape=(),
            )
        unit = coordinates[axes[0]].units
        values = [coordinates[key].to(unit).magnitude for key in axes]
        in_plane_coordinates: Quantity = MomentRT.ureg.Quantity(values, unit)
    else:
        in_plane_coordinates = coordinates

    TypedUnit.validate_quantity(
        registry=MomentRT.units.ureg,
        value=in_plane_coordinates,
        unit="m",
        name="coordinates",
        shape=(2,),
    )

    axis = "xyz".index(face[0])

    position = np.asarray(sample.origin.to(in_plane_coordinates.units).magnitude, dtype=float).copy()

    position[[i for i in range(3) if i != axis]] = in_plane_coordinates.magnitude

    if face.endswith("max"):
        position[axis] += sample.size.to(in_plane_coordinates.units).magnitude[axis]

    return position * in_plane_coordinates.units


def validate_face_disk(
    *,
    sample: MomentRT.medium.StructuredMedium,
    face: MomentRT.boundary.Face,
    position: Quantity,
    radius: Quantity,
) -> None:
    """Require a circular face footprint to fit within the sample.

    Parameters
    ----------
    sample : StructuredMedium
        Finite rectangular sample providing the face bounds.
    face : Face
        Selected Cartesian sample face.
    position : pint.Quantity
        Cartesian disk center, shape (3,), with length units.
    radius : pint.Quantity
        Scalar disk radius with length units.

    Raises
    ------
    ValueError
        If the disk extends outside the sample's in-plane face bounds.

    Notes
    -----
    This check concerns in-plane bounds only; callers validate the face,
    center, and radius and check placement on the face separately.
    """
    axis = "xyz".index(face[0])

    in_plane = [index for index in range(3) if index != axis]

    lower = sample.origin.to("m").magnitude

    upper = (sample.origin + sample.size).to("m").magnitude

    center = position.to("m").magnitude

    distance = radius.to("m").magnitude

    tolerance = 16 * np.finfo(float).eps * np.maximum(np.abs(lower), np.abs(upper))

    if np.any(center[in_plane] - distance < lower[in_plane] - tolerance[in_plane]) or np.any(center[in_plane] + distance > upper[in_plane] + tolerance[in_plane]):
        raise ValueError(
            disk_bounds_message(
                face=face,
                position=position,
                radius=radius,
                lower=sample.origin,
                upper=sample.origin + sample.size,
                label="circular footprint",
            )
        )


def disk_bounds_message(
    *,
    face: MomentRT.boundary.Face,
    position: Quantity,
    radius: Quantity,
    lower: Quantity,
    upper: Quantity,
    label: str,
) -> str:
    """Describe a footprint and the in-plane bounds it must fit within.

    Parameters
    ----------
    face : Face
        Selected Cartesian sample face.
    position : pint.Quantity
        Cartesian disk center, shape (3,), with length units.
    radius : pint.Quantity
        Scalar disk radius with length units.
    lower, upper : pint.Quantity
        Cartesian bounds, each shape (3,), with length units.
    label : str
        Description of the footprint used in the message.

    Returns
    -------
    str
        Error message containing face, center, radius, and in-plane bounds.
    """
    axes = [index for index in range(3) if index != "xyz".index(face[0])]

    unit = position.units

    bounds = ", ".join(f"{'xyz'[axis]}=[{lower[axis].to(unit):~P}, {upper[axis].to(unit):~P}]" for axis in axes)

    return f"The entire {label} must fit on its sample face {face}: center={position:~P}, radius={radius.to(unit):~P}; in-plane bounds: {bounds}."
