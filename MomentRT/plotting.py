"""Interactive Plotly figures for geometry and physical fields."""

from __future__ import annotations
from collections.abc import Iterable, Mapping
from html import escape
from itertools import permutations
from importlib.resources import files
from types import ModuleType
from typing import Any, Literal, cast
import contourpy
import numpy as np
import plotly.graph_objects as go
from numpy.typing import NDArray
from pint import Quantity
from plotly.colors import qualitative  # noqa: F401
from plotly.graph_objects import Figure, Mesh3d  # noqa: F401
from plotly.subplots import make_subplots  # noqa: F401
import MomentRT


def require_plotly() -> ModuleType:
    """Return the Plotly graph objects module.

    Returns
    -------
    module
        Plotly graph_objects module.
    """
    return go


class _SpatialFigure(go.Figure):
    """Attach camera-aware depth ordering to HTML plots of scalar levels."""

    def _depth_scripts(self, *, scripts: str | list[str] | None) -> list[str]:
        """Preserve caller-provided scripts when adding the depth handler."""
        result = [scripts] if isinstance(scripts, str) else list(scripts or [])
        if any(isinstance(trace.meta, dict) and trace.meta.get("momentrt_levels") for trace in self.data):
            script = files("MomentRT").joinpath("surface_depth.js").read_text(encoding="utf-8")
            result.insert(0, script)
        return result

    def write_html(self, *args: Any, **kwargs: Any) -> None:
        """Write interactive HTML with Plotly's standard export options."""
        if len(args) > 5:
            args = (*args[:5], self._depth_scripts(scripts=args[5]), *args[6:])
        else:
            kwargs["post_script"] = self._depth_scripts(scripts=kwargs.get("post_script"))
        super().write_html(*args, **kwargs)

    def to_html(self, *args: Any, **kwargs: Any) -> str:
        """Return interactive HTML with Plotly's standard export options."""
        if len(args) > 4:
            args = (*args[:4], self._depth_scripts(scripts=args[4]), *args[5:])
        else:
            kwargs["post_script"] = self._depth_scripts(scripts=kwargs.get("post_script"))
        return super().to_html(*args, **kwargs)

    def show(self, *args: Any, **kwargs: Any) -> None:
        """Show the figure with depth correction on HTML-capable renderers."""
        kwargs["post_script"] = self._depth_scripts(scripts=kwargs.get("post_script"))
        super().show(*args, **kwargs)


def make_figure(*, length_unit: str) -> MomentRT.plotting.Figure:
    """Create a 3D figure with labeled Cartesian coordinates.

    Parameters
    ----------
    length_unit : str
        Length unit used for displayed or exported coordinates.

    Returns
    -------
    plotly.graph_objects.Figure
        Empty three-dimensional figure with labeled Cartesian axes.
    """

    figure = _SpatialFigure()

    figure.update_layout(
        template="plotly_white",
        scene={
            "xaxis_title": f"x [{length_unit}]",
            "yaxis_title": f"y [{length_unit}]",
            "zaxis_title": f"z [{length_unit}]",
            "aspectmode": "data",
        },
        margin={"l": 0, "r": 0, "t": 40, "b": 0},
    )

    return figure


def plot_medium(
    *,
    medium: MomentRT.medium.HomogeneousMedium | MomentRT.medium.StructuredMedium,
    mesh: MomentRT.mesh.CartesianMesh,
    length_unit: str,
    show: bool,
) -> MomentRT.plotting.Figure:
    """Plot a homogeneous medium within its finite observation window.

    Parameters
    ----------
    medium : HomogeneousMedium or StructuredMedium
        Physical material configuration, compatible with the chosen solver.
    mesh : CartesianMesh
        Cartesian nodes used for sampling or finite-element discretization.
    length_unit : str
        Length unit used for displayed or exported coordinates.
    show : bool
        Whether to display the figure immediately. The figure is always returned.

    Returns
    -------
    plotly.graph_objects.Figure
        Homogeneous material shown within the observation window.
    """

    points = mesh.points.to(length_unit).magnitude

    lower = points[0, 0, 0]

    upper = points[-1, -1, -1]

    figure = make_figure(length_unit=length_unit)

    figure.add_trace(
        _box_surface(
            origin=lower,
            size=upper - lower,
            name="Observation window",
            color="lightsteelblue",
            opacity=0.15,
            hover="Observation window (infinite medium)<extra></extra>",
        )
    )

    figure.data[0].legendgroup = "momentrt-window"

    figure.add_trace(_box_outline(surface=figure.data[0]))

    if show:
        figure.show()

    return figure


def _add_overlays(
    *,
    figure: MomentRT.plotting.Figure,
    overlays: Iterable[object] | None,
    context: Mapping[str, Any],
) -> None:
    """Add each object's spatial traces using a shared plotting context.

    Parameters
    ----------
    figure : plotly.graph_objects.Figure
        Figure to modify in place.
    overlays : iterable of objects or None
        Meshes, sources, detectors, or layers implementing the plotting hook.
        Each object's name sets its legend label; drawable colors come from
        the object when available, otherwise from the overlay palette.
    context : mapping of str to object
        Coordinate units, legend labels, and physical sample bounds.
    """

    if overlays is None:
        return

    if isinstance(overlays, (str, bytes, Mapping)):
        raise TypeError("overlays must be an iterable of drawable objects.")

    try:
        entries: tuple[object, ...] = tuple(cast(Any, overlays))
    except TypeError as error:
        raise TypeError("overlays must be an iterable of drawable objects.") from error

    for item in entries:
        if not callable(getattr(item, "_add_to_figure", None)):
            raise TypeError("Each overlay must implement _add_to_figure(figure=..., context=...).")

    group_offset = len(figure.data)

    for number, item in enumerate(entries):
        name = getattr(item, "name", None)

        if not isinstance(name, str) or not name.strip():
            raise ValueError("Each overlay must have a nonempty name.")

        overlay_colors = ["#E5AD79", "#CB7582", "#EDCC71", "#65B3AD", "#7C93C3"]

        cast(Any, item)._add_to_figure(
            figure=figure,
            context={
                **context,
                "name": escape(name),
                "overlay_color": getattr(item, "color", None) or overlay_colors[number % len(overlay_colors)],
                "legendgroup": f"momentrt-overlay-{group_offset}-{number}",
            },
        )


def _circle_points(*, position: NDArray[np.float64], radius: float, face: MomentRT.boundary.Face) -> NDArray[np.float64]:
    """Build a display-coordinate circle in an axis-aligned face plane.

    Parameters
    ----------
    position : ndarray of float, shape (3,)
        Circle center in displayed coordinate units.
    radius : float
        Circle radius in displayed coordinate units.
    face : {'x_min', 'x_max', 'y_min', 'y_max', 'z_min', 'z_max'}
        Axis-aligned sample face; min and max refer to outward boundaries.

    Returns
    -------
    ndarray of float, shape (65, 3)
        Closed ring coordinates in the supplied display units.
    """
    angle = np.linspace(0, 2 * np.pi, 65)

    ring = np.repeat(position[None, :], len(angle), axis=0).astype(float)

    axes = [axis for axis in range(3) if axis != "xyz".index(face[0])]

    ring[:, axes[0]] += radius * np.cos(angle)

    ring[:, axes[1]] += radius * np.sin(angle)

    return ring


def _add_direction_arrow(
    *,
    figure: MomentRT.plotting.Figure,
    start: NDArray[np.float64],
    direction: NDArray[np.float64],
    length: float,
    color: str,
    label: str,
    legendgroup: str | None,
) -> None:
    """Add an arrow indicating a direction in display coordinates.

    Parameters
    ----------
    figure : plotly.graph_objects.Figure
        Figure to modify.
    start : ndarray of float, shape (3,)
        Arrow tail in display coordinates.
    direction : ndarray of float, shape (3,)
        Unit direction vector.
    length : float
        Arrow length in displayed coordinate units.
    color : str
        Plotly color for the arrow.
    label : str
        Description displayed on hover.
    legendgroup : str or None
        Group linking the arrow to its footprint.
    """
    tip = start + length * direction

    figure.add_trace(
        go.Scatter3d(
            x=[start[0], tip[0]],
            y=[start[1], tip[1]],
            z=[start[2], tip[2]],
            mode="lines",
            line={"color": color, "width": 5},
            hovertemplate=f"{label}<extra></extra>",
            legendgroup=legendgroup,
            showlegend=False,
        )
    )

    figure.add_trace(
        go.Cone(
            x=[tip[0]],
            y=[tip[1]],
            z=[tip[2]],
            u=[direction[0]],
            v=[direction[1]],
            w=[direction[2]],
            anchor="tip",
            sizemode="absolute",
            sizeref=0.3 * length,
            colorscale=[[0, color], [1, color]],
            showscale=False,
            hovertemplate=f"{label}<extra></extra>",
            legendgroup=legendgroup,
            showlegend=False,
        )
    )


def _add_footprint_fill(
    *,
    figure: MomentRT.plotting.Figure,
    position: NDArray[np.float64],
    ring: NDArray[np.float64],
    color: str,
    legendgroup: str | None,
) -> None:
    """Add a translucent circular footprint in display coordinates.

    Parameters
    ----------
    figure : plotly.graph_objects.Figure
        Figure to modify.
    position : ndarray of float, shape (3,)
        Disk center in displayed coordinate units.
    ring : ndarray of float, shape (N, 3)
        Closed circle in displayed coordinate units.
    color : str
        Plotly color for the footprint.
    legendgroup : str or None
        Group linking the fill to its outline.
    """
    vertices = np.vstack([position, ring])

    figure.add_trace(
        go.Mesh3d(
            x=vertices[:, 0],
            y=vertices[:, 1],
            z=vertices[:, 2],
            i=np.zeros(len(ring) - 1, dtype=int),
            j=np.arange(1, len(ring)),
            k=np.arange(2, len(ring) + 1),
            color=color,
            opacity=0.35,
            hoverinfo="skip",
            legendgroup=legendgroup,
            showlegend=False,
        )
    )


def plot_field(
    *,
    field: MomentRT.fields.ScalarField,
    view: Literal["volume", "isosurfaces", "slices"],
    scale: Literal["linear", "log"],
    length_unit: str,
    opacity: float | None,
    isosurface_count: int | None,
    show: bool,
    overlays: Iterable[object] | None = None,
) -> MomentRT.plotting.Figure:
    """Visualize a scalar field with physical hover values and spatial overlays.

    Parameters
    ----------
    field : ScalarField
        Nodal unit-bearing scalar values on a Cartesian mesh.
    view : {'volume', 'isosurfaces', 'slices'}
        Three-dimensional scalar-field rendering mode.
    scale : {'linear', 'log'}
        Display scaling. Logarithmic scaling requires strictly positive values.
    length_unit : str
        Length unit used for displayed or exported coordinates.
    opacity : float or None
        Initial surface opacity in [0, 1]. None selects the rendering default.
        Volume and isosurface views expose an interactive opacity slider.
    isosurface_count : int or None
        Positive number of iso levels for volume or isosurface rendering.
        Sets the initial number of iso levels. None uses 8 for volume and 6
        for isosurfaces. Both views include an interactive density slider;
        invalid for slices.
    show : bool
        Whether to display the figure immediately. The figure is always returned.
    overlays : iterable of objects or None, optional
        Meshes, sources, detectors, or layers implementing the plotting hook.
        Full-face sources and layers require finite-sample bounds.
        Default is None.

    Returns
    -------
    plotly.graph_objects.Figure
        Scalar-field visualization with physical hover values and optional overlays.
    """

    if view not in {"slices", "volume", "isosurfaces"}:
        raise ValueError("view must be slices, volume, or isosurfaces.")

    if scale not in {"linear", "log"}:
        raise ValueError("scale must be linear or log.")

    if opacity is not None and (not isinstance(opacity, (int, float, np.integer, np.floating)) or not 0 <= opacity <= 1):
        raise ValueError("opacity must be between zero and one.")

    if isosurface_count is not None and (isinstance(isosurface_count, (bool, np.bool_)) or not isinstance(isosurface_count, (int, np.integer)) or isosurface_count < 1):
        raise ValueError("isosurface_count must be a positive integer.")

    if view == "slices" and isosurface_count is not None:
        raise ValueError("isosurface_count applies only to volume and isosurfaces views.")

    raw = np.asarray(field.values.magnitude)

    if scale == "log" and np.any(raw <= 0):
        raise ValueError("Log display requires strictly positive values; no clipping is applied.")

    points = field.mesh.points.to(length_unit).magnitude

    # Only display coordinates are transformed; physical values remain intact.
    displayed = np.log10(raw) if scale == "log" else raw

    minimum = float(displayed.min())

    maximum = float(displayed.max())

    if minimum == maximum:
        maximum = minimum + max(abs(minimum), 1) * 1e-6

    colorbar: dict[str, Any] = {"title": {"text": f"{field.name} [{field.values.units:~}]"}}

    if scale == "log":
        ticks = np.linspace(minimum, maximum, 5)

        colorbar.update(tickvals=ticks, ticktext=[f"{10**tick:.3g}" for tick in ticks])

    figure = make_figure(length_unit=length_unit)

    title = f"{field.name} — {view} ({scale} scale)"

    if "display_interpolation" in field.metadata:
        title += " — interpolated display"

    figure.update_layout(
        title=title,
        scene_zaxis={"autorange": "reversed"},
    )

    common = {
        "colorscale": "Inferno",
        "colorbar": colorbar,
        "customdata": raw.ravel(),
        "hovertemplate": f"{field.name}: %{{customdata:.4g}} {field.values.units:~}<extra></extra>",
    }

    if view == "slices":
        for axis in range(3):
            selection: list[slice | int] = [slice(None)] * 3

            # Use an actual central grid plane; do not imply interpolation.
            selection[axis] = field.mesh.shape[axis] // 2

            plane_selection = tuple(selection)

            plane = points[plane_selection]

            options = {
                **common,
                "customdata": raw[plane_selection],
                "showscale": axis == 0,
            }

            figure.add_trace(
                go.Surface(
                    x=plane[..., 0],
                    y=plane[..., 1],
                    z=plane[..., 2],
                    surfacecolor=displayed[plane_selection],
                    cmin=minimum,
                    cmax=maximum,
                    name=f"{'xyz'[axis]} slice",
                    **options,
                )
            )
    else:
        trace = go.Volume if view == "volume" else go.Isosurface

        default_opacity = 0.12 if view == "volume" else 0.5

        display_opacity = default_opacity if opacity is None else opacity

        display_surface_count = (8 if view == "volume" else 6) if isosurface_count is None else isosurface_count

        figure.add_trace(
            trace(
                x=points[..., 0].ravel(),
                y=points[..., 1].ravel(),
                z=points[..., 2].ravel(),
                value=displayed.ravel(),
                isomin=minimum,
                isomax=maximum,
                opacity=display_opacity,
                surface_count=display_surface_count,
                caps={"x_show": False, "y_show": False, "z_show": False},
                surface_show=True,
                meta={"momentrt_levels": True},
                lighting={"ambient": 0.8, "diffuse": 0.45, "specular": 0, "fresnel": 0},
                showscale=display_opacity > 0,
                **common,
            )
        )

        density_values = [1, 2, 4, 6, 8, 12, 16, 24]

        if display_surface_count not in density_values:
            density_values.append(display_surface_count)

        density_values.sort()

        # Browser-only figures have no Python callback. Precompute one line
        # trace per density so changing levels never resends the 3D field.
        outline_counts = []
        if displayed.min() != displayed.max():
            peak = np.unravel_index(displayed.argmax(), displayed.shape)
            boundary_planes = []
            interior_planes = []

            for axis in range(3):
                horizontal, vertical = [index for index in range(3) if index != axis]

                for offset in sorted({0, displayed.shape[axis] - 1, int(peak[axis])}):
                    plane = points.take(offset, axis=axis)
                    generator = contourpy.contour_generator(
                        x=plane[..., horizontal],
                        y=plane[..., vertical],
                        z=displayed.take(offset, axis=axis),
                        name="serial",
                        line_type="Separate",
                    )
                    section = (generator, axis, plane[0, 0, axis])
                    if offset in (0, displayed.shape[axis] - 1):
                        boundary_planes.append(section)
                    else:
                        interior_planes.append(section)

            for count in density_values:
                # Match Plotly's equally spaced levels in display coordinates.
                levels = np.linspace(minimum, maximum, count)[1:-1]
                if count == 1:
                    levels = np.array([(minimum + maximum) / 2])

                paths: list[NDArray[np.float64]] = []
                for level in levels:
                    # Closed shells have no boundary intersections. Trace them
                    # on the three grid planes through the field maximum.
                    for planes in (boundary_planes, interior_planes):
                        previous = len(paths)
                        for generator, axis, coordinate in planes:
                            lines = cast(list[NDArray[np.float64]], generator.lines(level))
                            for line in lines:
                                paths.append(np.insert(line, axis, coordinate, axis=1))
                                paths.append(np.full((1, 3), np.nan))
                        if len(paths) > previous:
                            break

                if paths:
                    coordinates = np.vstack(paths)
                    outline_counts.append(count)
                    figure.add_trace(
                        go.Scatter3d(
                            x=coordinates[:, 0],
                            y=coordinates[:, 1],
                            z=coordinates[:, 2],
                            mode="lines",
                            name=f"{field.name} outlines",
                            visible=count == display_surface_count,
                            opacity=float(display_opacity > 0),
                            line={"color": "#25384d", "width": 2},
                            hoverinfo="skip",
                            showlegend=False,
                        )
                    )

        field_indices = list(range(len(figure.data)))

        figure_sliders = [
            {
                "active": density_values.index(display_surface_count),
                "currentvalue": {
                    "font": {"size": 12},
                    "prefix": "Iso-surface density: ",
                },
                "font": {"size": 9},
                "len": 0.38,
                "minorticklen": 0,
                "pad": {"t": 12},
                "ticklen": 2,
                "x": 0.58,
                "y": 0,
                "steps": [
                    {
                        "label": str(value),
                        "method": "restyle",
                        "args": [
                            {
                                "surface.count": value,
                                "visible": [True, *(count == value for count in outline_counts)],
                            },
                            field_indices,
                        ],
                    }
                    for value in density_values
                ],
            }
        ]

        opacity_values = [step / 20 for step in range(21)]

        if display_opacity not in opacity_values:
            opacity_values.append(display_opacity)

        opacity_values.sort()

        active_index = opacity_values.index(display_opacity)

        figure_sliders.append(
            {
                "active": active_index,
                "currentvalue": {
                    "font": {"size": 12},
                    "prefix": "Surface opacity: ",
                },
                "font": {"size": 9},
                "len": 0.38,
                "minorticklen": 0,
                "pad": {"t": 12},
                "ticklen": 2,
                "x": 0.08,
                "y": 0,
                "steps": [
                    {
                        "label": (f"{value:.2f}" if np.isclose(value, display_opacity) or np.isclose(value * 4, round(value * 4)) else ""),
                        "method": "restyle",
                        "args": [
                            {
                                "opacity": [value] + [float(value > 0)] * len(outline_counts),
                                "showscale": [value > 0] + [False] * len(outline_counts),
                            },
                            field_indices,
                        ],
                    }
                    for value in opacity_values
                ],
            }
        )

        figure.update_layout(
            sliders=figure_sliders,
            scene_camera_eye={"x": 1.55, "y": 1.55, "z": 1.55},
            margin={"b": 65},
        )

    field_trace_count = len(figure.data)

    _add_overlays(
        figure=figure,
        overlays=overlays,
        context={
            "length_unit": length_unit,
            "sample_origin": field.metadata.get("sample_origin"),
            "sample_size": field.metadata.get("sample_size"),
        },
    )

    if len(figure.data) > field_trace_count:
        figure.update_layout(
            legend={
                "orientation": "h",
                "x": 0.02,
                "xanchor": "left",
                "y": 0.98,
                "yanchor": "top",
                "groupclick": "togglegroup",
            }
        )

    if show:
        figure.show()

    return figure


def _box_outline(*, surface: Mesh3d) -> go.Scatter3d:
    """
    Trace the twelve edges of a rectangular construction surface.

    Parameters
    ----------
    surface : plotly.graph_objects.Mesh3d
        The first eight vertices are the corners in Cartesian product order.

    Returns
    -------
    plotly.graph_objects.Scatter3d
        Disconnected edge segments sharing the surface legend entry.
    """

    vertices = np.column_stack((surface.x, surface.y, surface.z))

    # Each bit of a corner index selects one coordinate's lower or upper bound.
    pairs = [(corner, corner + bit) for corner in range(8) for bit in (1, 2, 4) if not corner & bit]

    segments = np.full((12, 3, 3), np.nan)

    segments[:, :2] = vertices[np.asarray(pairs)]

    points = segments.reshape(-1, 3)

    return go.Scatter3d(
        x=points[:, 0],
        y=points[:, 1],
        z=points[:, 2],
        mode="lines",
        line={"color": "#334155", "width": 2},
        name=f"{surface.name} outline",
        legendgroup=surface.legendgroup,
        showlegend=False,
        hoverinfo="skip",
    )


def _box_surface(
    *,
    origin: NDArray[np.float64],
    size: NDArray[np.float64],
    name: str,
    color: str,
    opacity: float,
    hover: str,
    later_bounds: Iterable[NDArray[np.float64]] = (),
) -> MomentRT.plotting.Mesh3d:
    """Create a triangulated axis-aligned box surface.

    Parameters
    ----------
    origin : ndarray of float, shape (3,)
        Box lower corner in displayed coordinate units.
    size : ndarray of float, shape (3,)
        Box full extents in displayed coordinate units.
    name : str
        Nonempty name identifying this object.
    color : str
        Plotly color for the construction surface.
    opacity : float
        Construction-surface opacity in [0, 1].
    hover : str
        Hover text for the construction surface.
    later_bounds : iterable of ndarray, optional
        Lower and upper corners of higher-priority boxes, each of shape
        (2, 3) in display units. They own any coplanar shared patches.

    Returns
    -------
    plotly.graph_objects.Mesh3d
        Triangulated box construction trace.
    """

    bounds = np.array([origin, origin + size])

    # Keep the original corners first for the outline, even on clipped faces.
    corners = [(x, y, z) for x in bounds[:, 0] for y in bounds[:, 1] for z in bounds[:, 2]]

    indices: dict[tuple[float, ...], int] = {corner: index for index, corner in enumerate(corners)}

    faces: list[list[int]] = []

    occluders = tuple(later_bounds)

    tolerance = 16 * np.finfo(float).eps * np.max(np.abs(bounds), axis=0)

    for axis in range(3):
        horizontal = (axis + 1) % 3
        vertical = (axis + 2) % 3

        for side, plane in enumerate(bounds[:, axis]):
            patches = [(*bounds[:, horizontal], *bounds[:, vertical])]

            for other in occluders:
                if np.min(np.abs(other[:, axis] - plane)) > tolerance[axis]:
                    continue

                # Subtract a coplanar rectangle as at most four disjoint strips.
                remaining = []

                for left, right, bottom, top in patches:
                    x0 = max(left, other[0, horizontal])
                    x1 = min(right, other[1, horizontal])
                    y0 = max(bottom, other[0, vertical])
                    y1 = min(top, other[1, vertical])

                    if x0 >= x1 or y0 >= y1:
                        remaining.append((left, right, bottom, top))
                        continue

                    if x0 - left > tolerance[horizontal]:
                        remaining.append((left, x0, bottom, top))
                    if right - x1 > tolerance[horizontal]:
                        remaining.append((x1, right, bottom, top))
                    if y0 - bottom > tolerance[vertical]:
                        remaining.append((x0, x1, bottom, y0))
                    if top - y1 > tolerance[vertical]:
                        remaining.append((x0, x1, y1, top))

                patches = remaining

            for left, right, bottom, top in patches:
                quad = []

                for x, y in ((left, bottom), (right, bottom), (right, top), (left, top)):
                    coordinates = [0.0, 0.0, 0.0]
                    coordinates[axis] = plane
                    coordinates[horizontal] = x
                    coordinates[vertical] = y
                    quad.append(indices.setdefault(tuple(coordinates), len(indices)))

                if side == 0:
                    quad.reverse()

                faces.extend((quad[:3], [quad[0], quad[2], quad[3]]))

    vertices = np.asarray(list(indices))

    triangles = np.asarray(faces, dtype=np.intp).reshape(-1, 3)

    return go.Mesh3d(
        x=vertices[:, 0],
        y=vertices[:, 1],
        z=vertices[:, 2],
        i=triangles[:, 0],
        j=triangles[:, 1],
        k=triangles[:, 2],
        name=name,
        color=color,
        opacity=opacity,
        flatshading=True,
        lighting={"ambient": 0.8, "diffuse": 0.45, "specular": 0, "fresnel": 0},
        showlegend=True,
        hovertemplate=hover,
    )


def plot_sample(
    *,
    sample: MomentRT.medium.StructuredMedium,
    length_unit: str,
    opacity: float | None,
    overlays: Iterable[object] | None,
    show: bool,
) -> MomentRT.plotting.Figure:
    """Render construction surfaces with stable colors and material hover labels.

    Parameters
    ----------
    sample : StructuredMedium
        Finite rectangular sample with an explicit background.
    length_unit : str
        Length unit used for displayed or exported coordinates.
    opacity : float or None
        Opacity in [0, 1] for all surfaces. None uses 0.08 for the sample
        boundary and 0.45 for structures.
    overlays : iterable of objects or None, optional
        Sources and detectors to draw on top of the sample geometry. Their
        ``name`` and ``color`` attributes set legend labels and plotting colors.
    show : bool
        Whether to display the figure immediately. The figure is always returned.

    Returns
    -------
    plotly.graph_objects.Figure
        Primitive construction surfaces; overlaps are not CSG subtraction.
    """

    if opacity is not None and (not isinstance(opacity, (int, float, np.integer, np.floating)) or not 0 <= opacity <= 1):
        raise ValueError("opacity must be between zero and one.")

    figure = make_figure(length_unit=length_unit)

    origin = np.asarray(sample.origin.to(length_unit).magnitude, dtype=float)

    size = np.asarray(sample.size.to(length_unit).magnitude, dtype=float)

    colors = ["#E5AD79", "#CB7582", "#EDCC71", "#65B3AD", "#7C93C3"]

    outlines = []

    regions = (None, *sample.structures)

    box_bounds = {0: np.array([origin, origin + size])}

    for index, structure in enumerate(sample.structures, start=1):
        if isinstance(structure, MomentRT.geometry.Box):
            lower = structure.origin.to(length_unit).magnitude
            upper = lower + structure.size.to(length_unit).magnitude
            box_bounds[index] = np.array([lower, upper])
        elif isinstance(structure, MomentRT.geometry.Layer):
            bounds = box_bounds[0].copy()
            bounds[0, 2] = structure.depth.to(length_unit).magnitude
            bounds[1, 2] = bounds[0, 2] + structure.thickness.to(length_unit).magnitude
            box_bounds[index] = bounds

    for region_number, region in enumerate(regions):
        default_opacity = 0.08 if region is None else 0.45

        surface_opacity = default_opacity if opacity is None else opacity

        material = cast(MomentRT.material.Material, sample.background) if region is None else region.material

        group = f"momentrt-region-{region_number}"

        name = "Background / sample extent" if region is None else region.name

        # User-supplied names are text, not HTML instructions.
        hover = f"{escape(name)}<br>Absorption: {material.absorption:~P}<br>Reduced scattering: {material.reduced_scattering:~P}<br>Refractive index: {material.refractive_index:g}<br>Priority: {region_number} (later replaces earlier)<extra></extra>"

        color = "#A7B5C8" if region is None else colors[(region_number - 1) % len(colors)]

        if region is None or isinstance(region, (MomentRT.geometry.Box, MomentRT.geometry.Layer)):
            lower, upper = box_bounds[region_number]

            figure.add_trace(
                _box_surface(
                    origin=lower,
                    size=upper - lower,
                    later_bounds=(bounds for index, bounds in box_bounds.items() if index > region_number),
                    name=name,
                    color=color,
                    opacity=surface_opacity,
                    hover=hover,
                )
            )

            surface = figure.data[-1]

            surface.legendgroup = group

            if surface_opacity > 0:
                outlines.append(_box_outline(surface=surface))
        else:
            azimuth, polar = np.meshgrid(np.linspace(0, 2 * np.pi, 49), np.linspace(0, np.pi, 25))

            center = region.center.to(length_unit).magnitude

            radius = region.radius.to(length_unit).magnitude

            figure.add_trace(
                go.Surface(
                    x=center[0] + radius * np.sin(polar) * np.cos(azimuth),
                    y=center[1] + radius * np.sin(polar) * np.sin(azimuth),
                    z=center[2] + radius * np.cos(polar),
                    colorscale=[[0, color], [1, color]],
                    lighting={"ambient": 0.8, "diffuse": 0.45, "specular": 0, "fresnel": 0},
                    showscale=False,
                    name=name,
                    opacity=surface_opacity,
                    legendgroup=group,
                    showlegend=True,
                    hovertemplate=hover,
                )
            )

            if surface_opacity > 0:
                faces: tuple[MomentRT.boundary.Face, ...] = ("x_min", "y_min", "z_min")

                rings: list[NDArray[np.float64]] = []

                for face in faces:
                    ring = _circle_points(
                        position=center,
                        radius=radius,
                        face=face,
                    )

                    rings.extend((ring, np.full((1, 3), np.nan)))

                points = np.vstack(rings)

                outlines.append(
                    go.Scatter3d(
                        x=points[:, 0],
                        y=points[:, 1],
                        z=points[:, 2],
                        mode="lines",
                        line={"color": "#334155", "width": 2},
                        name=f"{name} outline",
                        legendgroup=group,
                        showlegend=False,
                        hoverinfo="skip",
                    )
                )

    figure.add_traces(outlines)

    figure.update_layout(
        title="Sample geometry",
        scene_camera={"eye": {"x": 1.8, "y": 1.8, "z": 1.8}},
        scene_zaxis={"autorange": "reversed"},
        legend={"title": {"text": "Regions (later replaces earlier)"}},
    )

    _add_overlays(
        figure=figure,
        overlays=overlays,
        context={
            "length_unit": length_unit,
            "sample_origin": sample.origin,
            "sample_size": sample.size,
        },
    )

    if show:
        figure.show()

    return figure


def plot_section(
    *,
    section: MomentRT.sections.SampleSection,
    quantity: Literal["material", "absorption", "reduced_scattering", "refractive_index"],
    length_unit: str,
    value_unit: str | None,
    scale: Literal["linear", "log"],
    show: bool,
) -> MomentRT.plotting.Figure:
    """Plot resolved material or property samples with physical hover values.

    Parameters
    ----------
    section : SampleSection
        Resolved cell-center material and optical-property map.
    quantity : {'material', 'absorption', 'reduced_scattering', 'refractive_index'}
        Material labels or optical property to display.
    length_unit : str
        Length unit used for displayed or exported coordinates.
    value_unit : str or None
        Unit for displayed optical-property values; None uses stored SI units.
    scale : {'linear', 'log'}
        Display scaling. Logarithmic scaling requires strictly positive values.
    show : bool
        Whether to display the figure immediately. The figure is always returned.

    Returns
    -------
    plotly.graph_objects.Figure
        Resolved cross-section figure with depth increasing downwards.
    """

    if quantity not in ("material", *section.fields):
        raise ValueError("quantity must be material, absorption, reduced_scattering, or refractive_index.")

    if scale not in ("linear", "log"):
        raise ValueError("scale must be linear or log.")

    names = np.asarray([escape(name) for name in section.names])[section.labels]

    colorscale: str | list[list[object]]

    if quantity == "material":
        if scale != "linear" or value_unit is not None:
            raise ValueError("Material labels require a linear scale and no value_unit.")

        colors = ["#A7B5C8", "#E5AD79", "#CB7582", "#EDCC71", "#65B3AD", "#7C93C3"]

        count = len(section.names)

        colorscale = []

        for region in range(count):
            color = colors[region % len(colors)]

            colorscale.extend([[region / count, color], [(region + 1) / count, color]])

        values = section.labels

        colorbar = {
            "title": {"text": "Region"},
            "tickvals": list(range(count)),
            "ticktext": [escape(name) for name in section.names],
        }

        limits = {"zmin": -0.5, "zmax": count - 0.5}

        hover = "%{customdata}<extra></extra>"

        customdata = names
    else:
        physical = section.fields[quantity]

        if value_unit is not None:
            physical = physical.to(value_unit)

        raw = physical.magnitude

        if scale == "log" and np.any(raw <= 0):
            raise ValueError("Log display requires strictly positive values; no clipping is applied.")

        values = np.log10(raw) if scale == "log" else raw

        colorscale = "Inferno"

        colorbar = {"title": {"text": f"{quantity} [{physical.units:~}]"}}

        if scale == "log":
            ticks = np.linspace(values.min(), values.max(), 5)

            colorbar.update(tickvals=ticks, ticktext=[f"{10**tick:.3g}" for tick in ticks])

        limits = {}

        customdata = np.stack([names, raw.astype(object)], axis=-1)

        hover = f"%{{customdata[0]}}<br>{quantity}: %{{customdata[1]:.4g}} {physical.units:~}<extra></extra>"

    figure = go.Figure(
        go.Heatmap(
            x=section.horizontal.to(length_unit).magnitude,
            y=section.vertical.to(length_unit).magnitude,
            z=values,
            colorscale=colorscale,
            colorbar=colorbar,
            customdata=customdata,
            hovertemplate=hover,
            zsmooth=False,
            **limits,
        )
    )

    extent = section.extent.to(length_unit).magnitude

    vertical_range = extent[1, ::-1] if section.axes[1] == "z" else extent[1]

    figure.update_layout(
        template="plotly_white",
        title=f"{quantity} — {section.normal} = {section.position.to(length_unit):~P}",
        xaxis={"title": f"{section.axes[0]} [{length_unit}]", "range": extent[0]},
        yaxis={
            "title": f"{section.axes[1]} [{length_unit}]",
            "range": vertical_range,
            "scaleanchor": "x",
            "scaleratio": 1,
        },
    )

    if show:
        figure.show()

    return figure


def plot_sensitivity_regions(
    *,
    study: MomentRT.results.SensitivityStudy,
    parameter: Literal["absorption", "reduced_scattering"],
    show: bool,
) -> Figure:
    """Compare integrated fractional losses in sample regions."""
    values = study.region_sensitivities(parameter=parameter).to("mm").magnitude
    figure = go.Figure()
    for name, row in zip(study.region_names, values.T):
        figure.add_bar(
            name=escape(name),
            x=[escape(key) for key in study.detectors],
            y=row,
            hovertemplate="%{x} · %{y:.3f} mm<extra>%{fullData.name}</extra>",
        )
    coefficient = "μₐ" if parameter == "absorption" else "μₛ′"
    figure.update_layout(
        title=f"Regional {parameter.replace('_', ' ')} sensitivity",
        xaxis_title="Detector",
        xaxis_type="category",
        yaxis_title=f"−∂ ln P / ∂{coefficient} (mm)",
        barmode="group",
        template="plotly_white",
        colorway=["#e69b35", "#087f83", "#6154ab", *qualitative.Plotly],
        legend=dict(orientation="h", y=-0.2),
    )
    if show:
        figure.show()
    return figure


def _add_sensitivity_layers(*, figure: Figure, medium: MomentRT.medium.StructuredMedium) -> None:
    """Group each layer with its interface, independently of detector selection."""
    colors = ("#b97929", "#b94c6d", "#168a94")
    for index, layer in enumerate(medium.structures):
        if not isinstance(layer, MomentRT.geometry.Layer):
            continue
        color = colors[index % len(colors)]
        top = layer.depth.to("mm").magnitude
        bottom = (layer.depth + layer.thickness).to("mm").magnitude
        group = f"layer-{index}"
        layer._add_to_figure(
            figure=figure,
            context=dict(
                sample_origin=medium.origin,
                sample_size=medium.size,
                length_unit="mm",
                name=escape(layer.name),
                overlay_color=color,
            ),
        )
        surface = figure.data[-1]
        surface.update(
            legend="legend2",
            legendgroup=group,
            opacity=0.075,
            showlegend=False,
            hoverinfo="skip",
            hovertemplate=None,
        )
        left, right = min(surface.x), max(surface.x)
        front, back = min(surface.y), max(surface.y)
        figure.add_scatter3d(
            x=[left, right, right, left, left],
            y=[front, front, back, back, front],
            z=[top] * 5,
            line=dict(color=color, width=3),
            mode="lines",
            legend="legend2",
            legendgroup=group,
            name=f"{escape(layer.name)} · {top:g}–{bottom:g} mm",
            showlegend=True,
            hoverinfo="skip",
        )


def _add_sensitivity_ridge(
    *,
    figure: Figure,
    source: MomentRT.source.UniformSurfaceSource,
    detector: MomentRT.detector.SurfaceDetector,
    centers: list[NDArray[np.float64]],
    density: NDArray[np.float64],
) -> None:
    """Trace the peak of the nearest central y strip for x-aligned top contacts."""
    if not isinstance(source, MomentRT.source.SurfaceSource) or source.face != "z_min" or detector.face != "z_min":
        return
    sx, sy, _ = source.position.to("mm").magnitude
    dx, dy, _ = detector.position.to("mm").magnitude
    if not np.isclose(sy, dy, rtol=0, atol=1e-10):
        return
    x, y, depth = centers
    between = (x > min(sx, dx)) & (x < max(sx, dx))
    if not np.any(between):
        return
    distances = np.abs(y - sy)
    strip = np.isclose(distances, distances.min(), rtol=0, atol=1e-10)
    section = density[:, strip, :].mean(axis=1)
    ridge = depth[section[between].argmax(axis=1)]
    figure.add_scatter3d(
        x=x[between],
        y=np.full_like(ridge, sy),
        z=ridge,
        mode="lines+markers",
        name="Peak depth",
        line=dict(color="#11253f", width=5),
        marker=dict(color="white", size=3, line=dict(color="#11253f", width=1)),
        hovertemplate="x = %{x:.2f} mm<br>z = %{z:.2f} mm<extra></extra>",
        showlegend=True,
    )


def plot_sensitivity_volume(
    *,
    study: MomentRT.results.SensitivityStudy,
    view: Literal["absorption", "adjoint"],
    levels: Quantity | None,
    layers: bool,
    show: bool,
) -> Figure:
    """Render a shared-scale detector selector with independent layer controls."""
    first = next(iter(study.sensitivities.values())).adjoint
    if first is None or not isinstance(first.mesh, MomentRT.mesh.CartesianMesh):
        raise ValueError("The 3D detector comparison requires a Cartesian mesh.")
    mesh = first.mesh
    figure = make_figure(length_unit="mm")
    owners: list[str] = []
    volume_indices = []
    if view == "absorption":
        if min(mesh.shape) < 3:
            raise ValueError("The isosurface view requires at least two cells on each axis.")
        densities = {name: item.absorption_density().to("1/mm**2").magnitude for name, item in study.sensitivities.items()}
        if levels is None:
            positive = np.concatenate([data[data > 0] for data in densities.values()])
            if not positive.size:
                raise ValueError("No positive absorption sensitivity to display.")
            low, high = np.percentile(positive, [90, 99])
            if low == high:
                low *= 0.5
        else:
            if not isinstance(levels, MomentRT.units.ureg.Quantity) or np.shape(levels.magnitude) != (2,):
                raise ValueError("Provide two isosurface levels with inverse-area units.")
            low, high = levels.to("1/mm**2").magnitude
            if not 0 < low < high or not np.isfinite(high):
                raise ValueError("Isosurface levels must be finite, positive and increasing.")
        centers = [
            start + step * (np.arange(count - 1) + 0.5)
            for start, step, count in zip(
                mesh.origin.to("mm").magnitude,
                mesh.spacing.to("mm").magnitude,
                mesh.shape,
            )
        ]
        x, y, z = (axis.ravel() for axis in np.meshgrid(*centers, indexing="ij"))
        title = "Absorption sensitivity"
        eye = dict(x=0.35, y=-1.85, z=0.52)
    else:
        title = "Detector adjoint"
        eye = dict(x=0.71, y=-1.84, z=1.04)
        fields = [item.adjoint.values.magnitude for item in study.sensitivities.values() if item.adjoint is not None]
        minimum = min(data.min() for data in fields)
        if minimum <= 0:
            raise ValueError("Logarithmic adjoint comparison requires positive fields. Plot the individual field on a linear scale.")
        low = np.floor(np.log10(minimum))
        high = max(low + 1, np.ceil(np.log10(max(data.max() for data in fields))))
        ticks = np.linspace(low, high, 6)

    for name, detector in study.detectors.items():
        if view == "absorption":
            density = densities[name]
            figure.add_isosurface(
                x=x,
                y=y,
                z=z,
                value=density.ravel(),
                isomin=low,
                isomax=high,
                surface_count=11,
                opacity=0.22,
                caps=dict(x_show=False, y_show=False, z_show=False),
                colorscale=[
                    [0, "#6144b8"],
                    [0.25, "#ed4669"],
                    [0.6, "#ff862f"],
                    [1, "#ffda53"],
                ],
                cmin=low,
                cmax=high,
                colorbar=dict(title="Sensitivity<br>(mm⁻²)", thickness=15, len=0.75),
                hovertemplate="Sensitivity %{value:.3f} mm⁻²<extra></extra>",
                showlegend=False,
            )
            _add_sensitivity_ridge(
                figure=figure,
                source=study.source,
                detector=detector,
                centers=centers,
                density=density,
            )
        else:
            field = study.sensitivities[name].adjoint
            assert field is not None
            volume = field.plot(
                view="volume",
                scale="log",
                opacity=0.25,
                isosurface_count=12,
                show=False,
            )
            volume_indices.append(len(figure.data))
            trace = volume.data[0]
            trace.update(
                isomin=low,
                isomax=high,
                cmin=low,
                cmax=high,
                colorscale="Plasma",
                colorbar=dict(
                    title="Importance<br>(dimensionless)",
                    tickvals=ticks,
                    ticktext=[f"{10**tick:.2g}" for tick in ticks],
                    thickness=15,
                    len=0.8,
                ),
            )
            figure.add_trace(trace)
            figure.update_layout(sliders=volume.layout.sliders)

        _add_overlays(
            figure=figure,
            overlays=[study.source, detector],
            context=dict(
                length_unit="mm",
                sample_origin=study.medium.origin,
                sample_size=study.medium.size,
            ),
        )
        owners.extend([name] * (len(figure.data) - len(owners)))

    for slider in figure.layout.sliders:
        for step in slider.steps:
            # The comparison retains only the volume for each detector.
            # Detector buttons own visibility independently of the field sliders.
            settings = step.args[0]
            if "surface.count" in settings:
                step.args = [{"surface.count": settings["surface.count"]}, volume_indices]
            else:
                step.args = [{"opacity": settings["opacity"][0]}, volume_indices]

    for trace, owner in zip(figure.data, owners):
        trace.visible = owner == owners[-1]
    if layers:
        _add_sensitivity_layers(figure=figure, medium=study.medium)

    # Target only detector traces, preserving layer visibility and camera.
    buttons = [
        dict(
            label=escape(name),
            method="restyle",
            args=[
                {"visible": [item == name for item in owners]},
                list(range(len(owners))),
            ],
        )
        for name in study.detectors
    ]
    wavelength = first.metadata.get("wavelength")
    if isinstance(wavelength, Quantity):
        title += f" · {wavelength.to('nm').magnitude:g} nm"
    figure.update_layout(
        title=dict(text=title, x=0.03, y=0.98, yanchor="top"),
        scene_camera_eye=eye,
        scene_zaxis_autorange="reversed",
        scene_uirevision="detector",
        margin=dict(t=116, b=20, l=12, r=10),
        legend=dict(orientation="h", x=0.02, y=1.13),
        legend2=dict(orientation="h", x=0.02, y=1.02, yanchor="top", groupclick="togglegroup"),
        updatemenus=[
            dict(
                type="buttons" if len(buttons) <= 3 else "dropdown",
                direction="right" if len(buttons) <= 3 else "down",
                x=0.98,
                xanchor="right",
                y=1.13,
                active=len(buttons) - 1,
                buttons=buttons,
            )
        ],
    )
    if show:
        figure.show()
    return figure


def plot_overlap(*, study: MomentRT.results.SensitivityStudy, parameter: Literal["absorption", "reduced_scattering"], level: Quantity, show: bool = True) -> Figure:
    """Compare signed cell sensitivities in common coordinates.

    Parameters
    ----------
    study : SensitivityStudy
        Detector results on one Cartesian mesh.
    parameter : str
        Absorption or reduced_scattering.
    level : pint.Quantity
        Positive shell magnitude in inverse area.
    show : bool
        Open the interactive plot.

    Returns
    -------
    Figure
        Shells interpolated between cell centers, in mm.
    """
    threshold = level.to("1/mm**2").magnitude
    if np.ndim(threshold) or not np.isfinite(threshold) or threshold <= 0:
        raise ValueError("Use a positive finite density threshold.")
    figure = make_figure(length_unit="mm")
    for index, (name, item) in enumerate(study.sensitivities.items()):
        density = item.density(parameter=parameter).to("1/mm**2").magnitude
        assert item.adjoint is not None and isinstance(item.adjoint.mesh, MomentRT.mesh.CartesianMesh)
        mesh = item.adjoint.mesh
        centers = [start + (np.arange(count) + 0.5) * step for start, count, step in zip(mesh.origin.to("mm").magnitude, density.shape, mesh.spacing.to("mm").magnitude)]
        x, y, z = np.meshgrid(*centers, indexing="ij")
        for sign in (1, -1):
            value = sign * threshold
            if not density.min() < value < density.max():
                continue
            color = qualitative.Dark24[(2 * index + int(sign < 0)) % 24]
            figure.add_isosurface(
                x=x.ravel(),
                y=y.ravel(),
                z=z.ravel(),
                value=density.ravel(),
                isomin=value,
                isomax=value,
                surface_count=1,
                opacity=0.45,
                colorscale=[color, color],
                showscale=False,
                showlegend=True,
                name=f"{escape(name)} {value:+.3g} mm⁻²",
                caps=dict(x_show=False, y_show=False, z_show=False),
                hovertemplate="%{value:.4g} mm⁻²<extra>%{fullData.name}</extra>",
            )
    if not figure.data:
        raise ValueError("No crossing at this threshold.")
    figure.update_layout(scene_zaxis_autorange="reversed", title=f"Signed {parameter.replace('_', ' ')} sensitivity")
    if show:
        figure.show()
    return figure


def plot_planes(*, fields: Mapping[str, MomentRT.fields.ScalarField], normal: Iterable[float], positions: Quantity, resolution: int = 101, show: bool = True) -> Figure:
    """Compare arbitrary parallel cuts using a shared color scale.

    Parameters
    ----------
    fields : mapping
        Named real Cartesian fields of like units and bounds, displayed side by side.
    normal : iterable
        Three components of the plane normal.
    positions : pint.Quantity
        Vector of signed distances from the center of the grid.
    resolution : int
        Number of display samples along each local axis.
    show : bool
        Display immediately.

    Returns
    -------
    Figure
        Slider through trilinearly interpolated planes. Outside samples are blank.
    """
    direction = np.asarray(tuple(normal), dtype=float)
    offsets = positions.to("mm").magnitude
    if not fields or direction.shape != (3,) or not np.isfinite(direction).all() or not np.linalg.norm(direction) or offsets.ndim != 1 or not offsets.size or not np.isfinite(offsets).all() or type(resolution) is not int or resolution < 2:
        raise ValueError("Check fields, nonzero normal, plane offsets and resolution.")
    direction /= np.linalg.norm(direction)
    horizontal = np.eye(3)[np.argmin(abs(direction))]
    horizontal -= horizontal.dot(direction) * direction
    horizontal /= np.linalg.norm(horizontal)
    vertical = np.cross(direction, horizontal)
    first = next(iter(fields.values()))
    bounds = first.mesh.bounds.to("mm").magnitude
    half = (bounds[1] - bounds[0]) / 2
    if np.any(abs(offsets) > half @ abs(direction) + 1e-12):
        raise ValueError("Requested plane misses the field.")
    first_axis = np.linspace(-1, 1, resolution) * (half @ abs(horizontal))
    second_axis = np.linspace(-1, 1, resolution) * (half @ abs(vertical))
    grid = bounds.mean(axis=0) + first_axis[None, :, None] * horizontal + second_axis[:, None, None] * vertical
    figure = make_subplots(rows=1, cols=len(fields), subplot_titles=[escape(label) for label in fields])
    unit = first.values.units
    for column, field in enumerate(fields.values(), 1):
        mesh = field.mesh
        if not isinstance(mesh, MomentRT.mesh.CartesianMesh) or not np.allclose(mesh.bounds.to("mm").magnitude, bounds, atol=1e-12, rtol=1e-12) or np.iscomplexobj(field.values.magnitude):
            raise ValueError("Use real Cartesian fields spanning the same bounds.")
        values = field.values.to(unit).magnitude
        for index, offset in enumerate(offsets):
            coordinates = grid + offset * direction
            relative = (coordinates - bounds[0]) / mesh.spacing.to("mm").magnitude
            inside = np.all((relative >= -1e-10) & (relative <= np.array(mesh.shape) - 1 + 1e-10), axis=2)
            lower = np.clip(np.floor(relative).astype(int), 0, np.array(mesh.shape) - 2)
            fraction = np.clip(relative - lower, 0, 1)
            section = np.zeros_like(inside, dtype=float)
            for corner in np.ndindex(2, 2, 2):
                indices = tuple(np.moveaxis(lower + corner, 2, 0))
                section += values[indices] * np.prod(np.where(corner, fraction, 1 - fraction), axis=2)
            section[~inside] = np.nan
            figure.add_trace(
                go.Heatmap(x=first_axis, y=second_axis, z=section, customdata=coordinates, coloraxis="coloraxis", visible=index == 0, hoverongaps=False, hovertemplate="(%{customdata[0]:.3g}, %{customdata[1]:.3g}, %{customdata[2]:.3g}) mm<br>%{z:.5g} " + str(unit) + "<extra></extra>"),
                row=1,
                col=column,
            )
        figure.update_yaxes(scaleanchor="x" if column == 1 else f"x{column}", title_text="v (mm)", row=1, col=column)
    figure.update_xaxes(title_text="u (mm)")
    figure.update_layout(
        coloraxis=dict(colorscale="Inferno", cmin=min(f.values.to(unit).magnitude.min() for f in fields.values()), cmax=max(f.values.to(unit).magnitude.max() for f in fields.values()), colorbar_title=f"{unit:~}"),
        sliders=[dict(pad=dict(t=55), currentvalue=dict(prefix="Center offset (mm) "), steps=[dict(label=f"{distance:.4g}", method="update", args=[{"visible": [k % len(offsets) == i for k in range(len(figure.data))]}]) for i, distance in enumerate(offsets)])],
    )
    if show:
        figure.show()
    return figure


def plot_sequence(*, fields: Mapping[str, MomentRT.fields.ScalarField], show: bool = True) -> Figure:
    """Step through time, wavelength or refinement snapshots on a fixed scale.

    Parameters
    ----------
    fields : mapping
        Named Cartesian fields with common bounds and units.
    show : bool
        Display immediately.

    Returns
    -------
    Figure
        A labeled volume slider retaining the camera orientation.
    """
    if not fields:
        raise ValueError("Supply at least one field.")
    figure = make_figure(length_unit="mm")
    first = next(iter(fields.values()))
    unit = first.values.units
    data = [field.values.to(unit).magnitude for field in fields.values()]
    low = min(values.min() for values in data)
    high = max(values.max() for values in data)
    for index, (field, values) in enumerate(zip(fields.values(), data)):
        if not isinstance(field.mesh, MomentRT.mesh.CartesianMesh) or not np.allclose(field.mesh.bounds.to("m").magnitude, first.mesh.bounds.to("m").magnitude, atol=1e-15, rtol=1e-12) or np.iscomplexobj(values):
            raise ValueError("Use real Cartesian fields of equal extent.")
        x, y, z = field.mesh.points.to("mm").magnitude.reshape(-1, 3).T
        figure.add_volume(x=x, y=y, z=z, value=values.ravel(), isomin=low, isomax=high, cmin=low, cmax=high, colorscale="Inferno", opacity=0.18, surface_count=12, visible=index == 0, colorbar_title=f"{unit:~}")
    figure.update_layout(scene_uirevision="field", scene_zaxis_autorange="reversed", sliders=[dict(steps=[dict(label=escape(name), method="update", args=[{"visible": [i == j for j in range(len(fields))]}]) for i, name in enumerate(fields)])])
    if show:
        figure.show()
    return figure


def plot_layers(*, medium: MomentRT.medium.StructuredMedium, gap: Quantity, show: bool = True) -> Figure:
    """Separate planar construction layers for inspection without editing the model.

    Parameters
    ----------
    medium : StructuredMedium
        Sample containing only planar layers.
    gap : pint.Quantity
        Extra display spacing in length units.
    show : bool
        Display immediately.

    Returns
    -------
    Figure
        Artificially separated surfaces with physical depths on hover.
    """
    spacing = gap.to("mm").magnitude
    if np.ndim(spacing) or not np.isfinite(spacing) or spacing < 0 or not medium.structures or not all(isinstance(item, MomentRT.geometry.Layer) for item in medium.structures):
        raise ValueError("Supply a finite nonnegative gap and planar layers.")
    figure = make_figure(length_unit="mm")
    for index, layer in enumerate(sorted((item for item in medium.structures if isinstance(item, MomentRT.geometry.Layer)), key=lambda item: item.depth)):
        layer._add_to_figure(figure=figure, context=dict(sample_origin=medium.origin, sample_size=medium.size, length_unit="mm", name=layer.name, overlay_color=qualitative.Dark24[index % 24]))
        surface = figure.data[-1]
        surface.update(z=np.asarray(surface.z) + index * spacing, opacity=0.75, showlegend=True)
        figure.add_trace(_box_outline(surface=surface))
    figure.update_layout(scene_zaxis_title="Display depth (mm)", scene_zaxis_autorange="reversed")
    if show:
        figure.show()
    return figure


def plot_streamlines(*, result: MomentRT.results.SimulationResult, seeds: Quantity, steps: int = 300, show: bool = True) -> Figure:
    """Trace normalized piecewise constant FEM currents on Cartesian meshes.

    Parameters
    ----------
    result : SimulationResult
        Finite solution with tetrahedral currents in W/m².
    seeds : pint.Quantity
        Starting coordinates (N,3) inside the sample.
    steps : int
        Maximum Euler steps of one tenth of the minimum grid spacing.
    show : bool
        Display immediately.

    Returns
    -------
    Figure
        Approximate flux lines. These are not photon trajectories.
    """
    mesh = result.fluence.mesh
    points = seeds.to("mm").magnitude
    if not isinstance(mesh, MomentRT.mesh.CartesianMesh) or result.flux is None or points.ndim != 2 or points.shape[1] != 3 or not points.size or not np.isfinite(points).all() or type(steps) is not int or steps < 1:
        raise ValueError("Use Cartesian FEM flux, finite seeds and positive steps.")
    origin = mesh.origin.to("mm").magnitude
    spacing = mesh.spacing.to("mm").magnitude
    counts = np.array(mesh.shape) - 1
    currents = result.flux.values.to("W/m**2").magnitude.reshape(6, -1, 3)
    orders = list(permutations(range(3)))
    figure = make_figure(length_unit="mm")
    for seed in points:
        path = [seed]
        if np.any(seed < origin) or np.any(seed > origin + spacing * counts):
            raise ValueError("Seed outside mesh.")
        for _ in range(steps):
            position = (path[-1] - origin) / spacing
            voxel = np.minimum(np.floor(position).astype(int), counts - 1)
            # The Kuhn simplex is determined by descending fractional coordinates.
            block = orders.index(tuple(np.argsort(voxel - position, kind="stable")))
            vector = currents[block, np.ravel_multi_index(tuple(voxel), tuple(counts))]
            norm = np.linalg.norm(vector)
            if not norm:
                break
            following = path[-1] + 0.1 * min(spacing) * vector / norm
            if np.any(following < origin) or np.any(following > origin + spacing * counts):
                break
            path.append(following)
        x, y, z = np.asarray(path).T
        figure.add_scatter3d(x=x, y=y, z=z, mode="lines", showlegend=False)
    figure.update_layout(scene_zaxis_autorange="reversed")
    if show:
        figure.show()
    return figure


def plot_clip(*, field: MomentRT.fields.ScalarField, lower: Quantity, upper: Quantity, show: bool = True) -> Figure:
    """
    Expose the six surfaces of a Cartesian subvolume.

    Parameters
    ----------
    field : ScalarField
        Real nodal values on a Cartesian mesh.
    lower, upper : pint.Quantity
        Absolute corners (3,) in length units. Faces snap inward to grid nodes.
    show : bool
        Open the figure.

    Returns
    -------
    Figure
        Opaque surfaces with the original field's full color range.
    """
    mesh = field.mesh
    values = field.values.magnitude
    if not isinstance(mesh, MomentRT.mesh.CartesianMesh) or np.iscomplexobj(values):
        raise ValueError("Clipping requires a real Cartesian field.")
    corners = np.array([lower.to("mm").magnitude, upper.to("mm").magnitude])
    if corners.shape != (2, 3) or not np.isfinite(corners).all():
        raise ValueError("Specify finite XYZ corners.")
    indices = (corners - mesh.origin.to("mm").magnitude) / mesh.spacing.to("mm").magnitude
    start = np.ceil(indices[0] - 1e-10).astype(int)
    end = np.floor(indices[1] + 1e-10).astype(int)
    if np.any(start < 0) or np.any(end >= mesh.shape) or np.any(start >= end):
        raise ValueError("Choose in-domain corners spanning a full cell on every axis.")
    axes = [origin + np.arange(a, b + 1) * step for a, b, origin, step in zip(start, end, mesh.origin.to("mm").magnitude, mesh.spacing.to("mm").magnitude)]
    grid = np.meshgrid(*axes, indexing="ij", sparse=False, copy=False)
    region = values[tuple(slice(a, b + 1) for a, b in zip(start, end))]
    figure = make_figure(length_unit="mm")
    for axis in range(3):
        for side in (0, -1):
            face = tuple(side if i == axis else slice(None) for i in range(3))
            x, y, z = (coordinates[face] for coordinates in grid)
            figure.add_surface(x=x, y=y, z=z, surfacecolor=region[face], colorscale="Inferno", cmin=values.min(), cmax=values.max(), showscale=axis == 0 and side == 0, colorbar_title=f"{field.values.units:~}", lighting=dict(ambient=1, diffuse=0, specular=0, fresnel=0))
    figure.update_layout(scene_zaxis_autorange="reversed")
    if show:
        figure.show()
    return figure
