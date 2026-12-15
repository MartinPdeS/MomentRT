"""Spatial overlay coordinates, grouping, and shared source/detector hooks."""

import numpy as np
import pytest
import MomentRT
from MomentRT import (
    CartesianMesh,
    HomogeneousMedium,
    InfiniteDiffusion,
    Material,
    PointSource,
    ScalarField,
    Simulation,
    SurfaceDetector,
    SurfaceSource,
    UniformSurfaceSource,
    ureg,
)


@pytest.fixture
def field():
    mesh = CartesianMesh(
        shape=(3, 5, 3),
        spacing=np.array([1, 1, 2]) * ureg.mm,
        origin=np.array([-1, -2, 0]) * ureg.mm,
    )

    return ScalarField(
        mesh=mesh,
        values=np.ones(mesh.shape) * ureg.W / ureg.m**2,
        name="Fluence",
        metadata={
            "sample_origin": np.array([-1, -2, 0]) * ureg.mm,
            "sample_size": np.array([2, 4, 4]) * ureg.mm,
        },
    )


def test_named_overlays_convert_units_and_preserve_field_and_opacity_control(field):
    source = SurfaceSource(
        name="Illumination",
        face="z_min",
        position=np.array([0, 0, 0]) * ureg.mm,
        radius=0.4 * ureg.mm,
        wavelength=800 * ureg.nm,
        optical_power=1 * ureg.mW,
    )

    detector = SurfaceDetector(
        name="Collection",
        face="z_max",
        position=np.array([0, 0, 4]) * ureg.mm,
        radius=0.5 * ureg.mm,
        collection_axis=[1, 0, 1],
        acceptance_angle=30 * ureg.degree,
    )

    original = field.values.copy()

    figure = field.plot(
        overlays=[source, detector],
        length_unit="um",
        show=False,
    )

    overlays = [trace for trace in figure.data if trace.legendgroup]
    for slider in figure.layout.sliders:
        for step in slider.steps:
            assert all(figure.data[index].legendgroup is None for index in step.args[1])

    np.testing.assert_allclose(overlays[0].z, 0)

    assert max(overlays[0].x) == pytest.approx(400)

    np.testing.assert_allclose(overlays[4].z, 4000)

    assert max(overlays[4].x) == pytest.approx(500)

    np.testing.assert_allclose(
        np.array([overlays[6].x[1], overlays[6].y[1], overlays[6].z[1]]),
        [1000 / np.sqrt(2), 0, 4000 + 1000 / np.sqrt(2)],
    )

    np.testing.assert_allclose(overlays[2].z, [-800, 0])

    assert overlays[1].type == "mesh3d"

    assert overlays[5].type == "mesh3d"

    assert overlays[3].type == "cone"

    assert overlays[7].type == "cone"

    assert overlays[0].name == "Illumination"

    assert overlays[4].name == "Collection"

    assert overlays[0].legendgroup == overlays[1].legendgroup

    assert overlays[4].legendgroup == overlays[6].legendgroup

    assert overlays[0].legendgroup != overlays[4].legendgroup

    assert figure.layout.legend.orientation == "h"

    assert all(list(step.args[1]) == [0] for step in figure.layout.sliders[0].steps)

    np.testing.assert_array_equal(field.values.magnitude, original.magnitude)


@pytest.mark.parametrize(
    "face,axis,coordinate",
    [
        ("x_min", 0, -1),
        ("x_max", 0, 1),
        ("y_min", 1, -2),
        ("y_max", 1, 2),
        ("z_min", 2, 0),
        ("z_max", 2, 4),
    ],
)
def test_full_face_overlay_uses_physical_bounds(field, face, axis, coordinate):
    source = UniformSurfaceSource(
        face=face,
        wavelength=800 * ureg.nm,
        optical_power=1 * ureg.mW,
    )

    figure = field.plot(
        view="isosurfaces",
        overlays=[source],
        show=False,
    )

    surface = next(trace for trace in figure.data if trace.legendgroup)

    np.testing.assert_allclose(getattr(surface, "xyz"[axis]), coordinate)

    for other_axis, (lower, upper) in enumerate([(-1, 1), (-2, 2), (0, 4)]):
        if other_axis != axis:
            coordinates = np.asarray(getattr(surface, "xyz"[other_axis]))

            assert coordinates.min() == pytest.approx(lower)

            assert coordinates.max() == pytest.approx(upper)


def test_full_face_overlay_rejects_observation_window_without_sample_bounds(field):
    field.metadata.clear()

    source = UniformSurfaceSource(
        face="z_min",
        wavelength=800 * ureg.nm,
        optical_power=1 * ureg.mW,
    )

    with pytest.raises(ValueError, match="finite-sample bounds"):
        field.plot(overlays=[source], show=False)


def test_layer_overlay_does_not_mutate_sample_bounds(field):
    material = Material(
        phase_function=MomentRT.phase_function.HenyeyGreenstein(),
        absorption=0.02 / ureg.mm,
        reduced_scattering=1 / ureg.mm,
        refractive_index=1.4,
    )

    layer = MomentRT.Layer(
        name="Dermis",
        depth=0.5 * ureg.mm,
        thickness=1 * ureg.mm,
        material=material,
    )

    original_origin = field.metadata["sample_origin"].copy()

    original_size = field.metadata["sample_size"].copy()

    figure = field.plot(overlays=[layer], show=False)

    surface, outline = figure.data[-2:]
    assert surface.legendgroup == outline.legendgroup
    assert outline.showlegend is False
    assert np.nanmin(outline.z) == pytest.approx(0.5)
    assert np.nanmax(outline.z) == pytest.approx(1.5)

    np.testing.assert_array_equal(
        field.metadata["sample_origin"].magnitude,
        original_origin.magnitude,
    )

    np.testing.assert_array_equal(
        field.metadata["sample_size"].magnitude,
        original_size.magnitude,
    )


def test_point_source_hook_is_shared_with_system_plot(field):
    source = PointSource(
        position=np.array([0.1, 0.2, 0.3]) * ureg.mm,
        wavelength=800 * ureg.nm,
        optical_power=1 * ureg.mW,
    )

    material = Material(
        phase_function=MomentRT.phase_function.HenyeyGreenstein(),
        absorption=0.02 / ureg.mm,
        reduced_scattering=1 / ureg.mm,
        refractive_index=1.4,
    )

    simulation = Simulation(
        medium=HomogeneousMedium(material=material),
        source=source,
        mesh=field.mesh,
        solver=InfiniteDiffusion(),
    )

    standalone = field.plot(overlays=[source], length_unit="um", show=False)

    system = simulation.plot_system(length_unit="um", show=False)

    for name, expected in zip("xyz", [100, 200, 300]):
        assert getattr(standalone.data[-1], name)[0] == pytest.approx(expected)

        assert getattr(system.data[-1], name)[0] == pytest.approx(expected)


@pytest.mark.parametrize("overlays", ["source", [object()], 1])
def test_invalid_overlays_raise_actionable_error(field, overlays):
    with pytest.raises(TypeError, match="overlays|overlay"):
        field.plot(overlays=overlays, show=False)


@pytest.mark.parametrize("tetrahedral", [False, True])
def test_mesh_overlay_displays_all_edges(field, tetrahedral):
    mesh = CartesianMesh(
        shape=(11, 11, 11),
        spacing=np.array([1, 1, 1]) * ureg.mm,
        origin=np.array([0, 0, 0]) * ureg.mm,
    )

    if tetrahedral:
        geometry = MomentRT.fem.FiniteElementGeometry(mesh=mesh)
        mesh = MomentRT.TetrahedralMesh(
            points=geometry.points * ureg.m,
            tetrahedra=geometry.tetrahedra,
        )
        pairs = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
        edges = np.unique(
            np.sort(mesh.tetrahedra[:, pairs].reshape(-1, 2), axis=1), axis=0
        )
        expected = len(edges)
    else:
        expected = 3 * 10 * 11 * 11

    figure = field.plot(overlays=[mesh], show=False)

    assert expected > 2000
    assert len(figure.data[-1].x) == 3 * expected

def test_log_fluence_contours_use_physical_grid_positions(*, field: ScalarField) -> None:
    """
    Trace two known constant-depth contours on an anisotropic grid.
    """

    depth = field.mesh.points[..., 2].to("mm").magnitude
    gradient = ScalarField(
        mesh=field.mesh,
        values=10 ** (depth / 4) * ureg.W / ureg.m**2,
        name="Fluence",
    )
    figure = gradient.plot(
        view="volume",
        scale="log",
        length_unit="um",
        isosurface_count=4,
        show=False,
    )
    outline = next(trace for trace in figure.data if trace.type == "scatter3d" and trace.visible)
    expected = np.array([4000 / 3, 8000 / 3])
    coordinates = np.asarray(outline.z)
    np.testing.assert_allclose(np.unique(coordinates[np.isfinite(coordinates)]), expected)
    assert np.nanmin(outline.x) == pytest.approx(-1000)
    assert np.nanmax(outline.y) == pytest.approx(2000)
