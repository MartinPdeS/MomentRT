import runpy
import numpy as np
import pytest
import MomentRT
from MomentRT import (
    Box,
    CartesianMesh,
    InfiniteDiffusion,
    Layer,
    Material,
    Sphere,
    StructuredMedium,
    ureg,
)


def material(*, absorption):
    return Material(
        phase_function=MomentRT.phase_function.HenyeyGreenstein(),
        absorption=absorption / ureg.mm,
        reduced_scattering=1 / ureg.mm,
        refractive_index=1.4,
    )


def sample_configuration():
    background = material(absorption=0.01)

    sample = StructuredMedium(
        origin=np.zeros(3) * ureg.mm,
        size=np.full(3, 4) * ureg.mm,
    )

    sample.add_background(material=background)

    layer = Layer(
        name="layer",
        depth=0 * ureg.mm,
        thickness=2 * ureg.mm,
        material=material(absorption=0.02),
    )

    sphere = Sphere(
        name="sphere",
        center=np.ones(3) * ureg.mm,
        radius=0.5 * ureg.mm,
        material=material(absorption=0.1),
    )

    sample.add_structures(layer, sphere)

    return sample


def test_material_precedence_and_background_replacement():
    sample = sample_configuration()

    points = np.array([[1, 1, 1], [3, 3, 1], [3, 3, 3], [2, 2, 2]]) * ureg.mm

    np.testing.assert_array_equal(sample.material_labels(points=points), [2, 1, 0, 1])

    replacement = material(absorption=0.04)

    assert sample.add_background(material=replacement) is None

    assert len(sample.structures) == 2

    assert sample.background is replacement

    np.testing.assert_array_equal(sample.material_labels(points=points.to("m")), [2, 1, 0, 1])


def test_optical_fields_are_independent_snapshots():
    sample = sample_configuration()

    mesh = CartesianMesh(
        shape=(5, 5, 5),
        spacing=np.ones(3) * ureg.mm,
        origin=np.zeros(3) * ureg.mm,
    )

    fields = sample.optical_fields(mesh=mesh)

    assert fields["absorption"].values.to("1/mm").magnitude[1, 1, 1] == pytest.approx(0.1)

    assert fields["absorption"].values.to("1/mm").magnitude[3, 3, 3] == pytest.approx(0.01)

    sample.add_background(material=material(absorption=0.9))

    assert fields["absorption"].values.to("1/mm").magnitude[3, 3, 3] == pytest.approx(0.01)


def test_geometry_validation_and_atomic_addition():
    sample = sample_configuration()

    box = Box(
        name="box",
        origin=np.ones(3) * ureg.mm,
        size=np.ones(3) * ureg.mm,
        material=material(absorption=0.3),
    )

    outside = Sphere(
        name="outside",
        center=np.zeros(3) * ureg.mm,
        radius=1 * ureg.mm,
        material=material(absorption=0.3),
    )

    with pytest.raises(ValueError, match="outside"):
        sample.add_structures(box, outside)

    assert len(sample.structures) == 2

    sample.add_structures(box)

    np.testing.assert_array_equal(sample.material_labels(points=np.array([[1.5, 1.5, 1.5]]) * ureg.mm), [3])

    with pytest.raises(ValueError, match="Duplicate"):
        sample.add_structures(box)

    with pytest.raises(ValueError, match="center"):
        Sphere(
            name="bad",
            center=np.zeros(3),
            radius=1 * ureg.mm,
            material=sample.background,
        )

    with pytest.raises(ValueError, match="positive"):
        Layer(
            name="bad",
            depth=0 * ureg.mm,
            thickness=-1 * ureg.mm,
            material=sample.background,
        )

    with pytest.raises(ValueError, match="inside"):
        sample.material_labels(points=np.array([9, 9, 9]) * ureg.mm)


def test_unconfigured_sample_and_unsupported_solver():
    sample = StructuredMedium(origin=np.zeros(3) * ureg.mm, size=np.ones(3) * ureg.mm)

    with pytest.raises(ValueError, match="background"):
        sample.plot(show=False)

    solver = InfiniteDiffusion()

    with pytest.raises(TypeError, match="boundary-aware"):
        solver.solve(medium=sample, source=None, mesh=None)


def test_example_and_geometry_plot():
    example = runpy.run_path("docs/examples/getting_started/structured_sample.py")

    comparison = example["profile_figure"]
    profiles = [trace for trace in comparison.data if trace.type == "scatter"]
    paths = [trace for trace in comparison.data if trace.type == "scatter3d" and trace.legendgroup in {"Absorber", "Center", "Scatterer"}]
    assert len(profiles) == len(paths) == 3
    assert comparison.layout.yaxis.type == "log"

    for path, profile in zip(paths, profiles, strict=True):
        assert path.legendgroup == profile.legendgroup
        np.testing.assert_allclose(path.z, [profile.x[0], profile.x[-1]])
        assert len(profile.y) == 251
        assert np.all(np.isfinite(profile.y)) and np.all(profile.y > 0)

    for button in comparison.layout.updatemenus[0].buttons:
        assert comparison.data[button.args[1][0]].type == "volume"

    sample = example["sample"]

    figure = sample.plot(show=False, length_unit="um")

    surfaces = figure.data[:7]
    outlines = figure.data[7:]

    assert [trace.name for trace in surfaces] == [
        "Background / sample extent",
        "Epidermis",
        "Papillary layer",
        "Reticular layer",
        "Absorbing inclusion",
        "Scattering inclusion",
        "Rectangular heterogeneity",
    ]

    assert len(outlines) == len(surfaces)
    assert len({surface.legendgroup for surface in surfaces}) == len(surfaces)

    for surface, outline in zip(surfaces, outlines, strict=True):
        assert surface.lighting.specular == 0
        assert surface.lighting.fresnel == 0
        assert outline.legendgroup == surface.legendgroup
        assert outline.showlegend is False
        assert outline.hoverinfo == "skip"
        assert outline.mode == "lines"

        points = np.column_stack((outline.x, outline.y, outline.z))

        if surface.type == "mesh3d":
            assert surface.flatshading is True
            segments = points.reshape(12, 3, 3)
            assert np.isnan(segments[:, 2]).all()
            assert np.all(np.count_nonzero(segments[:, 0] != segments[:, 1], axis=1) == 1)
        else:
            assert np.isnan(points[:, 0]).sum() == 3

        for axis, coordinates in enumerate((surface.x, surface.y, surface.z)):
            assert np.nanmin(points[:, axis]) == pytest.approx(np.min(coordinates))
            assert np.nanmax(points[:, axis]) == pytest.approx(np.max(coordinates))

    assert figure.data[0].opacity == 0.08
    assert all(trace.opacity == 0.45 for trace in surfaces[1:])

    for opacity in (0, 0.5, 1):
        explicit = sample.plot(
            show=False,
            opacity=opacity,
        )

        assert all(trace.opacity == opacity for trace in explicit.data[:7])
        if opacity == 0:
            assert len(explicit.data) == 7

    assert max(figure.data[1].z) == pytest.approx(200)

    assert figure.layout.scene.xaxis.title.text == "x [um]"

    with pytest.raises(ValueError, match="opacity"):
        sample.plot(show=False, opacity=2)


def test_shared_face_area_is_drawn_once() -> None:
    """
    Check exposed areas in square millimeters for a layer and a flush box.
    """

    sample = sample_configuration()

    sample.add_structures(
        Box(
            name="Flush box",
            origin=np.array([1, 1, 3]) * ureg.mm,
            size=np.array([2, 2, 1]) * ureg.mm,
            material=material(absorption=0.1),
        )
    )

    for opacity in (0.45, 1):
        figure = sample.plot(
            opacity=opacity,
            show=False,
        )

        # A 4 mm cube loses its top, half of each side and a 2 x 2 mm patch.
        for index, area in ((0, 44), (1, 64), (3, 16)):
            trace = figure.data[index]
            vertices = np.column_stack((trace.x, trace.y, trace.z))
            triangles = vertices[np.column_stack((trace.i, trace.j, trace.k))]
            edges = triangles[:, 1:] - triangles[:, :1]
            normals = np.cross(edges[:, 0], edges[:, 1])

            assert np.linalg.norm(normals, axis=1).sum() / 2 == pytest.approx(area)

        np.testing.assert_array_equal(np.max(figure.data[0].z), 4)


def test_layer_stacking_mixed_units_and_atomic_failure():
    sample = StructuredMedium(
        origin=np.array([0, 0, -2]) * ureg.mm,
        size=np.array([4, 4, 4]) * ureg.mm,
    )

    background = material(absorption=0.01)

    sample.add_background(material=background)

    assert sample.add_layer(name="first", thickness=500 * ureg.um, material=background) is None

    sample.add_layer(name="second", thickness=1.5 * ureg.mm, material=background)

    assert sample.structures[0].depth.to("mm").magnitude == pytest.approx(-2)

    assert sample.structures[1].depth.to("mm").magnitude == pytest.approx(-1.5)

    explicit = Layer(name="explicit", depth=0 * ureg.mm, thickness=1 * ureg.mm, material=background)

    sample.add_structures(explicit)

    sample.add_layer(name="last", thickness=1 * ureg.mm, material=background)

    assert sample.structures[-1].depth.to("mm").magnitude == pytest.approx(1)

    with pytest.raises(ValueError, match="outside"):
        sample.add_layer(name="overflow", thickness=1 * ureg.mm, material=background)

    with pytest.raises(ValueError, match="Duplicate"):
        sample.add_layer(name="last", thickness=1 * ureg.mm, material=background)

    assert len(sample.structures) == 4


def test_add_layer_can_clip_to_remaining_sample_depth():
    sample = StructuredMedium(
        origin=np.array([0, 0, -1]) * ureg.mm,
        size=np.array([2, 2, 3]) * ureg.mm,
    )

    background = material(absorption=0.01)

    sample.add_background(material=background)

    sample.add_layer(
        name="dermis",
        thickness=4 * ureg.mm,
        material=background,
        clip_to_sample=True,
    )

    layer = sample.structures[0]

    assert layer.depth.to("mm").magnitude == pytest.approx(-1)

    assert layer.thickness.to("mm").magnitude == pytest.approx(3)

    sample.add_layer(
        name="below-sample",
        thickness=1 * ureg.mm,
        material=background,
        clip_to_sample=True,
    )

    assert len(sample.structures) == 1


@pytest.mark.parametrize("normal, axes", [("x", ("y", "z")), ("y", ("x", "z")), ("z", ("x", "y"))])
def test_sections_resolve_material_precedence(normal, axes):
    sample = sample_configuration()

    section = sample.section(normal=normal, position=1 * ureg.mm, resolution=(9, 7))

    assert section.axes == axes

    assert section.labels.shape == (7, 9)

    horizontal, vertical = np.meshgrid(section.horizontal.to("mm").magnitude, section.vertical.to("mm").magnitude)

    points = np.ones((7, 9, 3))

    points[..., "xyz".index(axes[0])] = horizontal

    points[..., "xyz".index(axes[1])] = vertical

    expected = sample.material_labels(points=points * ureg.mm)

    np.testing.assert_array_equal(section.labels, expected)

    assert 2 in section.labels

    np.testing.assert_allclose(
        section.fields["absorption"].to("1/mm").magnitude,
        np.array([0.01, 0.02, 0.1])[expected],
    )

    sample.background.absorption = 0.9 / ureg.mm

    np.testing.assert_allclose(
        section.fields["absorption"].to("1/mm").magnitude,
        np.array([0.01, 0.02, 0.1])[expected],
    )


def test_section_plots_and_validation():
    sample = sample_configuration()

    section = sample.section(normal="y", position=1 * ureg.mm, resolution=(9, 7))

    figure = section.plot(show=False)

    np.testing.assert_array_equal(figure.data[0].z, section.labels)

    assert figure.layout.yaxis.range == (4, 0)

    property_figure = section.plot(quantity="absorption", value_unit="1/mm", scale="log", show=False)

    np.testing.assert_allclose(
        property_figure.data[0].z,
        np.log10(section.fields["absorption"].to("1/mm").magnitude),
    )

    assert property_figure.data[0].zsmooth is False

    with pytest.raises(ValueError, match="position"):
        sample.section(normal="y", position=1)

    with pytest.raises(ValueError, match="normal"):
        sample.section(normal="bad", position=1 * ureg.mm)

    with pytest.raises(ValueError, match="inside"):
        sample.section(normal="y", position=-1 * ureg.mm)

    with pytest.raises(ValueError, match="resolution"):
        sample.section(normal="y", position=1 * ureg.mm, resolution=(1, 7))

    with pytest.raises(ValueError, match="linear"):
        section.plot(scale="log", show=False)

    with pytest.raises(ValueError, match="quantity"):
        section.plot(quantity="unknown", show=False)

    sample.background.absorption = 0 / ureg.mm

    zero_section = sample.section(normal="y", position=3 * ureg.mm)

    with pytest.raises(ValueError, match="positive"):
        zero_section.plot(quantity="absorption", scale="log", show=False)
