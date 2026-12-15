import numpy as np
import pytest
import MomentRT
from MomentRT import (
    CartesianMesh,
    HomogeneousMedium,
    InfiniteDiffusion,
    Material,
    PointSource,
    Simulation,
    ureg,
)


def configuration():
    material = Material(
        phase_function=MomentRT.phase_function.HenyeyGreenstein(),
        absorption=0.02 / ureg.mm,
        reduced_scattering=1 / ureg.mm,
        refractive_index=1.4,
    )

    medium = HomogeneousMedium(material=material)

    mesh = CartesianMesh(
        shape=(20, 20, 20),
        spacing=np.ones(3) * ureg.mm,
        origin=np.full(3, -9.5) * ureg.mm,
    )

    source = PointSource(
        position=np.zeros(3) * ureg.mm,
        wavelength=970 * ureg.nm,
        optical_power=1 * ureg.mW,
    )

    solver = InfiniteDiffusion()

    return Simulation(medium=medium, source=source, mesh=mesh, solver=solver)


def test_diffusion_energy_and_radial_symmetry():
    simulation = configuration()

    result = simulation.run()

    values = result.fluence.values.to("W/m**2").magnitude

    np.testing.assert_allclose(values, values[::-1, :, :])

    np.testing.assert_allclose(values, values.transpose(2, 1, 0))

    # Independent spherical energy balance: outward power plus absorbed
    # power inside radius r must equal source power.
    diffusion_length = 1 / (3 * 1020)

    attenuation = np.sqrt(20 / diffusion_length)

    radius = np.linalg.norm(simulation.mesh.points.to("m").magnitude, axis=-1)

    outward_power = (
        4 * np.pi * diffusion_length * radius * values * (1 + attenuation * radius)
    )

    absorbed_power = 0.001 * (
        1 - (1 + attenuation * radius) * np.exp(-attenuation * radius)
    )

    np.testing.assert_allclose(outward_power + absorbed_power, 0.001, rtol=1e-12)


def test_explicit_units_and_singularity():
    with pytest.raises(ValueError, match="absorption"):
        Material(
            phase_function=MomentRT.phase_function.HenyeyGreenstein(),
            absorption=0.02,
            reduced_scattering=1 / ureg.mm,
            refractive_index=1.4,
        )

    simulation = configuration()

    simulation.source.position = simulation.mesh.points[0, 0, 0]

    with pytest.raises(ValueError, match="singular"):
        simulation.run()


@pytest.mark.parametrize("view", ["slices", "volume", "isosurfaces"])
def test_plotly_fields(view, tmp_path):

    simulation = configuration()

    field = simulation.run().fluence

    original = field.values.magnitude.copy()

    figure = field.plot(view=view, scale="log", show=False)

    assert (
        figure.data[0].type
        == {"slices": "surface", "volume": "volume", "isosurfaces": "isosurface"}[view]
    )

    assert figure.layout.scene.zaxis.autorange == "reversed"

    np.testing.assert_array_equal(field.values.magnitude, original)

    if view == "slices":
        plane = original[original.shape[0] // 2, :, :]

        np.testing.assert_allclose(figure.data[0].surfacecolor, np.log10(plane))

        np.testing.assert_allclose(figure.data[0].customdata, plane)
    else:
        np.testing.assert_allclose(figure.data[0].value, np.log10(original).ravel())

        density_slider = next(
            slider
            for slider in figure.layout.sliders
            if slider.currentvalue.prefix == "Iso-surface density: "
        )

        assert density_slider.active == {"volume": 4, "isosurfaces": 3}[view]

        density_step = next(step for step in density_slider.steps if step.label == "24")

        assert density_step.method == "restyle"
        assert figure.data[0].meta["momentrt_levels"]
        html = figure.to_html(include_plotlyjs=False, post_script="console.log('ready')")
        assert html.count("plot.on('plotly_relayout', scheduleDepth)") == 1
        assert "console.log('ready')" in html

        assert density_step.args[0]["surface.count"] == 24
        assert sum(density_step.args[0]["visible"]) == 2
        assert list(density_step.args[1]) == list(range(len(figure.data)))

        outlines = [trace for trace in figure.data[1:] if trace.visible]
        assert len(outlines) == 1
        assert outlines[0].mode == "lines"
        assert outlines[0].hoverinfo == "skip"

        opacity_slider = figure.layout.sliders[1]
        assert all(value == 0 for value in opacity_slider.steps[0].args[0]["opacity"])
        assert all(value == 1 for value in opacity_slider.steps[-1].args[0]["opacity"])
        for step in opacity_slider.steps:
            settings = step.args[0]
            assert set(settings) == {"opacity", "showscale"}
            assert settings["showscale"][0] == (settings["opacity"][0] > 0)

        for opacity in (0.93, 1):
            surfaces = field.plot(view=view, scale="log", opacity=opacity, show=False)
            trace = surfaces.data[0]
            assert trace.opacity == opacity
            assert trace.surface.show and trace.showscale
            assert not any(getattr(trace.caps, axis).show for axis in "xyz")
            assert all(item.type == "scatter3d" for item in surfaces.data[1:])
            np.testing.assert_array_equal(trace.customdata, original.ravel())

    figure.write_html(tmp_path / f"{view}.html")

    assert (tmp_path / f"{view}.html").stat().st_size > 1000


def test_plotly_system():

    simulation = configuration()

    figure = simulation.plot_system(show=False, length_unit="m")

    assert [trace.type for trace in figure.data] == ["mesh3d", "scatter3d", "scatter3d"]

    assert figure.layout.scene.xaxis.title.text == "x [m]"

    np.testing.assert_allclose(figure.data[0].x, [-0.0095] * 4 + [0.0095] * 4)
