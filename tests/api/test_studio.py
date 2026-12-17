"""Integration checks for the local contact editor."""

from __future__ import annotations
import numpy as np
import pytest
import MomentRT.studio


PROJECT = {
    "sample": "Uniform",
    "solver": "P1",
    "view": "slices",
    "width": 6,
    "depth": 4,
    "step": 0.5,
    "baseAbsorption": 0.02,
    "baseScattering": 1,
    "index": 1.4,
    "anisotropy": 0.8,
    "wavelength": 850,
    "power": 1,
    "sourceX": -1,
    "sourceRadius": 0.8,
    "detectorX": 1,
    "detectorRadius": 0.8,
    "reflectance": 0,
}


def test_contact_workflow() -> None:
    """Check that the reported detector reading scales with incoming power."""
    for action in ("system", "mesh"):
        preview = MomentRT.studio.evaluate(project=PROJECT, action=action)
        assert preview["figure"].layout.scene.xaxis.title.text == "x [mm]"

    validation = MomentRT.studio.evaluate(project=PROJECT, action="validate")
    assert validation["valid"] and "power" not in validation

    readings = []
    for power in (1, 2):
        result = MomentRT.studio.evaluate(
            project={**PROJECT, "power": power},
            action="solve",
        )
        assert "Source sampled area" in result["report"]
        assert np.isfinite(result["solveSeconds"]) and result["solveSeconds"] >= 0
        assert 0 <= result["linearResidual"] < 1e-9
        assert "Fluence" in result["figure"].layout.title.text
        assert result["power"].endswith("µW")
        flux = result["flux"]
        samples = np.asarray(flux["samples"])
        assert samples.shape[1] == 6
        assert np.all((samples[:, 2] > 0) & (samples[:, 2] < PROJECT["depth"]))
        below_source = (np.hypot(samples[:, 0] - PROJECT["sourceX"], samples[:, 1]) < 0.6) & (samples[:, 2] < 0.5)
        assert np.any(below_source)
        assert np.mean(samples[below_source, 5]) > 0
        assert np.max(np.linalg.norm(samples[:, 3:], axis=1)) <= flux["maximum"]
        if power == 1:
            reference_vectors = samples
        else:
            np.testing.assert_allclose(samples[:, :3], reference_vectors[:, :3])
            np.testing.assert_allclose(samples[:, 3:], 2 * reference_vectors[:, 3:], atol=1e-10)
        readings.append(float(result["power"].split()[0]))

    assert readings[0] > 0
    assert readings[1] == pytest.approx(2 * readings[0], rel=1e-4)


def test_studio_limits() -> None:
    """Reject oversized requests and incorrect preset wavelengths before solving."""
    with pytest.raises(ValueError, match="mesh step"):
        MomentRT.studio.evaluate(
            project={**PROJECT, "step": 0.01},
            action="solve",
        )

    with pytest.raises(ValueError, match="850 nm"):
        MomentRT.studio.evaluate(
            project={**PROJECT, "sample": "Skin", "wavelength": 600},
            action="solve",
        )


def test_multi_contact_study() -> None:
    """Compare two simultaneous disks with the sum of separate P1 solves."""
    disks = [{"x": -1, "y": y, "radius": 0.8, "power": 1} for y in (-1, 1)]
    project = {
        **PROJECT,
        "sources": disks,
        "detectors": [{"x": 1, "y": y, "radius": 0.8} for y in (-1, 1)],
        "spheres": [{"x": 0, "y": 0, "z": 2, "radius": 0.7, "absorption": 0.4, "scattering": 1}],
    }
    combined = MomentRT.studio.evaluate(
        project=project,
        action="solve",
    )
    separate = [
        MomentRT.studio.evaluate(
            project={**project, "sources": [disk]},
            action="measure",
        )
        for disk in disks
    ]
    assert combined["energy"]["incoming_power"] == pytest.approx(2000)
    assert combined["grid"]["shape"] == (13, 13, 9)
    assert len(combined["grid"]["values"]) == 13 * 13 * 9
    assert "grid" not in separate[0]
    for detector in ("D1", "D2"):
        expected = sum(result["readings"][detector] for result in separate)
        assert combined["readings"][detector] == pytest.approx(expected, rel=1e-8)


def test_fitted_mesh_and_display_independence() -> None:
    """Check a non-grid interface and preserve FEM data across display spacings."""
    project = {
        **PROJECT,
        "sample": "Layered",
        "thickness": 0.73,
        "layerAbsorption": 0.04,
        "layerScattering": 1.5,
        "meshType": "Tetrahedral",
        "step": 0.8,
        "refine": "Both",
        "contactStep": 0.4,
        "contactDistance": 0.3,
        "displayStep": 0.5,
    }
    preview = MomentRT.studio.evaluate(
        project=project,
        action="mesh",
    )
    coarse = MomentRT.studio.evaluate(
        project={**project, "refine": "None"},
        action="mesh",
    )
    stats = preview["stats"]
    assert stats["nodes"] > coarse["stats"]["nodes"]
    assert stats["volume"] == pytest.approx(144)
    assert 0 < stats["qualityMin"] <= stats["qualityMedian"] <= 1
    assert preview["figure"].data[1].name == "Tetrahedral edges"
    triangles = np.asarray(preview["surface"])
    side_a = triangles[:, 1] - triangles[:, 0]
    side_b = triangles[:, 2] - triangles[:, 0]
    areas = np.abs(side_a[:, 0] * side_b[:, 1] - side_a[:, 1] * side_b[:, 0]) / 2
    assert areas.sum() == pytest.approx(PROJECT["width"] ** 2)

    first = MomentRT.studio.evaluate(
        project=project,
        action="solve",
    )
    second = MomentRT.studio.evaluate(
        project={**project, "displayStep": 0.25},
        action="solve",
    )
    assert first["mesh"]["stats"] == stats
    nodes = np.asarray(first["nodes"])
    assert nodes.shape == (stats["nodes"], 4)
    assert np.any(np.isclose(nodes[:, 2], 0.73))
    assert first["grid"]["interpolated"]
    assert first["grid"]["shape"] == (13, 13, 9)
    assert second["grid"]["shape"] == (25, 25, 17)
    assert first["readings"] == pytest.approx(second["readings"])
    np.testing.assert_allclose(first["nodes"], second["nodes"])
    np.testing.assert_allclose(first["profiles"], second["profiles"])


def test_refinement_limits() -> None:
    """Reject invalid local sizing before requesting native meshing."""
    project = {
        **PROJECT,
        "meshType": "Tetrahedral",
        "refine": "Sources",
        "contactStep": 0.7,
        "contactDistance": 0.3,
    }
    with pytest.raises(ValueError, match="contact size"):
        MomentRT.studio.evaluate(
            project=project,
            action="mesh",
        )
    with pytest.raises(ValueError, match="display spacing"):
        MomentRT.studio.evaluate(
            project={**project, "displayStep": 0.01},
            action="validate",
        )


@pytest.mark.parametrize("mesh_type", ["Cartesian", "Tetrahedral"])
def test_studio_sensitivity(mesh_type: str) -> None:
    """Compare integrated D2 loss with a centered absorption difference.

    Parameters
    ----------
    mesh_type : str
        Studio mesh family for the uniform phantom.
    """
    project = dict(
        PROJECT,
        meshType=mesh_type,
        refine="Both",
        contactStep=0.35,
        contactDistance=0.3,
        detectors=[dict(x=1, y=-1, radius=0.6), dict(x=1, y=1, radius=0.6)],
    )
    data = MomentRT.studio.evaluate(project=project, action="sensitivity", detector="D2")
    nodes = np.asarray(data["nodes"])
    assert nodes[nodes[:, 3].argmax(), 1] > 0
    assert data["residual"] < 1e-9
    for key in ("adjoint", "banana"):
        assert len(data[key]["values"]) == np.prod(data[key]["shape"])
        assert np.isfinite(data[key]["values"]).all()
    elements = np.asarray(data["elements"])
    assert elements[:, 3].sum() == pytest.approx(144)
    assert elements[:, 4].min() < 0 < elements[:, 4].max()
    step = 1e-5
    readings = [MomentRT.studio.evaluate(project=dict(project, baseAbsorption=0.02 + offset), action="measure")["readings"]["D2"] for offset in (-step, 0, step)]
    assert elements[:, 3] @ elements[:, 4] == pytest.approx((readings[0] - readings[2]) / (2 * step * readings[1]), rel=1e-6)


def test_studio_sensitivity_requires_p1_and_named_detector() -> None:
    """Reject unsupported solvers and absent detectors."""
    with pytest.raises(ValueError, match="require P1"):
        MomentRT.studio.evaluate(project=dict(PROJECT, solver="SP3"), action="sensitivity")
    with pytest.raises(ValueError, match="existing detector"):
        MomentRT.studio.evaluate(project=PROJECT, action="sensitivity", detector="D2")


@pytest.mark.parametrize("mesh_type", ["Cartesian", "Tetrahedral"])
def test_inclusion_effect(mesh_type: str) -> None:
    """Check all three fields against a matched reference.

    Parameters
    ----------
    mesh_type : str
        Mesh family used for both optical configurations.
    """
    project = dict(
        PROJECT,
        meshType=mesh_type,
        sourceX=0,
        detectorX=2,
        spheres=[dict(x=1, y=0, z=1, radius=0.8, absorption=0.6, scattering=1)],
    )
    for action, keys in [("solve", ("grid",)), ("sensitivity", ("adjoint", "banana"))]:
        actual = MomentRT.studio.evaluate(project=project, action=action)
        reference = MomentRT.studio.evaluate(project=project, action=action, reference=True)
        for key in keys:
            field = np.array(actual[key]["values"]).reshape(actual[key]["shape"])
            baseline = np.array(reference[key]["values"]).reshape(reference[key]["shape"])
            resolution = (field.shape[0] - 1) // 6
            center = (4 * resolution, 3 * resolution, resolution)
            assert field[center] < 0.9 * baseline[center]
            if key == "grid":
                mirror = (2 * resolution, 3 * resolution, resolution)
                assert field[center] < 0.8 * field[mirror]
                assert baseline[center] == pytest.approx(baseline[mirror], rel=0.05)

    # An optically matched sphere must leave no contrast, even though its
    # fitted geometry refines the mesh compared with an empty sample.
    matched = dict(project, spheres=[dict(project["spheres"][0], absorption=0.02)])
    actual = MomentRT.studio.evaluate(project=matched, action="solve")
    reference = MomentRT.studio.evaluate(project=matched, action="solve", reference=True)
    np.testing.assert_allclose(actual["grid"]["values"], reference["grid"]["values"], rtol=1e-10)


def test_isolated_measurements() -> None:
    """Check that isolation preserves additive powers and reports solve stages."""
    project = {
        **PROJECT,
        "sources": [{"x": -1, "y": y, "radius": 0.8, "power": power} for y, power in [(-1, 1), (1, 2)]],
        "detectors": [{"x": 1, "y": y, "radius": 0.8} for y in (-1, 1)],
    }
    stages: list[str] = []
    combined = MomentRT.studio.evaluate(project=project, action="measure", progress=stages.append)
    isolated = [MomentRT.studio.evaluate(project=project, action="measure", active_source=index) for index in range(2)]
    assert stages == ["Meshing", "Checking mesh and contacts", "Assembling and solving", "Preparing results"]
    for detector, power in combined["readings"].items():
        assert sum(row["readings"][detector] for row in isolated) == pytest.approx(power)
    with pytest.raises(ValueError, match="existing source"):
        MomentRT.studio.evaluate(project=project, action="measure", active_source=-1)
