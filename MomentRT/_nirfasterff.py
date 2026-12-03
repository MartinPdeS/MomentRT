"""Replay the bundled NIRFASTerFF continuous-wave P1 reference cases."""

from __future__ import annotations

import json
from importlib.resources import files

import MomentRT
import numpy as np


def load_case(
    *, name: str
) -> tuple[MomentRT.Simulation, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Build the finite-element simulation on the original reference nodes.

    Parameters
    ----------
    name : str
        Identifier of the captured source and material configuration.

    Returns
    -------
    simulation : MomentRT.Simulation
        Steady P1 simulation on the saved tetrahedral mesh.
    fluence : numpy.ndarray
        Reference nodal fluence in mW/mm², in original node order.
    powers : numpy.ndarray
        Signed outgoing power in mW for each concentric annulus.
    edges : numpy.ndarray
        Annulus boundaries in mm on the illuminated z face.
    centre : numpy.ndarray
        In-plane centre of the annuli in mm.
    """
    unit = MomentRT.ureg
    resource = files("MomentRT").joinpath("references", "nirfasterff_p1.npz")
    with resource.open("rb") as stream, np.load(stream, allow_pickle=False) as data:
        case = json.loads(str(data["cases_json"]))[name]
        points = data["points_mm"]
        mesh = MomentRT.TetrahedralMesh(
            points=points * unit.mm, tetrahedra=data["tetrahedra"]
        )
        reference_fluence = data[name + "_fluence_mw_mm2"]
        reference_powers = data[name + "_annular_power_mw"]
        edges = data["edges_mm"]
        wavelength = float(data["wavelength_nm"]) * unit.nm

    medium = MomentRT.StructuredMedium(
        origin=points.min(axis=0) * unit.mm, size=np.ptp(points, axis=0) * unit.mm
    )
    medium.add_background(
        material=MomentRT.Material(
            absorption=case["absorption_per_mm"] / unit.mm,
            reduced_scattering=case["scattering_per_mm"] / unit.mm,
            refractive_index=case["index"],
            phase_function=MomentRT.Isotropic(),
        )
    )
    source_parameters = {
        "face": case["face"],
        "wavelength": wavelength,
        "optical_power": case["power_mw"] * unit.mW,
    }
    centre = np.array(case["centre_mm"])
    if case["radius_mm"] is None:
        source = MomentRT.UniformSurfaceSource(**source_parameters)
    else:
        source = MomentRT.SurfaceSource.on_face(
            sample=medium,
            coordinates=centre * unit.mm,
            radius=case["radius_mm"] * unit.mm,
            **source_parameters,
        )
    simulation = MomentRT.Simulation(
        medium=medium,
        mesh=mesh,
        source=source,
        solver=MomentRT.P1(
            boundaries=MomentRT.Boundaries.uniform(
                condition=MomentRT.RobinBoundary(
                    effective_reflectance=case["effective_reflectance"]
                )
            )
        ),
    )
    return simulation, reference_fluence, reference_powers, edges, centre


def annular_powers(
    *, field: MomentRT.BoundaryField, edges_mm: np.ndarray, centre_mm: np.ndarray
) -> np.ndarray:
    """Integrate signed boundary power over annuli on a z face.

    Parameters
    ----------
    field : MomentRT.BoundaryField
        Illuminated face of the P1 solution.
    edges_mm, centre_mm : numpy.ndarray
        Increasing radial boundaries and lateral origin in millimeters.

    Returns
    -------
    numpy.ndarray
        Integrated outgoing partial current in milliwatts per annulus.
    """
    radii = np.linalg.norm(
        field.positions.to("mm").magnitude[..., :2] - centre_mm, axis=-1
    )
    contributions = (field.area_weights * field.escaping_irradiance).to("mW").magnitude
    cumulative = np.array(
        [contributions[radii <= outer].sum() for outer in edges_mm[1:]]
    )
    return np.diff(cumulative, prepend=0.0)
