"""Cross-check steady P1 against the NIRFASTerFF 1.3.0 CPU diffusion FEM.

Install MomentRT and the dependencies in the upstream NIRFASTerFF README in a
supported Python (tested on 3.13). Clone github.com/milabuob/nirfaster-FF and
check out 8c927d051c7a0969d1cc21e09d6a0762894b33f4 and extract its matching v1.3.0 CPU release archive into nirfasterff/lib. Run::

    PYTHONPATH=/path/to/nirfaster-FF python development/validate_nirfasterff.py

Reference: Cao et al., J. Biomed. Opt. 30, 115001, doi:10.1117/1.JBO.30.11.115001.
All powers are in mW, coordinates in mm and fluences in mW/mm². The homogeneous
finite box has matched-index Robin boundaries. Each code assembles its own
operator. The reference source vector independently integrates the same incoming
diffuse current. NIRFASTerFF receives this load directly via get_field_CW. The reported signed
outgoing power uses the same matched-index P1 partial-current convention in both
codes. Use --raw-mesh with a separate --output to reproduce the unmodified
Gmsh comparison; its agreement checks can fail at box edges.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
from pathlib import Path

import matplotlib.pyplot as plt
import MomentRT
import nirfasterff
import numpy as np
from scipy.sparse import csc_matrix


def resolve_boundary_faces(
    *, mesh: MomentRT.TetrahedralMesh
) -> MomentRT.TetrahedralMesh:
    """Subdivide cells where nodal boundary flags alone give ambiguous facets.

    Parameters
    ----------
    mesh : MomentRT.TetrahedralMesh
        Input mesh of the box.

    Returns
    -------
    MomentRT.TetrahedralMesh
        Conforming mesh with exactly three flagged nodes per boundary tetrahedron
        and at most two per interior tetrahedron.
    """
    points = mesh.points.to("mm").magnitude
    cells = mesh.tetrahedra
    flagged = np.zeros(len(points), dtype=bool)
    for surface in mesh.faces.values():
        flagged[surface] = True
    faces = cells[:, [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]]]
    unique, inverse, counts = np.unique(
        np.sort(faces.reshape(-1, 3), axis=1),
        axis=0,
        return_inverse=True,
        return_counts=True,
    )
    face_ids = inverse.reshape(-1, 4)
    ambiguous = (counts == 2) & flagged[unique].all(axis=1)
    split = flagged[cells].all(axis=1) | ambiguous[face_ids].any(axis=1)
    face_centres = np.full(len(unique), -1)
    face_centres[ambiguous] = len(points) + np.arange(ambiguous.sum())
    cell_offset = len(points) + ambiguous.sum()
    coordinates = np.vstack(
        (
            points,
            points[unique[ambiguous]].mean(axis=1),
            points[cells[split]].mean(axis=1),
        )
    )
    children = []
    for centre, ids in enumerate(face_ids[split], start=cell_offset):
        for face_id in ids:
            a, b, c = unique[face_id]
            middle = face_centres[face_id]
            if middle == -1:
                children.append((centre, a, b, c))
            else:
                children.extend(
                    [
                        (centre, middle, a, b),
                        (centre, middle, b, c),
                        (centre, middle, c, a),
                    ]
                )
    if not children:
        return mesh
    return MomentRT.TetrahedralMesh(
        points=coordinates * MomentRT.ureg.mm,
        tetrahedra=np.vstack((cells[~split], children)),
    )


def reference_solution(
    *,
    mesh: MomentRT.TetrahedralMesh,
    face: str,
    centre_mm: tuple,
    radius_mm: float | None,
    power_mw: float,
    absorption_per_mm: float,
    scattering_per_mm: float,
    index: float,
    edges_mm: np.ndarray,
) -> tuple:
    """Solve the independent diffusion system in millimeters and milliwatts.

    Returns the nodal fluence, sampled annular areas, signed annular powers and
    effective reflectance corresponding to the reference Robin coefficient.
    """
    points = mesh.points.to("mm").magnitude
    reference = nirfasterff.base.stndmesh()
    reference.from_solid(
        mesh.tetrahedra + 1,
        points,
        prop=np.array([[1, absorption_per_mm, scattering_per_mm, index]]),
    )
    beta = float(reference.ksi[0])
    np.testing.assert_allclose(reference.ksi, beta)
    reflectance = (1 - 2 * beta) / (1 + 2 * beta)
    matrix = nirfasterff.math.gen_mass_matrix(reference, omega=0, solver="CPU")
    triangles = mesh.faces[face]
    vertices = points[triangles]
    areas = (
        np.linalg.norm(
            np.cross(vertices[:, 1] - vertices[:, 0], vertices[:, 2] - vertices[:, 0]),
            axis=1,
        )
        / 2
    )
    basis = (np.ones((3, 3)) + 3 * np.eye(3)) / 6
    quadrature = np.einsum("qa,tad->tqd", basis, vertices)
    radial_mm = np.linalg.norm(quadrature[:, :, :2] - centre_mm, axis=-1)
    weights = np.broadcast_to(areas[:, None] / 3, radial_mm.shape)
    illuminated = (
        np.ones_like(radial_mm, dtype=bool)
        if radius_mm is None
        else radial_mm <= radius_mm
    )
    incoming = power_mw * illuminated / weights[illuminated].sum()
    loads = ((1 + 2 * beta) * incoming * weights) @ basis
    rhs = np.bincount(triangles.ravel(), weights=loads.ravel(), minlength=len(points))
    np.testing.assert_allclose(rhs.sum(), (1 + 2 * beta) * power_mw)
    solution, info = nirfasterff.math.get_field_CW(
        *matrix, csc_matrix(rhs[:, None]), solver="CPU"
    )
    if not (info.isConverged[0] or info.isConvergedToAbsoluteTolerance[0]):
        raise RuntimeError(f"NIRFASTerFF failed to converge: {info.residual}")
    expected = solution[:, 0]
    outgoing = beta * (expected[triangles] @ basis.T - 2 * incoming)
    rings = [
        (radial_mm <= outer) & ((inner == 0) | (radial_mm > inner))
        for inner, outer in itertools.pairwise(edges_mm)
    ]
    return (
        expected,
        np.array([weights[m].sum() for m in rings]),
        np.array([(weights * outgoing)[m].sum() for m in rings]),
        reflectance,
    )


def capture(*, destination: Path) -> None:
    """Save four independent CPU solutions and the exact shared mesh to an NPZ."""
    if nirfasterff.__version__ != "1.3.0":
        raise RuntimeError("The published fixtures use NIRFASTerFF 1.3.0")
    unit = MomentRT.ureg
    medium = MomentRT.StructuredMedium(
        origin=(-2, -2, 0) * unit.mm, size=(4, 4, 2) * unit.mm
    )
    disk = MomentRT.SurfaceSource.on_face(
        sample=medium,
        face="z_min",
        coordinates=(0, 0) * unit.mm,
        radius=0.1 * unit.mm,
        optical_power=1 * unit.mW,
        wavelength=800 * unit.nm,
    )
    mesh = MomentRT.TetrahedralMesh.from_sample(
        sample=medium, resolution=0.32 * unit.mm
    )
    mesh.refine_near(
        objects=[disk], resolution=0.025 * unit.mm, distance=0.18 * unit.mm
    )
    mesh = resolve_boundary_faces(mesh=mesh)
    edges = np.arange(15, dtype=float) / 10
    arrays = {
        "points_mm": mesh.points.to("mm").magnitude,
        "tetrahedra": mesh.tetrahedra.astype(np.int32),
        "edges_mm": edges,
        "version": nirfasterff.__version__,
        "source_revision": "8c927d051c7a0969d1cc21e09d6a0762894b33f4",
        "doi": "10.1117/1.JBO.30.11.115001",
        "wavelength_nm": 800.0,
    }
    cases = {}
    for name, face, centre, radius, power, absorption, scattering, index in [
        ("uniform", "z_min", (0.0, 0.0), None, 1.0, 0.05, 2.0, 1.0),
        ("narrow_disk", "z_min", (0.0, 0.0), 0.1, 1.0, 0.05, 2.0, 1.0),
        ("offset_disk", "z_min", (0.55, -0.35), 0.5, 1.7, 0.2, 2.0, 1.0),
        ("reverse_uniform", "z_max", (0.0, 0.0), None, 1.0, 0.05, 1.0, 1.4),
    ]:
        parameters = {
            "face": face,
            "centre_mm": centre,
            "radius_mm": radius,
            "power_mw": power,
            "absorption_per_mm": absorption,
            "scattering_per_mm": scattering,
            "index": index,
        }
        phi, area, powers, reflectance = reference_solution(
            mesh=mesh, edges_mm=edges, **parameters
        )
        if not np.all(area > 0):
            raise ValueError(f"{name} has an unresolved annulus")
        cases[name] = dict(**parameters, effective_reflectance=reflectance)
        arrays[name + "_fluence_mw_mm2"] = phi
        arrays[name + "_annular_power_mw"] = powers
    arrays["cases_json"] = json.dumps(cases)
    np.savez_compressed(destination, **arrays)


def compare(*, spacing: float, disk_spacing: float, raw_mesh: bool) -> list[dict]:
    """Compare nodal fluence and signed aperture power on one shared mesh.

    Parameters
    ----------
    spacing, disk_spacing : float
        Bulk and near-source target element sizes in millimeters.
    raw_mesh : bool
        Use the original mesh without resolving ambiguous boundary facets.

    Returns
    -------
    list of dict
        Absolute observables and relative nodal errors for each illumination.
    """
    unit = MomentRT.ureg
    medium = MomentRT.StructuredMedium(
        origin=(-2, -2, 0) * unit.mm, size=(4, 4, 2) * unit.mm
    )
    medium.add_background(
        material=MomentRT.Material(
            absorption=0.05 / unit.mm,
            reduced_scattering=2 / unit.mm,
            refractive_index=1.0,
            phase_function=MomentRT.Isotropic(),
        )
    )
    source_args = {
        "face": "z_min",
        "wavelength": 800 * unit.nm,
        "optical_power": 1 * unit.mW,
    }
    uniform = MomentRT.UniformSurfaceSource(**source_args)
    disk = MomentRT.SurfaceSource.on_face(
        sample=medium, coordinates=(0, 0) * unit.mm, radius=0.1 * unit.mm, **source_args
    )
    mesh = MomentRT.TetrahedralMesh.from_sample(
        sample=medium, resolution=spacing * unit.mm
    )
    mesh.refine_near(
        objects=[disk], resolution=disk_spacing * unit.mm, distance=0.18 * unit.mm
    )
    if not raw_mesh:
        mesh = resolve_boundary_faces(mesh=mesh)
    points = mesh.points.to("mm").magnitude
    edges = np.array([0.0, 0.1, 0.2, 0.5, 1.0])
    rows = []
    for name, source in [("uniform", uniform), ("disk", disk)]:
        expected, areas, powers, _ = reference_solution(
            mesh=mesh,
            face="z_min",
            centre_mm=(0.0, 0.0),
            radius_mm=None if name == "uniform" else 0.1,
            power_mw=1.0,
            absorption_per_mm=0.05,
            scattering_per_mm=2.0,
            index=1.0,
            edges_mm=edges,
        )
        result = MomentRT.Simulation(
            medium=medium,
            source=source,
            mesh=mesh,
            solver=MomentRT.P1(
                boundaries=MomentRT.Boundaries.uniform(
                    condition=MomentRT.RobinBoundary(effective_reflectance=0)
                )
            ),
        ).run()
        measured = result.fluence.values.to("mW/mm^2").magnitude.ravel()
        error = measured - expected
        field = result.boundary_fields["z_min"]
        position = field.positions.to("mm").magnitude
        moment_radius = np.linalg.norm(position[:, :, :2], axis=-1)
        signed_power = (
            (field.area_weights * field.escaping_irradiance).to("mW").magnitude
        )
        for i, (inner, outer) in enumerate(itertools.pairwise(edges)):
            sampled = (moment_radius <= outer) & (
                (inner == 0) | (moment_radius > inner)
            )
            rows.append(
                {
                    "source": name,
                    "mesh_mode": "raw" if raw_mesh else "boundary-resolved",
                    "reference_version": nirfasterff.__version__,
                    "bulk_mm": spacing,
                    "local_mm": disk_spacing,
                    "nodes": len(points),
                    "inner_mm": inner,
                    "outer_mm": outer,
                    "sampled_mm2": areas[i],
                    "reference_mW": powers[i],
                    "momentrt_mW": signed_power[sampled].sum(),
                    "reference_peak_mW_mm2": expected.max(),
                    "momentrt_peak_mW_mm2": measured.max(),
                    "nodal_relative_l2": np.linalg.norm(error)
                    / np.linalg.norm(expected),
                    "max_abs_error_mW_mm2": np.max(abs(error)),
                }
            )
    return rows


def main() -> None:
    """Run two mesh levels, write the numerical comparison and plot signed powers."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("nirfasterff_comparison.png"),
    )
    parser.add_argument(
        "--raw-mesh",
        action="store_true",
        help="Keep tetrahedra with ambiguous nodal boundary flags.",
    )
    parser.add_argument(
        "--capture",
        type=Path,
        metavar="FILE.npz",
        help="Regenerate the four offline reference cases with NIRFASTerFF.",
    )
    args = parser.parse_args()
    if args.capture is not None:
        capture(destination=args.capture)
        return
    rows = compare(spacing=0.5, disk_spacing=0.04, raw_mesh=args.raw_mesh) + compare(
        spacing=0.32, disk_spacing=0.025, raw_mesh=args.raw_mesh
    )
    with args.output.with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    fig, axes = plt.subplots(1, 2, figsize=(9, 4), layout="constrained")
    for ax, source in zip(axes, ("uniform", "disk"), strict=True):
        fine = [
            row for row in rows if row["source"] == source and row["local_mm"] == 0.025
        ]
        for key, label, marker in [
            ("momentrt_mW", "MomentRT P1", "o"),
            ("reference_mW", "NIRFASTerFF", "x"),
        ]:
            ax.plot(
                range(len(fine)),
                [r[key] for r in fine],
                marker=marker,
                label=label,
                fillstyle="none",
                linestyle="none",
                markersize=9,
            )
        ax.axhline(0, color="gray", linewidth=0.6)
        ax.set_xticks(
            range(len(fine)), [f"{r['inner_mm']:g}–{r['outer_mm']:g}" for r in fine]
        )
        ax.set_xlabel("Radial interval (mm)")
        ax.set_title(
            "Uniform illumination"
            if source == "uniform"
            else "200 µm disk illumination"
        )
        ax.set_ylabel("Signed outgoing power (mW)")
    axes[0].legend()
    fig.savefig(args.output, dpi=180)
    plt.close(fig)
    for row in rows:
        if row["inner_mm"] == 0:
            print(
                f"{row['source']:7} {row['nodes']} nodes: relative nodal L2 {row['nodal_relative_l2']:.3g}, "
                f"central mW (MomentRT, NIRFASTerFF) = {row['momentrt_mW']:.8g}, {row['reference_mW']:.8g}"
            )
    # Identical linear elements and weak form should agree to iterative precision.
    for row in rows:
        if not row["nodal_relative_l2"] < 1e-6:
            raise AssertionError(f"Relative nodal discrepancy exceeds 1e-6: {row}")
        np.testing.assert_allclose(
            row["momentrt_mW"], row["reference_mW"], rtol=1e-6, atol=1e-10
        )


if __name__ == "__main__":
    main()
