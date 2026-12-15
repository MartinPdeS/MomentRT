"""Compare absolute radial diffuse reflectance with MCDataset v0.0.1.

Reference: https://github.com/xopto/mcdataset/releases/tag/v0.0.1
Published by the University of Ljubljana Laboratory of Imaging Technologies.
Reference study: https://pmc.ncbi.nlm.nih.gov/articles/PMC9016074/
Archive: mcml_1-layer-semiinfinite_collimated-200um.zip
Member: data/mcml/1-layer-semiinfinite/collimated-200um/radial/hg/
        g-0_90/mua-0_50-musr-20_00-invcm.npz
The adjacent reference NPZ is this unmodified member. Only numeric arrays are read.

Run: python development/validate_radial_mcdataset.py --output radial.png
The companion CSV gives common annular bounds, power densities per incident mW
(mm^-2), and dimensionless ratios. No fitted scale or specular return is included.
The reference has a collimated disk and an air interface. MomentRT has diffuse
disk illumination with the same transmitted power and matched exit boundaries.
"""

from __future__ import annotations
import argparse
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from matplotlib.ticker import NullFormatter
import MomentRT


def annular_mean(
    *,
    result: MomentRT.SimulationResult,
    mesh: MomentRT.TetrahedralMesh,
    edges: np.ndarray,
    angles: int,
) -> np.ndarray:
    """Integrate the reconstructed top-face irradiance over concentric annuli.

    Parameters
    ----------
    result, mesh
        Solution for one incident mW and its finite-element mesh.
    edges
        Ascending radial boundaries (mm).
    angles
        Number of uniformly spaced azimuth samples.

    Returns
    -------
    numpy.ndarray
        Annulus-averaged outgoing power per incident power (mm^-2).
    """
    field = result.boundary_fields["z_min"]
    positions = field.positions.to("mm").magnitude[..., :2]
    values = field.escaping_irradiance.to("mW/mm^2").magnitude
    # Fit the three supplied quadrature samples within each boundary triangle.
    # Near the discontinuous source edge this is a mesh-dependent reconstruction.
    gradients = np.linalg.solve(
        positions[:, 1:] - positions[:, :1], (values[:, 1:] - values[:, :1])[..., None]
    )[..., 0]
    nodes, triangles = np.unique(mesh.faces["z_min"], return_inverse=True)
    coordinates = mesh.points.to("mm").magnitude[nodes, :2]
    finder = mtri.Triangulation(
        *coordinates.T, triangles=triangles.reshape(-1, 3)
    ).get_trifinder()
    # Integrate in r^2 and azimuth so the quadrature includes the annular area Jacobian.
    points, weights = np.polynomial.legendre.leggauss(8)
    squared = edges**2
    radii = np.sqrt(squared[:-1, None] + np.diff(squared)[:, None] * (1 + points) / 2)
    phi = (np.arange(angles) + 0.5) * (2 * np.pi / angles)
    xy = radii[..., None, None] * np.column_stack((np.cos(phi), np.sin(phi)))
    indices = finder(xy[..., 0], xy[..., 1])
    if np.any(indices < 0):
        raise ValueError("An annulus extends outside the mesh.")
    samples = values[indices, 0] + np.sum(
        gradients[indices] * (xy - positions[indices, 0]), axis=-1
    )
    return samples.mean(axis=-1) @ (weights / 2)


def main() -> None:
    """Solve the fixed HG case, integrate the radial profiles and export the comparison."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("radial_comparison.png"))
    parser.add_argument("--bulk-mm", type=float, default=0.8)
    parser.add_argument("--source-mm", type=float, default=0.025)
    parser.add_argument(
        "--extent-mm", type=float, default=8, help="Half-width and depth (mm)."
    )
    args = parser.parse_args()
    if not (
        np.all(np.isfinite([args.extent_mm, args.bulk_mm, args.source_mm]))
        and args.extent_mm > 5
        and 0 < args.source_mm <= args.bulk_mm
    ):
        parser.error("Use a half-width above 5 mm and positive ordered mesh spacings.")
    if args.output.suffix.lower() not in {".png", ".pdf", ".svg"}:
        parser.error("--output must end in .png, .pdf, or .svg")

    # Native bins are 10 micrometres wide. The radial detector clamps out-of-range
    # hits into bin 499; its stored density has no finite annular interpretation.
    native_edges = np.linspace(0, 5, 501)
    areas = np.pi * np.diff(native_edges**2)
    with np.load(
        Path(__file__).with_name("uniform_beam_hg_reference.npz"), allow_pickle=False
    ) as data:
        density = data["reflectance"] * 1e-6  # m^-2 to mm^-2
        np.testing.assert_allclose(
            density @ areas, data["total_reflectance"], rtol=1e-10
        )
    boundaries = np.array(
        [0, 10, 20, 30, 50, 75, 100, 150, 200, 250, 300, 350, 400, 450, 499]
    )
    edges = native_edges[boundaries]
    reference = np.add.reduceat((density * areas)[:499], boundaries[:-1]) / (
        np.pi * np.diff(edges**2)
    )
    units = MomentRT.ureg
    extent = args.extent_mm
    sample = MomentRT.StructuredMedium(
        origin=np.array([-extent, -extent, 0]) * units.mm,
        size=np.array([2 * extent, 2 * extent, extent]) * units.mm,
    )
    index = 1.337
    sample.add_background(
        material=MomentRT.Material(
            absorption=0.5 / units.cm,
            reduced_scattering=20 / units.cm,
            refractive_index=index,
            anisotropy=0.9,
            phase_function=MomentRT.phase_function.HenyeyGreenstein(),
        )
    )
    entry_transmission = 1 - ((index - 1) / (index + 1)) ** 2
    source = MomentRT.SurfaceSource.on_face(
        sample=sample,
        face="z_min",
        coordinates=(0, 0) * units.mm,
        radius=0.1 * units.mm,
        optical_power=entry_transmission * units.mW,
        wavelength=800 * units.nm,
    )
    mesh = MomentRT.TetrahedralMesh.from_sample(
        sample=sample, resolution=args.bulk_mm * units.mm
    )
    mesh.refine_near(
        objects=[source], resolution=args.source_mm * units.mm, distance=0.18 * units.mm
    )
    conditions = MomentRT.Boundaries.uniform(
        condition=MomentRT.RobinBoundary(effective_reflectance=0)
    )
    centre_detector = MomentRT.SurfaceDetector.full_hemisphere_on_face(
        sample=sample,
        face="z_min",
        coordinates=(0, 0) * units.mm,
        radius=0.1 * units.mm,
    )
    profiles = {}
    for solver in (MomentRT.P1, MomentRT.SP3, MomentRT.P3):
        result = MomentRT.Simulation(
            medium=sample,
            source=source,
            mesh=mesh,
            solver=solver(boundaries=conditions),
        ).run()
        try:
            direct = centre_detector.measure(result=result)
        except MomentRT.NegativeDetectorPowerError as error:
            print(f"{solver.__name__}: {error}")
        else:
            direct_density = (direct.collected_power / direct.geometric_area).to(
                "mW/mm^2"
            )
            print(f"{solver.__name__} native disk density: {direct_density:~P}")
        profile = annular_mean(result=result, mesh=mesh, edges=edges, angles=720)
        coarse = annular_mean(result=result, mesh=mesh, edges=edges, angles=360)
        profiles[solver.__name__] = profile
        print(
            f"{solver.__name__}: {len(mesh.points)} nodes; max azimuth refinement change "
            f"{np.max(abs(profile - coarse) / reference):.2%} of reference",
            flush=True,
        )

    table = np.column_stack(
        [
            edges[:-1],
            edges[1:],
            reference,
            *profiles.values(),
            *(p / reference for p in profiles.values()),
        ]
    )
    np.savetxt(
        args.output.with_suffix(".csv"),
        table,
        delimiter=",",
        comments="",
        header="inner_mm,outer_mm,MC_per_mm2,"
        + ",".join(n + "_per_mm2" for n in profiles)
        + ","
        + ",".join(n + "_over_MC" for n in profiles),
    )
    fig, (centre, signal, ratio) = plt.subplots(
        1, 3, figsize=(12, 4), width_ratios=(0.8, 1.4, 1.4), layout="constrained"
    )
    r = (edges[1:-1] + edges[2:]) / 2
    centre.plot(0, reference[0], "kD")
    centre.axhline(0, color="0.5", lw=1)
    centre.set_xticks(range(4), ["MC", *profiles])
    centre.set_ylabel("Reflectance density (mm⁻²)")
    centre.set_title("Illuminated disk (0–0.1 mm)")
    signal.plot(r, reference[1:], "kD:", label="MCDataset", ms=4)
    for i, ((name, p), marker, color) in enumerate(
        zip(
            profiles.items(),
            ["o", "s", "^"],
            ["#2666a0", "#c76319", "#008074"],
            strict=True,
        ),
        start=1,
    ):
        centre.plot(i, p[0], marker=marker, color=color)
        signal.plot(
            r, p[1:], marker=marker, color=color, ms=4, fillstyle="none", label=name
        )
        ratio.plot(
            r, p[1:] / reference[1:], marker=marker, color=color, ms=4, fillstyle="none"
        )
    for axis, threshold in ((signal, 0.001), (ratio, 1)):
        if min(p[1:].min() for p in profiles.values()) > 0:
            axis.set_yscale("log")
        else:
            axis.set_yscale("symlog", linthresh=threshold)
        axis.set_xscale("log")
        axis.set_xticks([0.2, 0.5, 1, 2, 4], labels=["0.2", "0.5", "1", "2", "4"])
        axis.xaxis.set_minor_formatter(NullFormatter())
        axis.set_xlabel("Radius from beam centre (mm)")
        axis.grid(alpha=0.2)
    ratio.axhspan(0.9, 1.1, color="0.9", zorder=0)
    ratio.axhline(1, color="0.35", ls=":", lw=1.2)
    signal.set_ylabel("Reflectance density (mm⁻²)")
    signal.set_title("Outside the disk")
    signal.legend(fontsize=9)
    ratio.set_ylabel("MomentRT / MCDataset")
    ratio.set_title("Agreement outside the disk")
    fig.suptitle("200 µm beam diameter · hemispherical diffuse reflectance")
    fig.savefig(args.output, dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
