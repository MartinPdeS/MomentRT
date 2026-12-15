"""Compare MomentRT contact reflectance with one published PyXOpto MCDataset case.

Reference: https://github.com/xopto/mcdataset/releases/tag/v0.0.1
Publication: https://pmc.ncbi.nlm.nih.gov/articles/PMC9016074/
Archive: mcml_1-layer-semiinfinite_six-linear-200um-0_22na.zip
Member: data/mcml/1-layer-semiinfinite/six-linear-200um-0_22na/probe/hg/
        g-0_90/mua-0_50-musr-20_00-invcm.npz

Run from the checkout with python development/validate_mcdataset.py.
Use --solver SP3 or --solver P3 to change the angular approximation.
Decrease --contact-spacing-mm and enlarge --half-width-mm separately to
check mesh and domain sensitivity. Local tetrahedral refinement requires Gmsh.

The archive uses an NA-limited launch and a reflective probe face. MomentRT
uses diffuse power already coupled into a finite matched-boundary sample
and Lambertian collection. Differences include these instrument assumptions.
"""

from __future__ import annotations
import argparse
import numpy as np
import MomentRT


def main() -> None:
    """Solve one homogeneous HG case and print dimensionless power fractions."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", choices=("P1", "SP3", "P3"), default="P1")
    parser.add_argument("--contact-spacing-mm", type=float, default=0.05)
    parser.add_argument(
        "--half-width-mm",
        type=float,
        default=5.0,
        help="Lateral half-width and depth of the numerical sample in mm.",
    )
    args = parser.parse_args()
    if not np.isfinite(args.contact_spacing_mm) or args.contact_spacing_mm <= 0:
        parser.error("--contact-spacing-mm must be finite and positive")
    if not np.isfinite(args.half_width_mm) or args.half_width_mm <= 0.65:
        parser.error("--half-width-mm must exceed 0.65 to enclose all fibers")

    # Exact reflectance[1:6] from the cited NPZ. Index zero is the launch fiber.
    reference = np.array(
        [
            0.0002877938143532055,
            0.00014704725690332137,
            9.129385949657673e-05,
            6.379313239373355e-05,
            4.330510346473497e-05,
        ]
    )
    units = MomentRT.ureg
    extent = args.half_width_mm
    sample = MomentRT.StructuredMedium(
        origin=np.array([-extent, -extent, 0]) * units.mm,
        size=np.array([2 * extent, 2 * extent, extent]) * units.mm,
    )
    refractive_index = 1.337
    sample.add_background(
        material=MomentRT.Material(
            absorption=0.5 / units.cm,
            reduced_scattering=20 / units.cm,
            anisotropy=0.9,
            refractive_index=refractive_index,
            phase_function=MomentRT.phase_function.HenyeyGreenstein(),
        )
    )
    input_power = 1 * units.mW
    radius = 0.1 * units.mm
    source = MomentRT.SurfaceSource.on_face(
        sample=sample,
        face="z_min",
        coordinates=(-0.55, 0) * units.mm,
        radius=radius,
        optical_power=input_power,
        wavelength=800
        * units.nm,  # Monochromatic label for fixed optical coefficients.
    )
    separations = 0.22 * np.arange(1, 6)
    detectors = {
        f"fiber_{index}": MomentRT.SurfaceDetector.on_face(
            sample=sample,
            face="z_min",
            coordinates=(distance - 0.55, 0) * units.mm,
            radius=radius,
            orientation="outward_normal",
            acceptance_angle=np.arcsin(0.22 / refractive_index) * units.radian,
        )
        for index, distance in enumerate(separations, start=1)
    }
    mesh = MomentRT.TetrahedralMesh.from_sample(
        sample=sample, resolution=0.8 * units.mm
    )
    mesh.refine_near(
        objects=[source, *detectors.values()],
        resolution=args.contact_spacing_mm * units.mm,
        distance=0.15 * units.mm,
    )
    boundaries = MomentRT.Boundaries.uniform(
        condition=MomentRT.RobinBoundary(effective_reflectance=0)
    )
    solver_class = {"P1": MomentRT.P1, "SP3": MomentRT.SP3, "P3": MomentRT.P3}[
        args.solver
    ]
    result = MomentRT.Simulation(
        medium=sample,
        source=source,
        mesh=mesh,
        detectors=detectors,
        solver=solver_class(boundaries=boundaries),
    ).run()

    disk_area = np.pi * radius**2
    print(
        f"{args.solver}, {len(mesh.points)} mesh nodes, diffuse launch, matched boundaries, Lambertian collection"
    )
    print(
        f"Sampled/geometric source area: {(result.source_sampled_area / disk_area).to('').magnitude:.4f}"
    )
    print(
        "distance_mm  mc_fraction  model_fraction  signed_error_%  sampled/geometric_area"
    )
    for distance, name, measured in zip(separations, detectors, reference, strict=True):
        predicted = (result.detector_power[name] / input_power).to("").magnitude
        area_ratio = (result.detectors[name].sampled_area / disk_area).to("").magnitude
        print(
            f"{distance:11.2f}  {measured:11.5g}  {predicted:14.5g}  "
            f"{100 * (predicted / measured - 1):14.2f}  {area_ratio:22.4f}"
        )


if __name__ == "__main__":
    main()
