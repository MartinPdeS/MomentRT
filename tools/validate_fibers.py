"""Compare angle-gated reflected power with independent photon histories."""

from __future__ import annotations
import argparse
import numpy as np
from sensor_reference import LayerOptics, simulate_layered_slab_reference
import MomentRT as rt


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--photons", type=int, default=250000)
    parser.add_argument("--tilted", action="store_true", help="Compare mirrored receivers with a 25 degree tilted Gaussian source.")
    args = parser.parse_args()
    units = rt.ureg
    medium = rt.StructuredMedium(origin=(-3, -3, 0) * units.mm, size=(6, 6, 2) * units.mm)
    medium.add_background(material=rt.Material(absorption=0.06 / units.mm, reduced_scattering=1.6 / units.mm, refractive_index=1.4, phase_function=rt.Isotropic()))
    boundaries = rt.Boundaries.uniform(condition=rt.RobinBoundary(effective_reflectance=0))
    offsets = (-1.25, 1.25) if args.tilted else (1.25, 2.0)
    print("NA,offset_mm,nodes,model,power_uW,mc_uW,mc_se_uW,bias_percent")
    for aperture, stream in zip((0.39, 0.8), np.random.SeedSequence(4271).spawn(2)):
        reference = simulate_layered_slab_reference(
            layers=(LayerOptics(thickness_mm=2, absorption_per_mm=0.06, reduced_scattering_per_mm=1.6, anisotropy=0),),
            sample_width_mm=6,
            sample_height_mm=2,
            source_radius_mm=0.5,
            detector_offsets_mm=offsets,
            detector_radius_mm=0.5,
            photon_count=args.photons,
            seed=int(stream.generate_state(1)[0]),
            tilt_rad=np.deg2rad(25) if args.tilted else 0,
            sigma_rad=np.deg2rad(8) if args.tilted else None,
            launch_sine=aperture / 1.4,
            collection_sine=aperture / 1.4,
        )
        contact = dict(sample=medium, face="z_min", core_diameter=1 * units.mm, coupling_index=1.4, numerical_aperture=aperture)
        beam = dict(launch_axis=(np.tan(np.deg2rad(25)), 0, 1), gaussian_width=8 * units.degree) if args.tilted else {}
        launch = rt.SurfaceSource.fiber_on_face(**contact, **beam, coordinates=(0, 0) * units.mm, wavelength=850 * units.nm, launched_power=1 * units.mW, coupling_efficiency=1)
        detectors = {str(x): rt.SurfaceDetector.fiber_on_face(**contact, coordinates=(x, 0) * units.mm) for x in offsets}
        for depth in (4, 5, 6, 7, 8):
            shape = (3 * depth - 2, 3 * depth - 2, depth)
            mesh = rt.CartesianMesh.from_sample(sample=medium, shape=shape)
            for model in (rt.P1, rt.SP3, rt.P3):
                result = rt.Simulation(medium=medium, source=launch, mesh=mesh, detectors={}, solver=model(boundaries=boundaries)).run()
                for column, x in enumerate(offsets):
                    try:
                        power = detectors[str(x)].measure(result=result).collected_power.to("uW").magnitude
                    except rt.detector.NegativeDetectorPowerError as error:
                        # Keep signed failures visible in the validation table.
                        power = error.power.to("uW").magnitude
                    mean = 1e6 * reference["detector_power_w"][column]
                    error = 1e6 * reference["standard_error_w"][column]
                    bias = 100 * (power / mean - 1) if mean else np.nan
                    print(f"{aperture},{x},{np.prod(shape)},{model.__name__},{power:.6f},{mean:.6f},{error:.6f},{bias:.2f}", flush=True)
