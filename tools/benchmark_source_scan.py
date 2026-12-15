"""Time eight independent P1 launches and check all 24 accepted powers."""

from __future__ import annotations
from statistics import median
from time import perf_counter
import numpy as np
import MomentRT as rt


def main() -> None:
    """Compare median wall times over three measured CPU runs after warmup."""
    units = rt.ureg
    dermis = rt.PerfusedDermis(
        blood_volume_fraction=0.03,
        oxygen_saturation=0.8,
        hydration=0.65,
        hemoglobin_concentration=150 * units.g / units.L,
        reduced_scattering_at_500nm=2 / units.mm,
        scattering_power=1.2,
        refractive_index=1.4,
        anisotropy=0.9,
    )
    sample = rt.StructuredMedium(origin=(-3, -2, 0) * units.mm, size=(6, 4, 3) * units.mm)
    sample.add_background(material=dermis)
    mesh = rt.CartesianMesh.from_sample(sample=sample, shape=(25, 17, 13))
    sources = {
        str(y): rt.SurfaceSource.on_face(
            sample=sample,
            face="z_min",
            coordinates=(-1.5, y) * units.mm,
            radius=0.5 * units.mm,
            wavelength=850 * units.nm,
            optical_power=1 * units.mW,
        )
        for y in (-1.25, -0.9, -0.6, -0.3, 0, 0.4, 0.8, 1.2)
    }
    detectors = {
        str(x): rt.SurfaceDetector.fiber_on_face(
            sample=sample,
            face="z_min",
            coordinates=(x, 0) * units.mm,
            core_diameter=1 * units.mm,
            numerical_aperture=0.22,
            coupling_index=1.4,
        )
        for x in (0, 1, 2)
    }
    solver = rt.P1(boundaries=rt.Boundaries.uniform(condition=rt.RobinBoundary(effective_reflectance=0)), retain_adjoint=True)
    simulations = [rt.Simulation(medium=sample, source=source, detectors=detectors, mesh=mesh, solver=solver) for source in sources.values()]
    separate_times = []
    batch_times = []
    for trial in range(4):
        start = perf_counter()
        separate = [[power.to("W").magnitude for power in simulation.run().detector_power.values()] for simulation in simulations]
        split = perf_counter()
        batched = [[power.to("W").magnitude for power in result.detector_power.values()] for _, result in simulations[0].iter_sources(sources=sources, batch_size=4)]
        end = perf_counter()
        np.testing.assert_allclose(separate, batched, rtol=1e-10, atol=0)
        if trial:
            separate_times.append(split - start)
            batch_times.append(end - split)

    print(f"Independent median {median(separate_times):.4f} s")
    print(f"Batched median {median(batch_times):.4f} s")
    print(f"Speedup {median(separate_times) / median(batch_times):.2f}x")


if __name__ == "__main__":
    main()
