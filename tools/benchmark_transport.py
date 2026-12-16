"""Report local P1 cost and agreement on a fixed diffuse slab in JSON."""

from __future__ import annotations
import json
from platform import python_version, platform
from importlib.metadata import version
from time import perf_counter
import tracemalloc
import numpy as np
import MomentRT as rt


if __name__ == "__main__":
    u = rt.ureg
    sample = rt.StructuredMedium(origin=(-3, -3, 0) * u.mm, size=(6, 6, 3) * u.mm)
    sample.add_background(material=rt.Material(absorption=0.04 / u.mm, reduced_scattering=1 / u.mm, phase_function=rt.Isotropic(), refractive_index=1.4))
    source = rt.SurfaceSource.on_face(sample=sample, face="z_min", coordinates=(-1, 0) * u.mm, radius=0.6 * u.mm, wavelength=850 * u.nm, optical_power=1 * u.mW)
    sensor = rt.SurfaceDetector.full_hemisphere_on_face(sample=sample, face="z_min", coordinates=(1, 0) * u.mm, radius=0.6 * u.mm)
    boundaries = rt.Boundaries.uniform(condition=rt.RobinBoundary(effective_reflectance=0))
    records = []
    for nodes in (9, 17):
        mesh = rt.CartesianMesh.from_sample(sample=sample, shape=(nodes, nodes, (nodes + 1) // 2))
        for method, preconditioner in [("lu", "auto"), ("ldlt", "auto"), ("cg", "jacobi"), ("cg", "amg"), ("matrix_free", "none")]:
            sim = rt.Simulation(medium=sample, source=source, detectors={"probe": sensor}, mesh=mesh, solver=rt.P1(boundaries=boundaries, linear_solver=method, preconditioner=preconditioner))
            elapsed = []
            for _ in range(3):
                start = perf_counter()
                result = sim.run()
                elapsed.append(perf_counter() - start)
            tracemalloc.start()
            result = sim.run()
            _, peak = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            power = result.detector_power["probe"].to("W").magnitude
            if method == "lu":
                reference = power
            np.testing.assert_allclose(power, reference, atol=0, rtol=1e-7)
            records.append(dict(mesh=mesh.shape, method=method, preconditioner=preconditioner, median_seconds=float(np.median(elapsed)), peak_traced_bytes=peak, power_W=power, relative_difference=abs(power / reference - 1), residual=result.linear_relative_residual))
    print(json.dumps(dict(platform=platform(), python=python_version(), optifem=version("OptiFEM"), momentrt=version("MomentRT"), records=records), indent=2, allow_nan=False))
