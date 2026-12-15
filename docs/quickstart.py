import MomentRT as rt
from MomentRT.models.skin import ShimojoThreeLayer850nm

ureg = rt.ureg

sample = ShimojoThreeLayer850nm(
    origin=(-3, -3, 0) * ureg.mm,
    size=(6, 6, 4) * ureg.mm,
)

source = rt.SurfaceSource.on_face(
    sample=sample,
    face="z_min",
    coordinates={"x": -1 * ureg.mm, "y": 0 * ureg.mm},
    radius=0.8 * ureg.mm,
    wavelength=850 * ureg.nm,
    optical_power=1 * ureg.mW,
)

detector = rt.SurfaceDetector.full_hemisphere_on_face(
    sample=sample,
    face="z_min",
    coordinates={"x": 1 * ureg.mm, "y": 0 * ureg.mm},
    radius=0.8 * ureg.mm,
)

mesh = rt.TetrahedralMesh.from_sample(
    sample=sample,
    resolution=0.4 * ureg.mm,
)
mesh.refine_near(
    objects=[source, detector],
    resolution=0.2 * ureg.mm,
    distance=0.3 * ureg.mm,
)

solver = rt.P1(
    boundaries=rt.Boundaries.uniform(
        condition=rt.RobinBoundary(effective_reflectance=0),
    ),
)
simulation = rt.Simulation(
    medium=sample,
    source=source,
    mesh=mesh,
    solver=solver,
    detectors={"contact": detector},
)

result = simulation.run()
measurement = result.detectors["contact"]

print(f"Collected power: {measurement.collected_power.to('uW'):~P}")
