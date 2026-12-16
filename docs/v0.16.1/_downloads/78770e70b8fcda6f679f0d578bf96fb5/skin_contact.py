"""
Simulate a contact sensor on layered skin
=========================================

Build an illustrative three-layer skin sample, generate a tetrahedral mesh,
and calculate diffuse fluence and the power reaching a contact detector. The
material coefficients describe one ex vivo dataset near 850 nm, not a
universal or patient-specific skin model. P1 and the Lambertian detector model
are approximations and require independent validation for the intended sensor.
"""

# sphinx_gallery_thumbnail_path = '_static/images/gallery_systems/skin_contact.png'
import MomentRT as rt
from MomentRT.models.skin import ShimojoThreeLayer850nm

ureg = rt.ureg

# %%
# Build the sample and contact sensor
# -----------------------------------
# The preset uses 0.2 mm epidermis, 1.5 mm dermis, and a hypodermis background.
# This 4 mm sample clips the requested hypodermis layer to 2.3 mm. Source
# optical power is diffuse power already coupled into the tissue.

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

# %%
# Configure the mesh and solver
# ------------------------------
# Refine near the contacts to sample their circular footprints. The plot
# displays a subset of tetrahedral edges, not every element. Resolution and
# source/detector sampling need a separate mesh-convergence study.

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

# %%
# Check the setup
# ---------------
# Before running a new configuration, inspect its assumptions and sampled
# footprints with this independent check.

print(simulation.validate().summary())

# %%
# Inspect the solution
# --------------------
# Review detector measurements, energy balance, and numerical diagnostics.
# Check mesh convergence separately when interpreting a detector prediction.

print(result.summary())
system_figure = simulation.plot_system(show=False)
mesh_figure = mesh.plot(max_edges=4000, show=False)

# %%
# A few nodes in the weak tail can have negative values on this mesh.
# These are discretization errors. Use a linear scale to preserve the
# computed range and inspect the minimum before interpreting the tail.

print(f"Minimum nodal fluence rate: {result.fluence.values.min():~P}")
gallery_system_figure = result.fluence.plot(
    view="volume",
    scale="linear",
    display_resolution=0.3 * ureg.mm,
    opacity=0.3,
    overlays=[source, detector],
    show=False,
)
