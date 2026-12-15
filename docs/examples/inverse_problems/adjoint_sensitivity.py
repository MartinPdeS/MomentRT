"""
Which depths affect a contact detector?
========================================

Use one P1 adjoint solve to predict how a thin absorbing layer changes the
collected optical power. Compare that prediction with a second forward run.
The coefficients describe an illustrative scattering slab.
"""

# sphinx_gallery_thumbnail_path = '_static/images/gallery_systems/adjoint_sensitivity.png'
import numpy as np
from plotly import graph_objects as go
import MomentRT as rt

ureg = rt.ureg

# %%
# Place two contacts on the top surface
# -------------------------------------
# The top millimetre starts with the same properties as the background.
# The interface coincides with a mesh plane, so the top layer can be selected
# exactly from tetrahedron centroids.

sample = rt.StructuredMedium(
    origin=(-3, -3, 0) * ureg.mm,
    size=(6, 6, 3) * ureg.mm,
)
material = rt.Material(
    absorption=0.05 / ureg.mm,
    reduced_scattering=1.5 / ureg.mm,
    refractive_index=1.4,
    phase_function=rt.Isotropic(),
)
sample.add_background(material=material)
source = rt.SurfaceSource.on_face(
    sample=sample,
    face="z_min",
    coordinates={"x": -1 * ureg.mm, "y": 0 * ureg.mm},
    radius=0.6 * ureg.mm,
    wavelength=850 * ureg.nm,
    optical_power=1 * ureg.mW,
)
detector = rt.SurfaceDetector.full_hemisphere_on_face(
    sample=sample,
    face="z_min",
    coordinates={"x": 1 * ureg.mm, "y": 0 * ureg.mm},
    radius=0.6 * ureg.mm,
)
mesh = rt.CartesianMesh.from_sample(sample=sample, shape=(25, 25, 13))
boundaries = rt.Boundaries.uniform(condition=rt.RobinBoundary(effective_reflectance=0))
simulation = rt.Simulation(
    medium=sample,
    mesh=mesh,
    solver=rt.P1(boundaries=boundaries, retain_adjoint=True),
    source=source,
    detectors={"contact": detector},
)
result = simulation.run()
baseline = result.detectors["contact"].collected_power
print(f"Baseline power = {baseline.to('uW'):~P}")
gallery_system_figure = result.fluence.plot(
    view="volume",
    opacity=0.25,
    overlays=[source, detector],
    show=False,
)

# %%
# Predict the signal change in each depth band
# --------------------------------------------
# The retained LU factors let us solve the transposed system once per detector.
# Both derivatives include each element's volume. Multiply by a coefficient
# change and sum over elements in a band to predict the power change if only
# that band is perturbed. The bars represent separate experiments.

sensitivity = result.sensitivity(detector=detector)
print(f"Adjoint residual = {sensitivity.linear_relative_residual:.2e}")
depth = sensitivity.positions[:, 2].to("mm").magnitude
increment = 0.001 / ureg.mm
edges = np.linspace(0, 3, 13)
profile = go.Figure()
for label, derivative in (
    ("Absorption", sensitivity.absorption),
    ("Reduced scattering", sensitivity.reduced_scattering),
):
    changes, _ = np.histogram(
        depth,
        bins=edges,
        weights=(derivative * increment).to("nW").magnitude,
    )
    profile.add_bar(
        x=(edges[:-1] + edges[1:]) / 2,
        y=changes,
        name=label,
        hovertemplate="Depth centre %{x:.3f} mm<br>Power change %{y:.3f} nW<extra>%{fullData.name}</extra>",
    )
profile.update_layout(
    title="Effect of a 0.001 mm⁻¹ increase in one 0.25 mm layer",
    xaxis_title="Depth below the contacts (mm)",
    yaxis_title="Predicted power change (nW)",
    barmode="group",
    template="plotly_white",
    legend=dict(orientation="h", y=-0.2),
)

# %%
# Check the prediction for the top millimetre
# -------------------------------------------
# Change absorption alone and keep the source, detector and mesh fixed.
# The adjoint estimate is first order, so a finite step leaves some error.
# Agreement checks the derivative of this discretized P1 model. Mesh
# convergence and transport accuracy require separate checks.

prediction = sensitivity.absorption[depth < 1].sum() * increment
sample.add_layer(
    name="Perturbed layer",
    thickness=1 * ureg.mm,
    material=rt.Material(
        absorption=material.absorption + increment,
        reduced_scattering=material.reduced_scattering,
        refractive_index=material.refractive_index,
        phase_function=rt.Isotropic(),
    ),
)
perturbed = rt.Simulation(
    medium=sample,
    mesh=mesh,
    solver=rt.P1(boundaries=boundaries),
    source=source,
    detectors={"contact": detector},
).run()
actual = perturbed.detectors["contact"].collected_power - baseline
print(f"Predicted change = {prediction.to('nW'):~P}")
print(f"Forward change = {actual.to('nW'):~P}")
print(f"Relative difference = {abs((prediction - actual) / actual).to('').magnitude:.2%}")
