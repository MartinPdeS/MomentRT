"""
Find a hidden absorber from four illuminations
==============================================

Four possible sites lie 1 to 2 mm below the surface. Recover a change in
absorption at each site from 16 reflected powers. A second forward model
generates the observations. Both models use the same mesh and P1 physics,
so this experiment isolates the error from linearizing the response.
"""

# sphinx_gallery_thumbnail_path = '_static/images/gallery_systems/hidden_absorber.png'
from __future__ import annotations
from copy import deepcopy
from itertools import product
import numpy as np
from plotly import graph_objects as go
import MomentRT as rt

u = rt.ureg
sample = rt.StructuredMedium(origin=(-3, -3, 0) * u.mm, size=(6, 6, 4) * u.mm)
background = rt.Material(absorption=0.03 / u.mm, reduced_scattering=1 / u.mm, refractive_index=1.4, phase_function=rt.Isotropic())
sample.add_background(material=background)
sites = list(product((-1, 1), repeat=2))
perturbed = deepcopy(sample)
absorber = deepcopy(background)
absorber.absorption += 2 / u.m
perturbed.add_structures(rt.Box(origin=(0.5, -1.5, 1) * u.mm, size=(1, 1, 1) * u.mm, name="Hidden target", material=absorber))
mesh = rt.CartesianMesh.from_sample(sample=sample, shape=(13, 13, 9))
boundaries = rt.Boundaries.uniform(condition=rt.RobinBoundary(effective_reflectance=0))
detectors = {str(i): rt.SurfaceDetector.full_hemisphere_on_face(sample=sample, face="z_min", coordinates=(x, y + 0.5) * u.mm, radius=0.45 * u.mm) for i, (x, y) in enumerate(sites)}

# %%
# Illuminate each row of contacts in turn. Keep the four detector readings
# in insertion order for each source. All signals are noiseless here.
studies = []
measurements = []
for x, y in sites:
    source = rt.SurfaceSource.on_face(sample=sample, face="z_min", coordinates=(x, y - 0.5) * u.mm, radius=0.45 * u.mm, wavelength=850 * u.nm, optical_power=1 * u.mW)
    baseline = rt.Simulation(medium=sample, source=source, detectors=detectors, mesh=mesh, solver=rt.P1(boundaries=boundaries, retain_adjoint=True)).run()
    studies.append(baseline.sensitivities())
    observed = rt.Simulation(medium=perturbed, source=source, detectors=detectors, mesh=mesh, solver=rt.P1(boundaries=boundaries)).run()
    measurements.extend(observed.detector_power[name].to("W").magnitude for name in detectors)

# %%
# Assign each tetrahedron to a candidate cube or fix it to the background.
# The assumed 1 pW uncertainty sets the weight of the data term.
positions = studies[0].sensitivities["0"].positions.to("mm").magnitude
labels = np.full(len(positions), -1)
for index, (x, y) in enumerate(sites):
    labels[np.all(abs(positions - [x, y, 1.5]) < 0.5, axis=1)] = index
problem = rt.Reconstruction(studies=studies, labels=labels, measurements=np.array(measurements) * u.W, noise=np.ones(len(measurements)) * u.pW, scale=2 / u.m)
estimate = problem.solve(strength=1, positive=True)
change = estimate.change.to("1/m").magnitude
print("Rank", estimate.rank, "Converged", estimate.converged)
print("Estimated absorption changes in inverse metres", change)
assert estimate.converged and estimate.rank == 4 and np.argmax(change) == 2

# %%
# The site at x = 1 mm and y = −1 mm contains the 2 m⁻¹ increment.
# These four estimates assume known candidate positions and depth.
# More unknowns can make the measurements insufficient for a unique fit.
gallery_system_figure = rt.plotting.plot_clip(field=observed.fluence, lower=(-3, -3, 0) * u.mm, upper=(1.5, 3, 4) * u.mm, show=False)

# %%
# Compare the four recovered coefficients on a common scale.
recovered_map = go.Figure(go.Heatmap(x=[-1, 1], y=[-1, 1], z=change.reshape(2, 2).T, colorscale="Viridis", zmin=0, zmax=2, texttemplate="%{z:.3f}", colorbar_title="Δμₐ (m⁻¹)", xgap=4, ygap=4))
recovered_map.update_layout(template="plotly_white", title="Recovered absorption at 1.5 mm depth", xaxis_title="x (mm)", yaxis_title="y (mm)", yaxis_scaleanchor="x")
