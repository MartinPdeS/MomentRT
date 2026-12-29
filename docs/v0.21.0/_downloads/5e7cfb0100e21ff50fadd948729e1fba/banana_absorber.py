"""
Move a small absorber through the banana
========================================

How much power would a detector lose if a small patch became more
absorbing? Compare three offsets from the source–detector axis using
a single sensitivity calculation.
The three-layer skin properties are illustrative. This steady-state P1
model estimates a local derivative at 850 nm.
"""

# sphinx_gallery_thumbnail_path = '_static/images/gallery_systems/banana_absorber.png'
from __future__ import annotations
from itertools import product
import numpy as np
from plotly import graph_objects as go
import MomentRT as rt
from MomentRT.models.skin import ShimojoThreeLayer850nm

ureg = rt.ureg
sample = ShimojoThreeLayer850nm(
    origin=(-5, -3, 0) * ureg.mm,
    size=(10, 6, 4) * ureg.mm,
)
source = rt.SurfaceSource.on_face(
    sample=sample,
    face="z_min",
    coordinates=(-3, 0) * ureg.mm,
    radius=0.5 * ureg.mm,
    wavelength=850 * ureg.nm,
    optical_power=1 * ureg.mW,
)
detector = rt.SurfaceDetector.full_hemisphere_on_face(
    sample=sample,
    face="z_min",
    coordinates=(3, 0) * ureg.mm,
    radius=0.5 * ureg.mm,
)

# %%
# Solve on an interface-aligned grid
# -----------------------------------
# Depth increases into the sample. The 0.1 mm vertical spacing places
# nodes at both interfaces, 0.2 and 1.7 mm below the contacts. The
# transposed solve reuses the forward factorization.

mesh = rt.CartesianMesh.from_sample(
    sample=sample,
    shape=(51, 25, 41),
)
boundaries = rt.Boundaries.uniform(
    condition=rt.RobinBoundary(effective_reflectance=0),
)
result = rt.Simulation(
    medium=sample,
    mesh=mesh,
    solver=rt.P1(boundaries=boundaries, retain_adjoint=True),
    source=source,
    detectors={"contact": detector},
).run()
power = result.detectors["contact"].collected_power
study = result.sensitivities()
density = study.sensitivities["contact"].absorption_density().to("1/mm**2")
print(f"Collected power = {power.to('nW'):.3f~P}")

# %%
# Place a test patch
# ------------------
# Center a 0.8 × 0.5 × 0.2 mm patch halfway between the contacts in x.
# The wireframe marks the central placement at 1.2 mm depth. The patch is
# a proposed perturbation. The forward solve used the unmodified skin.

gallery_system_figure = study.plot_banana(
    levels=np.array([0.26, 1.06]) / ureg.mm**2,
    layers=False,
    show=False,
)
gallery_system_figure.layout.updatemenus = []
half_width = np.array([0.4, 0.25, 0.1])  # mm
corners = np.array(list(product((-1, 1), repeat=3))) * half_width + [0, 0, 1.2]
edges = []
for index, corner in enumerate(corners):
    for bit in (1, 2, 4):
        if not index & bit:
            edges.extend([corner, corners[index | bit], [np.nan] * 3])
x, y, z = np.array(edges).T
gallery_system_figure.add_scatter3d(
    x=x,
    y=y,
    z=z,
    mode="lines",
    line=dict(width=6, color="#009e95"),
    name="Test patch",
    hoverinfo="name",
)

# %%
# Translate the patch without solving again
# ------------------------------------------
# For each placement, sum the signed sensitivity over the patch and
# multiply by cell volume, absorption change and baseline power. The
# product estimates the power lost to first order. Use the same physical
# patch size at every offset. Each placement is a separate prediction.

lateral, transverse, depth = [start + (np.arange(count - 1) + 0.5) * step for start, count, step in zip(mesh.origin.to("mm").magnitude, mesh.shape, mesh.spacing.to("mm").magnitude)]
cell_volume = np.prod(mesh.spacing.to("mm").magnitude) * ureg.mm**3
change = 0.001 / ureg.mm
centers = (depth[:-1] + depth[1:]) / 2
response = go.Figure()
for offset, color, symbol in ((0, "#7233af", "circle"), (0.75, "#c54512", "diamond"), (1.5, "#007875", "square")):
    footprint = (np.abs(lateral[:, None]) < half_width[0]) & (np.abs(transverse[None, :] - offset) < half_width[1])
    patch_volume = 2 * footprint.sum() * cell_volume
    np.testing.assert_allclose(patch_volume.to("mm**3").magnitude, np.prod(2 * half_width))
    per_slice = density[footprint].sum(axis=0) * cell_volume
    loss = (power * change * (per_slice[:-1] + per_slice[1:])).to("pW")
    largest = int(loss.magnitude.argmax())
    print(f"Offset {offset:g} mm · largest loss {loss[largest]:.3f~P} at {centers[largest]:.2f} mm")
    response.add_scatter(
        x=centers,
        y=loss.magnitude,
        name=f"y = {offset:g} mm",
        mode="lines+markers",
        line=dict(color=color, width=3),
        marker=dict(symbol=symbol, size=6),
        hovertemplate="Center depth = %{x:.2f} mm<br>Power loss = %{y:.3f} pW<extra>%{fullData.name}</extra>",
    )
for interface in (0.2, 1.7):
    response.add_vline(x=interface, line_dash="dot", line_color="#74839b")
response.update_layout(
    template="plotly_white",
    title="Predicted loss for a 0.001 mm⁻¹ absorption increase",
    xaxis_title="Patch center depth (mm)",
    yaxis_title="Predicted power loss (pW)",
    legend=dict(orientation="h"),
)

# %%
# The dotted lines mark the skin interfaces. A patch centered on an
# interface perturbs both neighboring layers. Large absorption changes
# can reshape the field and require a new forward solve. For a numerical
# check using two additional simulations, see :doc:`adjoint_spacing`.
