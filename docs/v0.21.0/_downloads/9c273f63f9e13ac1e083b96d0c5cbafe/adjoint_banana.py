"""
Map the sensitivity banana in three-layer skin
==============================================

Where would a small increase in absorption most reduce the detected power?
A source and detector 6 mm apart produce a curved sensitivity band at
850 nm. This is a derivative of a steady-state P1 prediction, not a photon
trajectory. The Shimojo preset uses illustrative ex vivo optical properties.
"""

# sphinx_gallery_thumbnail_path = '_static/images/gallery_systems/adjoint_banana.png'
from __future__ import annotations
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
sensitivity = study.sensitivities["contact"]
print(f"Collected power = {power.to('nW'):.3f~P}")
print(f"Adjoint residual = {sensitivity.linear_relative_residual:.2e}")

# %%
# Rotate the sensitivity banana
# -----------------------------
# Drag to rotate and use the layer legend to look through the skin.
# The shells connect cells with equal sensitivity. The white dots
# trace the central ridge. Positive levels show where adding absorption
# reduces the signal. The signed calculation below includes all cells.
#
# Try :doc:`banana_depth` to change the shell threshold and slice the
# volume, or :doc:`banana_absorber` to predict a detector response.

gallery_system_figure = study.plot_banana(
    levels=np.array([0.26, 1.06]) / ureg.mm**2,
    show=False,
)

# %%
# Turn element derivatives into a section
# ----------------------------------------
# For a small uniform absorption change in one bin, its fractional loss
# is approximately the plotted density times the bin volume times the
# absorption change. The minus sign makes a decrease in power positive.
# Include the absorption dependence of the diffusion coefficient by using
# the full adjoint derivative. Keep its sign even near the outer boundaries.
#
# Average the two central rows of cells across y. All bin faces coincide
# with grid planes, so no tetrahedra straddle the averaging boundaries.

cells = sensitivity.absorption_density().to("1/mm**2")
lateral, transverse, depth = [start + (np.arange(count - 1) + 0.5) * step for start, count, step in zip(mesh.origin.to("mm").magnitude, mesh.shape, mesh.spacing.to("mm").magnitude)]
density = cells.magnitude[:, np.abs(transverse) < 0.25, :].mean(axis=1).T

# %%
# Trace the most sensitive depth between the contacts
# ---------------------------------------------------
# Each white marker shows the largest value in one lateral column.
# The two central columns bracket x = 0. The color ramp gives extra
# contrast to weak signals. Hover for signed values before interpolation.

between = np.abs(lateral) < 3
ridge = depth[density[:, between].argmax(axis=0)]
midpoint = depth[density[:, np.abs(lateral) < 0.2].mean(axis=1).argmax()]
print(f"Midpoint peak depth = {midpoint:.2f} mm")

banana = go.Figure()
banana.add_heatmap(
    x=lateral,
    y=depth,
    z=density,
    zsmooth="best",
    zmin=-0.001,
    zmax=2.8,
    colorscale=[
        [0, "#0b1230"],
        [0.025, "#212560"],
        [0.06, "#48328b"],
        [0.105, "#90348b"],
        [0.15, "#d94b67"],
        [0.17, "#f97b4c"],
        [0.36, "#ffb451"],
        [0.6, "#ffde7c"],
        [1, "#ffffd9"],
    ],
    colorbar=dict(
        title="Sensitivity<br>(mm⁻²)",
        tickvals=[0, 0.4, 0.8, 1.2, 1.6, 2, 2.4, 2.8],
        thickness=15,
    ),
    hovertemplate="x = %{x:.2f} mm<br>Depth = %{y:.2f} mm<br>Sensitivity = %{z:.5f} mm⁻²<extra></extra>",
)
for boundary in (0.2, 1.7):
    banana.add_hline(y=boundary, line_color="rgba(255,255,255,0.65)", line_dash="dot", line_width=1.5)
for layer, center in (("Epidermis", 0.1), ("Dermis", 0.95), ("Hypodermis", 2.85)):
    banana.add_annotation(
        x=-4.92,
        y=center,
        text=layer,
        xanchor="left",
        font=dict(color="white", size=13),
        showarrow=False,
    )
for center, label, color in ((-3, "Source", "#bc510b"), (3, "Detector", "#007677")):
    banana.add_shape(
        type="line",
        x0=center - 0.5,
        x1=center + 0.5,
        y0=0,
        y1=0,
        line=dict(color=color, width=9),
    )
    banana.add_annotation(
        x=center,
        y=0,
        yshift=7,
        yanchor="bottom",
        text=f"<b>{label}</b>",
        font=dict(color=color, size=15),
        showarrow=False,
    )
banana.add_scatter(
    x=lateral[between],
    y=ridge,
    mode="lines+markers",
    line=dict(color="#281844", width=2),
    marker=dict(size=6, color="white", line=dict(color="#281844", width=1)),
    hovertemplate="Peak at %{y:.2f} mm<extra></extra>",
    showlegend=False,
)
banana.add_annotation(
    x=0,
    y=midpoint,
    text=f"<b>{midpoint:.2f} mm</b> midpoint peak",
    ax=0,
    ay=105,
    arrowcolor="white",
    arrowhead=2,
    font=dict(color="white", size=14),
    bgcolor="#121a3b",
    borderpad=5,
)
banana.update_layout(
    template="plotly_white",
    title=dict(
        text="<b>Absorption sensitivity in three-layer skin</b><br><sup>850 nm   ·   6 mm spacing   ·   White dots mark the peak at each lateral position</sup>",
        x=0.065,
        y=0.96,
    ),
    font=dict(family="Arial", color="#172841", size=14),
    margin=dict(t=114, b=62, l=75, r=35),
    xaxis=dict(title="Lateral position (mm)", range=[-5, 5], dtick=1),
    yaxis=dict(title="Depth (mm)", range=[4, 0], dtick=0.5),
)

# %%
# This ridge describes a 0.50 mm thick central strip. Sensitivity extends
# below the peak. For the response of a complete layer, sum over all y as
# in :doc:`adjoint_spacing`. Contact discretization, boundary conditions and
# the P1 approximation limit the interpretation of near-surface values.
