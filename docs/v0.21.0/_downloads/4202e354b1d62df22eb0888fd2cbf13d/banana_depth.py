"""
Explore the sensitivity banana in 3D
====================================

Rotate a 6 mm source–detector pair and change the lowest visible
sensitivity. Then slice the same volume parallel to the skin surface.
The three-layer skin properties are illustrative. This steady-state P1
model estimates a local derivative at 850 nm.
"""

# sphinx_gallery_thumbnail_path = '_static/images/gallery_systems/banana_depth.png'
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
density = study.sensitivities["contact"].absorption_density().to("1/mm**2")
print(f"Collected power = {power.to('nW'):.3f~P}")

# %%
# Find the bridge between the contacts
# -------------------------------------
# Drag to rotate the volume. Raise the lower limit until the two ends
# separate. The bridge vanishes because the midpoint is less sensitive
# than the contact regions. Changing this display threshold leaves the
# underlying derivative and the detector power unchanged.
#
# The upper limit stays fixed at 1.06 mm⁻². The shells interpolate
# between cell centers. They show positive levels of the fractional
# power loss density, not photon paths or a probability distribution.

thresholds = [0.10, 0.18, 0.26, 0.34, 0.42, 0.50, 0.65, 0.80]
gallery_system_figure = study.plot_banana(
    levels=np.array([thresholds[2], 1.06]) / ureg.mm**2,
    layers=False,
    show=False,
)
gallery_system_figure.layout.updatemenus = []
gallery_system_figure.update_layout(
    title_text="Absorption sensitivity · 6 mm spacing",
    scene_camera_eye=dict(x=0.35, y=-1.92, z=0.46),
    scene_camera_center=dict(x=0, y=0, z=-0.08),
    scene_zaxis_title="Depth (mm)",
    sliders=[
        dict(
            active=2,
            x=0.08,
            len=0.84,
            currentvalue=dict(prefix="Lowest visible level   ", suffix=" mm⁻²"),
            steps=[
                dict(
                    label=f"{level:.2f}",
                    method="restyle",
                    args=[{"isomin": level}, [0]],
                )
                for level in thresholds
            ],
        )
    ],
)

# %%
# Look down through the skin
# ---------------------------
# Move the slider from the near-surface contacts into the dermis
# (0.2–1.7 mm), then into the hypodermis. Each pixel represents one
# Cartesian cell. The plot keeps the same signed color scale at all
# depths. Hover to read the cell average before any display scaling.

lateral, transverse, depth = [start + (np.arange(count - 1) + 0.5) * step for start, count, step in zip(mesh.origin.to("mm").magnitude, mesh.shape, mesh.spacing.to("mm").magnitude)]
values = density.magnitude
midpoint = values[np.abs(lateral) < 0.2][:, np.abs(transverse) < 0.25].mean(axis=(0, 1))
peak = int(midpoint.argmax())
print(f"Central four cells peak at {depth[peak]:.2f} mm with {midpoint[peak]:.3f} mm⁻²")

sections = go.Figure()
for index, position in enumerate(depth):
    sections.add_heatmap(
        x=lateral,
        y=transverse,
        z=values[:, :, index].T,
        visible=index == peak,
        coloraxis="coloraxis",
        hovertemplate="x = %{x:.2f} mm<br>y = %{y:.2f} mm<br>Sensitivity = %{z:.5f} mm⁻²<extra></extra>",
    )
for center, label in ((-3, "Source"), (3, "Detector")):
    sections.add_shape(
        type="circle",
        x0=center - 0.5,
        x1=center + 0.5,
        y0=-0.5,
        y1=0.5,
        line=dict(color="white", dash="dot"),
    )
    sections.add_annotation(x=center, y=0.8, text=label, showarrow=False, font_color="white")
sections.update_layout(
    template="plotly_white",
    title="Horizontal slices · dotted circles project the contacts",
    xaxis_title="Lateral position x (mm)",
    yaxis=dict(title="Transverse position y (mm)", scaleanchor="x", constrain="domain"),
    coloraxis=dict(
        cmin=values.min(),
        cmax=values.max(),
        colorscale=[[0, "#0b1230"], [0.06, "#48328b"], [0.15, "#d94b67"], [0.36, "#ffb451"], [1, "#ffffd9"]],
        colorbar=dict(title="Sensitivity<br>(mm⁻²)", thickness=14),
    ),
    sliders=[
        dict(
            active=peak,
            pad=dict(t=55),
            currentvalue=dict(prefix="Depth   ", suffix=" mm"),
            steps=[
                dict(
                    label=f"{position:.2f}",
                    method="update",
                    args=[{"visible": [other == index for other in range(len(depth))]}],
                )
                for index, position in enumerate(depth)
            ],
        )
    ],
)

# %%
# Compare this midpoint maximum with the ridge in :doc:`adjoint_banana`.
# Neither gives a cutoff depth. Weaker sensitivity extends below the peak.
