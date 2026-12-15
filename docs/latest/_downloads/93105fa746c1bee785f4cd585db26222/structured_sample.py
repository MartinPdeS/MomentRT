"""
A heterogeneous layered sample
==============================

Build a synthetic optical phantom with three layers, two spherical inclusions,
and a box-shaped heterogeneity. Its materials are illustrative and assumed at
one wavelength. Positive z points into the sample. Then illuminate the sample
and inspect the finite-sample P1 fluence volume.
"""

# sphinx_gallery_thumbnail_path = '_static/images/gallery_systems/structured_sample.png'
import numpy as np
import plotly.graph_objects as go
import MomentRT
from MomentRT import (
    P1,
    Box,
    Material,
    RobinBoundary,
    Simulation,
    Sphere,
    StructuredMedium,
    TetrahedralMesh,
    UniformSurfaceSource,
    ureg,
)

# %%
# Optical materials
# -----------------
# Use explicit unit-bearing optical coefficients. These values are illustrative.

background = Material(
    phase_function=MomentRT.phase_function.HenyeyGreenstein(),
    absorption=0.01 / ureg.millimeter,
    reduced_scattering=0.8 / ureg.millimeter,
    refractive_index=1.4,
)

epidermal_material = Material(
    phase_function=MomentRT.phase_function.HenyeyGreenstein(),
    absorption=0.1 / ureg.millimeter,
    reduced_scattering=1.5 / ureg.millimeter,
    refractive_index=1.4,
)

papillary_material = Material(
    phase_function=MomentRT.phase_function.HenyeyGreenstein(),
    absorption=0.04 / ureg.millimeter,
    reduced_scattering=1.3 / ureg.millimeter,
    refractive_index=1.4,
)

reticular_material = Material(
    phase_function=MomentRT.phase_function.HenyeyGreenstein(),
    absorption=0.02 / ureg.millimeter,
    reduced_scattering=0.9 / ureg.millimeter,
    refractive_index=1.4,
)

inclusion_material = Material(
    phase_function=MomentRT.phase_function.HenyeyGreenstein(),
    absorption=0.18 / ureg.millimeter,
    reduced_scattering=1.6 / ureg.millimeter,
    refractive_index=1.4,
)

second_inclusion_material = Material(
    phase_function=MomentRT.phase_function.HenyeyGreenstein(),
    absorption=0.08 / ureg.millimeter,
    reduced_scattering=2.0 / ureg.millimeter,
    refractive_index=1.4,
)

box_material = Material(
    phase_function=MomentRT.phase_function.HenyeyGreenstein(),
    absorption=0.06 / ureg.millimeter,
    reduced_scattering=0.6 / ureg.millimeter,
    refractive_index=1.4,
)

# %%
# Finite sample extent
# --------------------
# Set the lower corner and full dimensions. Positive z points into the sample.

sample = StructuredMedium(
    origin=(-5, -5, 0) * ureg.millimeter,
    size=(10, 10, 5) * ureg.millimeter,
)

sample.add_background(
    material=background,
)

# %%
# Stack background layers
# -----------------------
# Each layer starts below the preceding one. The remaining depth keeps the
# explicitly configured background material.

sample.add_layer(
    name="Epidermis",
    thickness=0.2 * ureg.millimeter,
    material=epidermal_material,
)

sample.add_layer(
    name="Papillary layer",
    thickness=0.8 * ureg.millimeter,
    material=papillary_material,
)

# %%
# Add a deeper layer and three localized regions
# ----------------------------------------------
# The two spheres overlap layer interfaces. The box intersects the y=0 section.
# Batch insertion makes the region replacement order explicit.

sample.add_layer(
    name="Reticular layer",
    thickness=2.0 * ureg.millimeter,
    material=reticular_material,
)

absorbing_inclusion = Sphere(
    name="Absorbing inclusion",
    center=np.array([-1.3, 0, 1.8]) * ureg.millimeter,
    radius=0.65 * ureg.millimeter,
    material=inclusion_material,
)

scattering_inclusion = Sphere(
    name="Scattering inclusion",
    center=np.array([1.5, 0, 2.5]) * ureg.millimeter,
    radius=0.5 * ureg.millimeter,
    material=second_inclusion_material,
)

rectangular_region = Box(
    name="Rectangular heterogeneity",
    origin=(-4, -1.25, 3.3) * ureg.millimeter,
    size=(1.5, 2.5, 0.9) * ureg.millimeter,
    material=box_material,
)

sample.add_structures(
    absorbing_inclusion,
    scattering_inclusion,
    rectangular_region,
)

# %%
# Explore the sample in 3D
# ------------------------
# Rotate the geometry and toggle regions in the legend. Transparent surfaces
# show primitive boundaries; the section below resolves overlaps.

figure = sample.plot(
    show=False,
)

# %%
# Configure a finite-sample solve
# ---------------------------------
# Use equal refractive indices across all regions because internal refraction
# at refractive-index jumps is outside the current continuous-fluence FEM model.

mesh = TetrahedralMesh.from_sample(
    sample=sample,
    resolution=0.6 * ureg.millimeter,
)

source = UniformSurfaceSource(
    face="z_min",
    wavelength=970 * ureg.nanometer,
    optical_power=1 * ureg.milliwatt,
)

boundary = RobinBoundary(
    effective_reflectance=0.5,
)

solver = P1(
    boundaries=MomentRT.Boundaries.uniform(condition=boundary),
)

simulation = Simulation(
    medium=sample,
    source=source,
    mesh=mesh,
    solver=solver,
)

# %%
# Solve and inspect fluence in 3D
# ----------------------------------
# The volume interpolates the nodal fluence onto a separate display grid.
# Refine the tetrahedral mesh to assess spatial accuracy.

result = simulation.run()

# %%
fluence_figure = result.fluence.plot(
    view="volume",
    scale="log",
    opacity=0.8,
    display_resolution=0.4 * ureg.millimeter,
    show=False,
)


# %%
# Compare depth profiles through the inclusions
# ---------------------------------------------
# Rotate the sample to locate the three paths at y = 0 mm. The curves and
# the volume share a logarithmic fluence-rate scale. Shaded bands indicate
# the nominal layer depths. The buttons change only the fluence surfaces.

profile_figure = sample.plot(show=False, opacity=0.11)
volume = go.Volume(fluence_figure.data[0])
volume.update(
    surface_count=8,
    colorbar=dict(x=0.46, y=0.51, len=0.64, thickness=12, title="W/m²"),
    hovertemplate="%{customdata:.3g} W/m²<extra></extra>",
    lighting=dict(ambient=0.85, diffuse=0.35, specular=0, fresnel=0),
)
volume_index = len(profile_figure.data)
profile_figure.add_trace(volume)
for outline in fluence_figure.data[1:]:
    if outline.visible:
        profile_figure.add_trace(outline)
field_indices = list(range(volume_index, len(profile_figure.data)))
# Sample three vertical lines directly on the original tetrahedra. The
# 251 depths in millimeters set the display spacing, not the solver resolution.
depths = np.linspace(0, 5, 251)
locations = [-1.3, 0, 1.5]
points = np.zeros((3, len(depths), 3))
points[:, :, 0] = np.array(locations)[:, None]
points[:, :, 2] = depths
profiles = result.fluence.mesh._interpolate(
    points=points * ureg.mm,
    values=result.fluence.values.to("W/m^2").magnitude,
)
for index, (x, label, color, dash) in enumerate(
    zip(
        locations,
        ["Absorber", "Center", "Scatterer"],
        ["#a22d51", "#243b60", "#00877f"],
        ["solid", "dash", "dot"],
        strict=True,
    )
):
    name = f"{label}  ·  x = {x:g} mm"
    profile_figure.add_trace(
        go.Scatter3d(
            x=[x, x],
            y=[0, 0],
            z=[0, 5],
            mode="lines",
            name=name,
            line=dict(color=color, width=5, dash=dash),
            legendgroup=label,
            showlegend=False,
            hoverinfo="skip",
        )
    )
    profile_figure.add_trace(
        go.Scatter(
            x=depths,
            y=profiles[index],
            mode="lines",
            name=name,
            line=dict(color=color, width=3, dash=dash),
            legendgroup=label,
            legend="legend2",
            hovertemplate="%{y:.3g} W/m²<extra>" + label + "</extra>",
        )
    )
for top, bottom, color in [(0, 0.2, "#e5ad79"), (0.2, 1, "#cb7582"), (1, 3, "#edcc71"), (3, 5, "#a7b5c8")]:
    profile_figure.add_vrect(x0=top, x1=bottom, fillcolor=color, opacity=0.15, line_width=0, layer="below")
profile_figure.update_layout(
    title=dict(
        text="<b>Fluence rate in the layered sample</b><br><sup>970 nm   ·   1 mW uniform illumination at z = 0   ·   P1 diffusion</sup>",
        x=0.035,
        y=0.96,
        font_size=24,
    ),
    font=dict(family="Arial", color="#203249", size=13),
    autosize=True,
    height=740,
    margin=dict(l=25, r=45, t=105, b=115),
    scene=dict(
        domain=dict(x=[0, 0.46], y=[0.13, 0.99]),
        camera=dict(eye=dict(x=1.32, y=1.94, z=1.12)),
        aspectmode="data",
    ),
    xaxis=dict(domain=[0.606, 0.988], range=[0, 5], title="Depth z [mm]", dtick=1, anchor="y"),
    yaxis=dict(
        domain=[0.195, 0.85],
        type="log",
        title="Fluence rate [W/m²]",
        tickvals=[2, 3, 5, 10, 20, 30, 50],
        ticktext=["2", "3", "5", "10", "20", "30", "50"],
        anchor="x",
    ),
    legend=dict(
        title_text="",
        orientation="h",
        x=0.01,
        y=0.10,
        yanchor="top",
        font_size=11,
        entrywidth=156,
        entrywidthmode="pixels",
    ),
    legend2=dict(orientation="h", x=0.59, y=-0.065, yanchor="top", font_size=11),
    hovermode="x unified",
    updatemenus=[
        dict(
            type="buttons",
            direction="right",
            x=0.01,
            y=1.02,
            xanchor="left",
            yanchor="top",
            buttons=[
                dict(
                    label=label,
                    method="restyle",
                    args=[
                        {
                            "opacity": [value] + [float(value > 0)] * (len(field_indices) - 1),
                            "showscale": [value > 0] + [False] * (len(field_indices) - 1),
                        },
                        field_indices,
                    ],
                )
                for label, value in [("Dense", 0.8), ("Faint", 0.09), ("Translucent", 0.28), ("Opaque", 1), ("Geometry only", 0)]
            ],
        )
    ],
)
profile_figure.add_annotation(
    x=0.606,
    y=0.96,
    xanchor="left",
    xref="paper",
    yref="paper",
    text="<b>Depth profiles at y = 0 mm</b>",
    font_size=18,
    showarrow=False,
)
profile_figure.add_annotation(
    x=0.01,
    y=-0.17,
    xanchor="left",
    xref="paper",
    yref="paper",
    text="Linear interpolation on the 0.6 mm target mesh  ·  251 samples per profile  ·  Illustrative simulation",
    font_size=12,
    showarrow=False,
)


# %%
# Inspect the resolved cross-section
# ----------------------------------
# Unlike transparent construction surfaces, this map resolves material
# replacement. The y=0 plane intersects both spheres and the box.

section_figure = sample.plot_section(
    normal="y",
    position=0 * ureg.millimeter,
    show=False,
)


# %%
# Inspect the modeled geometry
# ----------------------------
# This view shows the configured geometry and instrument footprints.

gallery_system_figure = simulation.plot_system(show=False)
