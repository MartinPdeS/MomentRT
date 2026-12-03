"""Compare steady P1 with published NIRFASTerFF reference solutions
=================================================================

Run four MomentRT simulations and compare them with archived outputs from
the CPU FEM solver in NIRFASTerFF 1.3.0
(`Cao et al., 2025 <https://doi.org/10.1117/1.JBO.30.11.115001>`_).
The package includes the original tetrahedra, optical properties, source
parameters, nodal fluence and 14 signed annular powers per case. This example
can run offline with MomentRT and its plotting dependencies.

All cases use a 4 × 4 × 2 mm box at 800 nm. The first two illuminate the top
with 1 mW, either uniformly or over a centred 200 µm diameter disk. The third
uses a wider off-centre disk, 1.7 mW and higher absorption. The fourth illuminates
the bottom uniformly with reduced scattering of 1 mm⁻¹ and a refractive index
of 1.4 against air. Each calculation uses the reference Robin coefficient.
"""

from __future__ import annotations


import matplotlib.pyplot as plt
import numpy as np
from MomentRT._nirfasterff import annular_powers, load_case

# %%
# Compare the fields and outgoing power
# -------------------------------------
# Solve on the saved nodes so there is no interpolation or fitted scale.
# The plot shows area-integrated power. The printed relative L2 error compares
# the fluence at every node, including nodes outside the source footprint.
# Each marker sits at the midpoint of a 0.1 mm annulus. Straight segments
# connect successive bins. Each panel has its own vertical scale.
fig, axes = plt.subplots(2, 2, figsize=(10, 6.7), sharex=True, layout="constrained")
for axis, (case, title) in zip(
    axes.flat,
    [
        ("uniform", "Uniform top illumination"),
        ("narrow_disk", "200 µm disk"),
        ("offset_disk", "Off-centre 1 mm disk"),
        ("reverse_uniform", "Uniform bottom illumination"),
    ],
    strict=True,
):
    simulation, reference_fluence, reference_power, edges, centre = load_case(name=case)
    result = simulation.run()
    measured = result.fluence.values.to("mW/mm^2").magnitude
    relative_error = np.linalg.norm(measured - reference_fluence) / np.linalg.norm(
        reference_fluence
    )
    print(f"{title}: relative nodal fluence error = {relative_error:.2e}")
    power = annular_powers(
        field=result.boundary_fields[simulation.source.face],
        edges_mm=edges,
        centre_mm=centre,
    )
    midpoints = (edges[:-1] + edges[1:]) / 2
    axis.plot(
        midpoints,
        reference_power,
        color="#215D73",
        linewidth=2.2,
        marker="o",
        markersize=6.5,
        markerfacecolor="white",
        markeredgewidth=1.5,
        label="NIRFASTerFF",
    )
    axis.plot(
        midpoints,
        power,
        color="#B95127",
        linestyle=(0, (3, 3)),
        linewidth=1.2,
        marker=".",
        markersize=4.5,
        label="MomentRT P1",
    )
    axis.axhline(0, color="#8F999C", linewidth=0.8, zorder=0)
    axis.set_title(title, loc="left", fontsize=12, fontweight="semibold", pad=8)
    axis.spines[["top", "right"]].set_visible(False)
    axis.spines[["left", "bottom"]].set_color("#A3ADB0")
    axis.grid(axis="y", color="#E1E6E7", linewidth=0.7)
    axis.set_axisbelow(True)
    axis.tick_params(color="#A3ADB0")
    axis.set_xlim(0, edges[-1])
    axis.set_xticks(np.arange(0, 1.41, 0.2))
fig.supxlabel("Radius from illumination centre (mm)")
fig.supylabel("Signed outgoing power per 0.1 mm annulus (mW)")
fig.legend(
    *axes[0, 0].get_legend_handles_labels(),
    loc="outside upper center",
    ncols=2,
    frameon=False,
    handlelength=3,
)

# %%
# The negative central value for the narrow disk is retained in both signed
# boundary fields. It illustrates a limitation of P1 near this source. Agreement
# checks the discrete diffusion solution and boundary-power convention for
# these meshes. Physical accuracy against transport requires a separate reference.
