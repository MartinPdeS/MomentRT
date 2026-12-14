"""
How does detector spacing change layer sensitivity?
===================================================

Compare three contact detectors on the same 850 nm three-layer skin model.
One steady-state P1 forward solve and three adjoints give nine layer
derivatives. Two additional forward solves check all three dermal derivatives.
The optical properties are illustrative ex vivo values.
"""

# sphinx_gallery_thumbnail_path = '_static/images/gallery_systems/adjoint_spacing.png'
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

# %%
# Share the forward field
# -----------------------
# The source is at x = −3 mm. Moving only the detector preserves the
# forward problem. The finite slab and its boundaries also affect the result.

detectors = {
    f"{spacing} mm": rt.SurfaceDetector.full_hemisphere_on_face(
        sample=sample,
        face="z_min",
        coordinates=(spacing - 3, 0) * ureg.mm,
        radius=0.5 * ureg.mm,
    )
    for spacing in (2, 4, 6)
}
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
    detectors=detectors,
).run()
gallery_system_figure = result.fluence.plot(
    view="volume",
    scale="log",
    overlays=[source, *detectors.values()],
    opacity=0.25,
    show=False,
)

# %%
# Compare fractional power changes
# --------------------------------
# Sum over the **entire** layer. The element derivatives already include
# volume. Dividing by each detector's baseline power gives a logarithmic
# derivative in mm. Multiplying by a small absorption increase in inverse mm
# estimates the fractional loss. Larger fractional losses can accompany
# much smaller absolute signals.

edges = [0, 0.2, 1.7, 4]
responses = []
for name, detector in detectors.items():
    sensitivity = result.sensitivity(detector=detector)
    power = result.detectors[name].collected_power
    layer_loss, _ = np.histogram(
        sensitivity.positions[:, 2].to("mm").magnitude,
        bins=edges,
        weights=(-sensitivity.absorption / power).to("mm").magnitude,
    )
    responses.append(layer_loss)
    print(f"{name} spacing, collected power = {power.to('nW'):.3f~P}")

comparison = go.Figure()
for label, values, color in zip(
    ("Epidermis", "Dermis", "Hypodermis"),
    np.array(responses).T,
    ("#e69b35", "#087f83", "#6154ab"),
):
    comparison.add_bar(
        name=label,
        x=list(detectors),
        y=values,
        marker_color=color,
        hovertemplate="%{x} spacing · %{y:.3f} mm<extra>%{fullData.name}</extra>",
    )
comparison.update_layout(
    title="Layer sensitivity at 850 nm",
    xaxis_title="Source–detector spacing",
    yaxis_title="Absorption sensitivity  −∂ ln P / ∂μₐ  (mm)",
    barmode="group",
    template="plotly_white",
    legend=dict(orientation="h", y=-0.2),
)

# %%
# Check the dermis with central differences
# -----------------------------------------
# Change only dermal absorption on a fresh copy of the preset for each sign.
# The step is small compared with the baseline 0.055 mm⁻¹. A 0.1% tolerance
# allows finite-step truncation while catching a sign or normalization error.
# This checks the discrete derivatives, not mesh convergence or P1 accuracy.

# Release the retained factorization before computing the checks.
del result
step = 0.0001 / ureg.mm
perturbed_powers = []
for sign in (-1, 1):
    changed = ShimojoThreeLayer850nm(
        origin=sample.origin,
        size=sample.size,
    )
    dermis = next(layer for layer in changed.structures if layer.name == "Dermis")
    dermis.material.absorption = dermis.material.absorption + sign * step
    perturbed = rt.Simulation(
        medium=changed,
        mesh=mesh,
        solver=rt.P1(boundaries=boundaries),
        source=source,
        detectors=detectors,
    ).run()
    perturbed_powers.append(
        [
            perturbed.detectors[name].collected_power.to("nW").magnitude
            for name in detectors
        ]
    )

lower, upper = np.array(perturbed_powers)
reference = np.log(lower / upper) / (2 * step.to("1/mm").magnitude)
predicted = np.array(responses)[:, 1]
for name, estimate, check in zip(detectors, predicted, reference):
    print(
        f"{name} dermis · adjoint {estimate:.6f} mm, central difference {check:.6f} mm"
    )
np.testing.assert_allclose(predicted, reference, rtol=1e-3)
