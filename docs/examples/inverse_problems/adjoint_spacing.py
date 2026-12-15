"""
How does detector spacing change layer sensitivity?
===================================================

Compare three contact detectors on the same 850 nm three-layer skin model.
One steady-state P1 forward solve and three adjoints give nine layer
derivatives. Two additional forward solves check all three dermal derivatives.
Compare the banana-shaped absorption sensitivity with the detector adjoint
in 3D. The optical properties are illustrative ex vivo values.
"""

# sphinx_gallery_thumbnail_path = '_static/images/gallery_systems/adjoint_spacing.png'
from __future__ import annotations
import numpy as np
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

study = result.sensitivities()
responses = study.region_sensitivities().to("mm")
for name, measurement in result.detectors.items():
    print(
        f"{name} spacing, collected power = {measurement.collected_power.to('nW'):.3f~P}"
    )

comparison = study.plot_regions(show=False)

# %%
# See the absorption sensitivity banana in 3D
# --------------------------------------------
# Each cell holds the negative derivative of log detector power with respect
# to absorption, divided by cell volume. The signed sums above use every cell.
# Here only positive levels from 0.26 to 1.06 mm⁻² are drawn to expose the
# curved band. Rotate the view to see its width. The dots mark the maximum
# at each lateral position in the same central strip as :doc:`adjoint_banana`.
# This is a sensitivity distribution, not a path followed by a photon.
#
# Click a skin layer in the second legend row to hide or restore it in
# either 3D view. Changing spacing preserves the selected layers. Hiding
# a layer changes only the display, never the material in the solve.

banana = study.plot_banana(
    levels=np.array([0.26, 1.06]) / ureg.mm**2,
    show=False,
)

# %%
# Explore the detector adjoint in 3D
# -----------------------------------
# Select a spacing and rotate the volume. The dimensionless adjoint solves
# the transposed system with the detector as its load. It gives the change
# in collected power per unit of added nodal source power, with the direct
# incident term fixed. It peaks near the selected detector. The red source
# marks the spacing reference and does not drive the adjoint.
#
# All detectors share the same logarithmic scale. Hover to inspect
# dimensionless values. Switching detectors reuses the computed fields.

adjoint_view = study.plot_adjoint(show=False)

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
predicted = responses[:, study.region_names.index("Dermis")].magnitude
for name, estimate, check in zip(detectors, predicted, reference):
    print(
        f"{name} dermis · adjoint {estimate:.6f} mm, central difference {check:.6f} mm"
    )
np.testing.assert_allclose(predicted, reference, rtol=1e-3)
