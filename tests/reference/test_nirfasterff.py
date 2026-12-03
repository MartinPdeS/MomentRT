"""Independent steady-state P1 FEM regressions on a frozen NIRFASTerFF mesh."""

from __future__ import annotations

import numpy as np
import pytest
from MomentRT._nirfasterff import annular_powers, load_case


@pytest.mark.parametrize(
    "name", ["uniform", "narrow_disk", "offset_disk", "reverse_uniform"]
)
def test_nirfasterff_fluence_and_annular_power(*, name: str) -> None:
    """Check absolute fluence at every node and signed power on the illuminated face."""
    simulation, reference_fluence, reference_power, edges, centre = load_case(name=name)
    result = simulation.run()
    measured = result.fluence.values.to("mW/mm^2").magnitude
    # Relative L2 avoids division by tiny tail values. Absolute tolerances
    # below are in mW/mm² and mW and allow for iterative reference residuals.
    assert np.linalg.norm(measured - reference_fluence) < 1e-6 * np.linalg.norm(
        reference_fluence
    )
    np.testing.assert_allclose(measured, reference_fluence, rtol=1e-6, atol=1e-10)
    power = annular_powers(
        field=result.boundary_fields[simulation.source.face],
        edges_mm=edges,
        centre_mm=centre,
    )
    np.testing.assert_allclose(power, reference_power, rtol=1e-6, atol=1e-10)
