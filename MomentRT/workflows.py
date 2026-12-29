"""One-way optical heating and streaming binary field export."""

from __future__ import annotations
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile
import numpy as np
from pint import Quantity
import MomentRT


class HeatingResult:
    """
    Store optical and steady thermal fields on a common mesh.

    Parameters
    ----------
    optical : SimulationResult
        Original transport fields.
    temperature : ScalarField
        Nodal absolute temperature in K.
    deposition : pint.Quantity
        Absorbed power density in W/m³ per tetrahedron.
    heat_loss : pint.Quantity
        Integrated convective loss in W.
    """

    def __init__(self, *, optical: MomentRT.results.SimulationResult, temperature: MomentRT.fields.ScalarField, deposition: Quantity, heat_loss: Quantity) -> None:
        """
        Store optical and steady thermal fields on a common mesh.

        Parameters
        ----------
        optical : SimulationResult
            Original transport fields.
        temperature : ScalarField
            Nodal absolute temperature in K.
        deposition : pint.Quantity
            Absorbed power density in W/m³ per tetrahedron.
        heat_loss : pint.Quantity
            Integrated convective loss in W.
        """
        self.optical = optical
        self.temperature = temperature
        self.deposition = deposition
        self.heat_loss = heat_loss


def photothermal(*, simulation: MomentRT.Simulation, conductivity: Quantity, ambient: Quantity, convection: Quantity) -> HeatingResult:
    """
    Convert absorbed optical power to heat on the same tetrahedra.

    Parameters
    ----------
    simulation : Simulation
        Steady finite monochromatic sample. All absorption becomes heat.
    conductivity : pint.Quantity
        Positive uniform or per-cell thermal conductivity in W/(m K).
    ambient : pint.Quantity
        Absolute ambient temperature in K.
    convection : pint.Quantity
        Positive uniform exterior heat transfer coefficient in W/(m² K).

    Returns
    -------
    HeatingResult
        Linear thermal FEM using cell-averaged deposition and Robin cooling
        on all faces. Optical properties remain fixed.
    """
    units = MomentRT.ureg
    for name, value, unit in (("ambient", ambient, "K"), ("convection", convection, "W/m**2/K"), ("conductivity", conductivity, "W/m/K")):
        MomentRT.units.validate_units(value=value, unit=unit, name=name, positive=True)
    if np.shape(ambient.magnitude) or np.shape(convection.magnitude) or not isinstance(simulation.medium, MomentRT.StructuredMedium):
        raise ValueError("Provide a finite sample with scalar ambient and convection.")
    result = simulation.run()
    if not isinstance(result, MomentRT.results.SimulationResult) or "absorbed_power" not in result.energy_balance:
        raise ValueError("Heating requires steady monochromatic power accounting.")
    geometry = MomentRT.fem.FiniteElementGeometry(mesh=result.fluence.mesh)
    space = geometry.space
    assert simulation.medium.background is not None
    materials = [simulation.medium.background, *(item.material for item in simulation.medium.structures)]
    coefficients = np.array([item.at(wavelength=simulation.source.wavelength).absorption.to("1/m").magnitude for item in materials])
    absorption = coefficients[simulation.medium.material_labels(points=geometry.centers * units.m)]
    local = result.diagnostics.get("element_fluence")
    enriched = result.diagnostics.get("quadratic_fluence")
    if isinstance(enriched, Quantity):
        cells = np.asarray(result.diagnostics["quadratic_cells"])
        mean = enriched.to("W/m**2").magnitude[cells] @ np.array([-0.05] * 4 + [0.2] * 6)
    elif isinstance(local, Quantity):
        mean = local.to("W/m**2").magnitude.mean(axis=1)
    else:
        mean = result.fluence.values.to("W/m**2").magnitude.ravel()[space.cells].mean(axis=1)
    density = absorption * mean
    if np.any(density < 0) or not np.isfinite(density).all():
        raise ValueError("Resolve negative or invalid cell heating before coupling.")
    load = space.integral_weights(coefficient=density)
    if not np.isclose(load.sum(), result.energy_balance["absorbed_power"].to("W").magnitude, rtol=1e-8, atol=0):
        raise ValueError("Optical deposition is inconsistent with absorbed power.")
    k = conductivity.to("W/m/K").magnitude
    if np.shape(k) not in ((), density.shape):
        raise ValueError("Use scalar conductivity or one value per tetrahedron.")
    cooling = space.boundary_mass(coefficient=convection.to("W/m**2/K").magnitude)
    operator = space.stiffness(coefficient=k) + cooling
    rise = operator.solve(rhs=load)
    heat_loss = float(np.sum(cooling @ rise))
    if not np.isfinite(rise).all() or not np.isclose(heat_loss, load.sum(), rtol=1e-7, atol=0):
        raise RuntimeError("Thermal power balance failed.")
    temperature = MomentRT.ScalarField(mesh=result.fluence.mesh, values=(rise.reshape(result.fluence.mesh.shape) + ambient.to("K").magnitude) * units.K, name="Temperature")
    return HeatingResult(optical=result, temperature=temperature, deposition=density * units.W / units.m**3, heat_loss=heat_loss * units.W)


def save_fields(*, result: MomentRT.SpectralSimulationResult | MomentRT.TransientResult, path: str | Path) -> Path:
    """
    Write a compressed NPZ without stacking every field in memory.

    Parameters
    ----------
    result : SpectralSimulationResult or TransientResult
        Shared finite mesh. Data are SI arrays named by quantity and unit.
    path : str or Path
        New archive path. Existing files are protected.

    Returns
    -------
    Path
        Read individual fields with numpy.load using allow_pickle=False.
        This data export does not serialize solver or adjoint objects.
    """
    output = Path(path)
    if isinstance(result, MomentRT.TransientResult):
        frames = result.frames
        arrays = {"time_s": result.times.to("s").magnitude, "energy_J": result.stored_energy.to("J").magnitude}
    elif isinstance(result, MomentRT.SpectralSimulationResult):
        frames = tuple(result.results)
        arrays = {"wavelength_m": result.wavelengths.to("m").magnitude}
    else:
        raise TypeError("Expected spectral or transient fields.")
    mesh = MomentRT.fem.FiniteElementGeometry(mesh=frames[0].fluence.mesh)
    names = tuple(frames[0].detectors)
    arrays.update(schema="MomentRT/1", points_m=mesh.points, cells=mesh.tetrahedra, detectors=np.array(names, dtype=str), power_W=np.array([[frame.detector_power[name].to("W").magnitude for name in names] for frame in frames]))
    with output.open("xb") as stream:
        try:
            with ZipFile(stream, "w", compression=ZIP_DEFLATED) as archive:
                for index, frame in enumerate(frames):
                    geo = MomentRT.fem.FiniteElementGeometry(mesh=frame.fluence.mesh)
                    if not np.array_equal(geo.points, mesh.points) or not np.array_equal(geo.tetrahedra, mesh.tetrahedra):
                        raise ValueError("All frames must share the same mesh.")
                    arrays[f"fluence_W_m2_{index}"] = frame.fluence.values.to("W/m**2").magnitude.ravel()
                    if frame.flux is not None:
                        arrays[f"flux_W_m2_{index}"] = frame.flux.values.to("W/m**2").magnitude
                    enriched = frame.diagnostics.get("quadratic_fluence")
                    if isinstance(enriched, Quantity):
                        arrays[f"quadratic_W_m2_{index}"] = enriched.to("W/m**2").magnitude
                        if index == 0:
                            arrays["quadratic_cells"] = frame.diagnostics["quadratic_cells"]
                            points = frame.diagnostics["quadratic_points"]
                            assert isinstance(points, Quantity)
                            arrays["quadratic_points_m"] = points.to("m").magnitude
                    for key, data in arrays.items():
                        with archive.open(key + ".npy", "w", force_zip64=True) as entry:
                            np.lib.format.write_array(entry, np.asarray(data), allow_pickle=False)
                    arrays.clear()
        except BaseException:
            output.unlink()
            raise
    return output
