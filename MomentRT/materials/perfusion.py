"""Spectral dermis model with oxygenated and deoxygenated hemoglobin."""

from __future__ import annotations
from functools import lru_cache
from importlib.resources import files
from typing import Literal
import numpy as np
from numpy.typing import NDArray
from pint import Quantity
import TypedUnit
import MomentRT


@lru_cache(maxsize=2)
def _table(*, filename: str) -> NDArray[np.float64]:
    """Read immutable wavelength and optical coefficient columns once."""
    with files("MomentRT.materials").joinpath(filename).open(encoding="utf-8") as stream:
        data = np.loadtxt(stream, delimiter=",", skiprows=1)
    data.flags.writeable = False
    return data


class PerfusedDermis(MomentRT.material.SpectralMaterial):
    """
    Model dermal absorption and scattering over 400–1000 nm.

    Parameters
    ----------
    blood_volume_fraction : float
        Fraction of tissue occupied by blood, in [0, 1].
    oxygen_saturation : float
        Fraction of hemoglobin that is oxygenated, in [0, 1].
    hydration : float
        Water fraction of the non-blood compartment, in [0, 1].
    hemoglobin_concentration : pint.Quantity
        Positive total hemoglobin mass per volume of blood, e.g. g/L.
    reduced_scattering_at_500nm : pint.Quantity
        Positive reference reduced scattering coefficient in inverse length.
    scattering_power : float
        Nonnegative exponent of the inverse wavelength power law.
    refractive_index : float
        Positive dimensionless index, constant across wavelengths.
    anisotropy : float
        Henyey–Greenstein anisotropy, constant across wavelengths.

    Notes
    -----
    Uses Prahl's OMLC hemoglobin extinction table, the packaged water
    absorption table and the dry baseline of Dermis. The homogeneous mixture
    excludes vessel packaging, red-cell scattering changes and pulsatility.
    Optical coefficients are linearly interpolated between spectral knots.
    """

    def __init__(
        self,
        *,
        blood_volume_fraction: float,
        oxygen_saturation: float,
        hydration: float,
        hemoglobin_concentration: Quantity,
        reduced_scattering_at_500nm: Quantity,
        scattering_power: float,
        refractive_index: float,
        anisotropy: float,
    ) -> None:
        """
        Construct tabulated coefficients for a homogeneous blood mixture.

        Parameters
        ----------
        blood_volume_fraction : float
            Blood fraction in [0, 1].
        oxygen_saturation : float
            Oxygenated hemoglobin fraction in [0, 1].
        hydration : float
            Water fraction outside blood in [0, 1].
        hemoglobin_concentration : pint.Quantity
            Total hemoglobin concentration in blood, in g/L.
        reduced_scattering_at_500nm : pint.Quantity
            Reduced scattering at 500 nm, in inverse length.
        scattering_power : float
            Nonnegative dimensionless exponent.
        refractive_index : float
            Dimensionless bulk index.
        anisotropy : float
            Dimensionless scattering anisotropy.
        """
        units = MomentRT.units.ureg
        for name, value in (("blood_volume_fraction", blood_volume_fraction), ("oxygen_saturation", oxygen_saturation), ("hydration", hydration), ("scattering_power", scattering_power)):
            TypedUnit.validate_annotation(value, annotation=TypedUnit.NoUnit[TypedUnit.Scalar, TypedUnit.Finite], name=name)
            if value < 0 or (name != "scattering_power" and value > 1):
                raise ValueError(f"{name} must be nonnegative and fractions cannot exceed one.")
        for name, quantity, unit in (("hemoglobin_concentration", hemoglobin_concentration, "g/L"), ("reduced_scattering_at_500nm", reduced_scattering_at_500nm, "1/mm")):
            TypedUnit.validate_quantity(registry=units, value=quantity, unit=unit, name=name, shape=(), positive=True)

        hemoglobin = _table(filename="hemoglobin.csv")
        water = _table(filename="water_absorption.csv")
        grid = np.union1d(hemoglobin[:, 0], water[water[:, 0] <= 1000, 0])
        # Decadic molar extinction (L/mol/cm) to Napierian absorption (1/mm).
        conversion = np.log(10) * hemoglobin_concentration.to("g/L").magnitude / 64500 / 10
        oxy = conversion * np.interp(grid, hemoglobin[:, 0], hemoglobin[:, 1])
        deoxy = conversion * np.interp(grid, hemoglobin[:, 0], hemoglobin[:, 2])
        water_loss = np.interp(grid, water[:, 0], water[:, 1]) / 10
        dry_loss = 0.1
        matrix = hydration * water_loss + (1 - hydration) * dry_loss
        blood = oxygen_saturation * oxy + (1 - oxygen_saturation) * deoxy
        absorption = blood_volume_fraction * blood + (1 - blood_volume_fraction) * matrix
        super().__init__(
            wavelengths=grid * units.nm,
            absorption=absorption / units.mm,
            reduced_scattering=reduced_scattering_at_500nm * (grid / 500) ** (-scattering_power),
            refractive_index=refractive_index,
            anisotropy=anisotropy,
            phase_function=MomentRT.phase_function.HenyeyGreenstein(),
        )
        self._derivatives = {
            "oxygen_saturation": blood_volume_fraction * (oxy - deoxy),
            "blood_volume_fraction": blood - matrix,
            "hydration": (1 - blood_volume_fraction) * (water_loss - dry_loss),
        }

    def absorption_derivative(self, *, wavelength: Quantity, parameter: Literal["oxygen_saturation", "blood_volume_fraction", "hydration"]) -> Quantity:
        """
        Differentiate absorption at fixed scattering and hemoglobin concentration.

        Parameters
        ----------
        wavelength : pint.Quantity
            Scalar vacuum wavelength in the model range.
        parameter : str
            Oxygen saturation, blood volume fraction or hydration field name.

        Returns
        -------
        pint.Quantity
            Signed derivative in inverse millimetres per unit fraction.
        """
        if parameter not in self._derivatives:
            raise ValueError(f"Unknown dermal parameter {parameter!r}.")
        self.at(wavelength=wavelength)
        return np.interp(wavelength.to("nm").magnitude, self.wavelengths.to("nm").magnitude, self._derivatives[parameter]) / MomentRT.units.ureg.mm
