"""Constituent-based optical tissue spectra with explicit provenance."""

from __future__ import annotations
from collections.abc import Mapping
import numpy as np
from pint import Quantity
import TypedUnit
import MomentRT
from MomentRT.materials.perfusion import _table


class SpectralTissue(MomentRT.material.SpectralMaterial):
    """
    Build a linear absorption mixture with a literature scattering fit.

    Parameters
    ----------
    tissue : str
        Choose epidermis, dermis, hypodermis, muscle, frontal_cortex, white_matter,
        bone or blood. Blood requires a user scattering law.
    wavelengths : pint.Quantity
        Increasing wavelengths in 400–1000 nm, shape (W,).
    water_fraction, blood_fraction : float
        Absolute volume fractions, sum at most one.
    oxygen_saturation : float
        Oxygenated hemoglobin fraction.
    hemoglobin_concentration : pint.Quantity
        Total hemoglobin concentration within blood in g/L.
    contributions : mapping
        Additional already weighted absorption spectra, e.g. lipid,
        mineral, myoglobin or melanin, in inverse length, shape (W,).
    provenance : mapping
        Source for each added spectrum and any custom scattering fit.
    refractive_index : float
        Constant tissue index.
    anisotropy : float
        Henyey–Greenstein first moment.
    scattering : tuple, optional
        Override with (reduced scattering at 500 nm, power exponent).

    Notes
    -----
    Fits use Jacques 2013, table 1, DOI 10.1088/0031-9155/58/11/R37.
    These are examples of wavelength scaling. No tissue-specific accuracy
    or uncertainty bound is implied. Supply measured spectra when available.
    """

    fits = {"epidermis": (68.7, 1.161, 7), "dermis": (45.3, 1.292, 6), "hypodermis": (13.7, 0.385, 51), "muscle": (13.0, 0.926, 29), "frontal_cortex": (10.9, 0.334, 10), "white_matter": (21.5, 1.629, 14), "bone": (38.4, 1.47, 27)}

    def __init__(
        self,
        *,
        tissue: str,
        wavelengths: Quantity,
        water_fraction: float,
        blood_fraction: float,
        oxygen_saturation: float,
        hemoglobin_concentration: Quantity,
        contributions: Mapping[str, Quantity],
        provenance: Mapping[str, str],
        refractive_index: float,
        anisotropy: float,
        scattering: tuple[Quantity, float] | None = None,
    ) -> None:
        """
        Combine supplied partial absorption with the packaged water and Hb tables.

        Parameters
        ----------
        tissue : str
            Choose epidermis, dermis, hypodermis, muscle, frontal_cortex, white_matter,
            bone or blood. Blood requires a user scattering law.
        wavelengths : pint.Quantity
            Increasing wavelengths in 400–1000 nm, shape (W,).
        water_fraction, blood_fraction : float
            Absolute volume fractions, sum at most one.
        oxygen_saturation : float
            Oxygenated hemoglobin fraction.
        hemoglobin_concentration : pint.Quantity
            Total hemoglobin concentration within blood in g/L.
        contributions : mapping
            Additional already weighted absorption spectra, e.g. lipid,
            mineral, myoglobin or melanin, in inverse length, shape (W,).
        provenance : mapping
            Source for each added spectrum and any custom scattering fit.
        refractive_index : float
            Constant tissue index.
        anisotropy : float
            Henyey–Greenstein first moment.
        scattering : tuple, optional
            Override with (reduced scattering at 500 nm, power exponent).
        """
        units = MomentRT.units.ureg
        TypedUnit.validate_quantity(registry=units, value=hemoglobin_concentration, unit="g/L", shape=(), positive=True, name="hemoglobin_concentration")
        wave = wavelengths.to("nm").magnitude
        if wave.ndim != 1 or len(wave) < 2 or np.any((wave < 400 - 1e-10) | (wave > 1000 + 1e-10)):
            raise ValueError("Supply a wavelength vector in 400–1000 nm.")
        if not (0 <= water_fraction <= 1 and 0 <= blood_fraction <= 1 - water_fraction and 0 <= oxygen_saturation <= 1):
            raise ValueError("Invalid tissue fractions.")
        if tissue not in self.fits and tissue != "blood":
            raise ValueError("Unknown tissue fit.")
        if tissue == "blood" and blood_fraction != 1:
            raise ValueError("Use blood_fraction=1 for whole blood.")
        self.tissue = tissue
        self.provenance = {"water": "MomentRT water_absorption.csv", "hemoglobin": "Prahl OMLC hemoglobin.csv"}
        if scattering is None:
            if tissue == "blood":
                raise ValueError("Supply a scattering fit for blood.")
            amplitude, exponent, row = self.fits[tissue]
            scale = amplitude / units.cm
            self.provenance["scattering"] = f"Jacques (2013), Table 1, row {row}"
        else:
            scale, exponent = scattering
            if not np.isfinite(exponent) or not provenance.get("scattering"):
                raise ValueError("Supply the scattering source and a finite exponent.")
            TypedUnit.validate_quantity(registry=units, value=scale, unit="1/m", shape=(), positive=True, name="scattering")
            self.provenance["scattering"] = provenance["scattering"]
        water = _table(filename="water_absorption.csv")
        hb = _table(filename="hemoglobin.csv")
        conversion = np.log(10) * hemoglobin_concentration.to("g/L").magnitude / 64500
        components = {"water": water_fraction * np.interp(wave, water[:, 0], water[:, 1]) / units.cm, "hemoglobin": blood_fraction * conversion * np.interp(wave, hb[:, 0], oxygen_saturation * hb[:, 1] + (1 - oxygen_saturation) * hb[:, 2]) / units.cm}
        for name, value in contributions.items():
            if name in self.provenance or not name or not provenance.get(name):
                raise ValueError("Each extra absorber requires a unique name and source.")
            TypedUnit.validate_quantity(value=value, registry=units, unit="1/m", name=name, shape=wave.shape, nonnegative=True)
            components[name] = value.copy()
            self.provenance[name] = provenance[name]
        self.components = components
        super().__init__(wavelengths=wavelengths, absorption=sum(components.values()), reduced_scattering=scale * (wave / 500) ** (-exponent), refractive_index=refractive_index, anisotropy=anisotropy, phase_function=MomentRT.phase_function.HenyeyGreenstein())
