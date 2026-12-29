"""Linear photodiode readout after diffuse collection."""

from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from numpy.typing import ArrayLike
from pint import Quantity
import TypedUnit
import MomentRT


class OpticalFilter:
    """
    Tabulate power transmission at the detector.

    Parameters
    ----------
    wavelengths : pint.Quantity
        Increasing vacuum wavelengths, shape (n,), n >= 2.
    transmission : array_like
        Unitless transmitted power fractions in [0, 1], shape (n,).
    """

    def __init__(self, *, wavelengths: Quantity, transmission: ArrayLike) -> None:
        """
        Store a piecewise linear power response without extrapolation.

        Parameters
        ----------
        wavelengths : pint.Quantity
            Increasing vacuum wavelengths, shape (n,), n >= 2.
        transmission : array_like
            Power fractions in [0, 1], shape (n,).
        """
        units = MomentRT.units.ureg
        TypedUnit.validate_quantity(registry=units, value=wavelengths, unit="m", name="wavelengths", positive=True)
        if wavelengths.ndim != 1 or wavelengths.size < 2 or np.any(np.diff(wavelengths.magnitude) <= 0):
            raise ValueError("Provide at least two strictly increasing wavelengths.")
        if isinstance(transmission, Quantity):
            raise TypeError("Pass transmission as dimensionless numbers.")
        values = np.asarray(transmission, dtype=float)
        if values.shape != wavelengths.shape or not np.all(np.isfinite(values) & (values >= 0) & (values <= 1)):
            raise ValueError("Transmission must match wavelengths and lie in [0, 1].")
        self.wavelengths = wavelengths.copy()
        self.transmission = values.copy()

    def at(self, *, wavelength: Quantity) -> np.ndarray | float:
        """
        Interpolate the transmitted fraction.

        Parameters
        ----------
        wavelength : pint.Quantity
            Scalar or array of vacuum wavelengths inside the table.

        Returns
        -------
        float or ndarray
            Power transmission with the input shape.
        """
        TypedUnit.validate_quantity(registry=MomentRT.units.ureg, value=wavelength, unit="m", name="wavelength", positive=True)
        grid = self.wavelengths.to("m").magnitude
        x = wavelength.to("m").magnitude
        tolerance = 8 * np.finfo(float).eps * grid[-1]
        if np.any(x < grid[0] - tolerance) or np.any(x > grid[-1] + tolerance):
            raise ValueError("Wavelength outside optical filter table.")
        return np.interp(x, grid, self.transmission)


@dataclass(frozen=True, kw_only=True)
class PhotodiodeReading:
    """
    Predicted mean current and RMS noise before saturation.

    Parameters
    ----------
    photocurrent : pint.Quantity
        Light-induced current excluding dark current, in A.
    shot_noise : pint.Quantity
        RMS shot noise from light and dark currents, in A.
    noise : pint.Quantity
        Total RMS current noise, in A.
    snr : float or None
        Signal current divided by RMS noise, undefined at zero noise or saturation.
    saturated : bool
        Whether total current reaches the specified linear limit.
    """

    photocurrent: Quantity
    shot_noise: Quantity
    noise: Quantity
    snr: float | None
    saturated: bool


@dataclass(kw_only=True)
class Photodiode:
    """
    Predict a linear, unity-gain photodiode signal after aperture collection.

    Parameters
    ----------
    responsivity : DetectorResponsivity
        Linear response in A/W versus vacuum wavelength.
    dark_current : pint.Quantity
        Nonnegative mean dark current in A.
    noise_density : pint.Quantity
        Independent white input current noise in A/Hz**0.5, excluding shot noise.
    bandwidth : pint.Quantity
        Positive one-sided equivalent noise bandwidth in Hz.
    optical_filter : OpticalFilter or None, optional
        Transmission before conversion. None gives unity transmission.
    saturation_current : pint.Quantity or None, optional
        Positive total current limit in A. None disables the limit check.
    """

    responsivity: MomentRT.detector.DetectorResponsivity
    dark_current: Quantity
    noise_density: Quantity
    bandwidth: Quantity
    optical_filter: OpticalFilter | None = None
    saturation_current: Quantity | None = None

    def __post_init__(self) -> None:
        """Check types, units and operating limits."""
        if not isinstance(self.responsivity, MomentRT.detector.DetectorResponsivity):
            raise TypeError("Provide a DetectorResponsivity table.")
        if self.optical_filter is not None and not isinstance(self.optical_filter, OpticalFilter):
            raise TypeError("Provide an OpticalFilter.")
        for name, unit in (("dark_current", "A"), ("noise_density", "A/Hz**0.5"), ("bandwidth", "Hz"), ("saturation_current", "A")):
            value = getattr(self, name)
            if name == "saturation_current" and value is None:
                continue
            TypedUnit.validate_quantity(registry=MomentRT.units.ureg, value=value, unit=unit, name=name, shape=(), nonnegative=True)
            if name in ("bandwidth", "saturation_current") and value.magnitude == 0:
                raise ValueError(f"{name} must be positive.")

    def read(self, *, measurement: MomentRT.results.DetectorResult | MomentRT.results.BroadbandDetectorResult) -> PhotodiodeReading:
        """
        Apply the filter and diode once to the measured optical power.

        Parameters
        ----------
        measurement : DetectorResult or BroadbandDetectorResult
            Optical measurement. Any precomputed photocurrent is ignored.
            For broadband data resolve the filter on the source wavelength grid.

        Returns
        -------
        PhotodiodeReading
            Linear signal, RMS noise, saturation status and amplitude SNR.

        Raises
        ------
        ValueError
            For negative collected power or insufficient spectral coverage.
        """
        if isinstance(measurement, MomentRT.results.BroadbandDetectorResult):
            wavelength = measurement.wavelengths
            power = measurement.spectral_power
        elif isinstance(measurement, MomentRT.results.DetectorResult):
            wavelength = measurement.wavelength
            power = measurement.collected_power
        else:
            raise TypeError("Provide a monochromatic or broadband detector measurement.")
        broadband = isinstance(measurement, MomentRT.results.BroadbandDetectorResult)
        MomentRT.units.validate_units(value=power, unit="W/m" if broadband else "W", name="detector power", shape=np.shape(wavelength.magnitude))
        MomentRT.units.validate_units(value=wavelength, unit="m", name="detector wavelength", positive=True)
        if not np.all(np.isfinite(power.magnitude)) or np.any(power.magnitude < 0):
            raise ValueError("Photodiode readout requires finite nonnegative optical power.")
        signal = power * self.responsivity.at(wavelength=wavelength)
        if self.optical_filter is not None:
            signal = signal * self.optical_filter.at(wavelength=wavelength)
        units = MomentRT.units.ureg
        if isinstance(measurement, MomentRT.results.BroadbandDetectorResult):
            signal = np.trapezoid(signal.to("A/m").magnitude, x=wavelength.to("m").magnitude) * units.A
        signal = signal.to("A")
        total = signal + self.dark_current
        shot = (2 * units.elementary_charge * total * self.bandwidth) ** 0.5
        noise = (shot**2 + self.noise_density**2 * self.bandwidth) ** 0.5
        saturated = self.saturation_current is not None and bool(total >= self.saturation_current or np.isclose(total.to("A").magnitude, self.saturation_current.to("A").magnitude, rtol=16 * np.finfo(float).eps, atol=0))
        return PhotodiodeReading(photocurrent=signal, shot_noise=shot.to("A"), noise=noise.to("A"), snr=None if saturated or noise.magnitude == 0 else float(signal / noise), saturated=saturated)
