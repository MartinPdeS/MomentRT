"""Noise-weighted local sensor selection for named candidate measurements."""

from __future__ import annotations
from collections.abc import Mapping, Sequence
from itertools import combinations
from math import comb
from typing import Literal
import numpy as np
from numpy.typing import ArrayLike, NDArray
from pint import Quantity
import MomentRT


class SensorOptimization:
    """
    Compare local measurement designs under independent Gaussian errors.

    Parameters
    ----------
    names : sequence of str
        Unique channel names, e.g. wavelength, radius and spacing.
    jacobian : array_like
        Predicted power changes (channels,parameters) in watts for each
        chosen parameter increment. Supply a power quantity.
    noise : pint.Quantity
        Positive independent RMS power uncertainties in W, one per channel.
    """

    def __init__(self, *, names: Sequence[str], jacobian: Quantity, noise: Quantity) -> None:
        """
        Whiten the response by the channel uncertainties.

        Parameters
        ----------
        names : sequence of str
            Unique channel names, e.g. wavelength, radius and spacing.
        jacobian : array_like
            Predicted power changes (channels,parameters) in watts for each
            chosen parameter increment. Supply a power quantity.
        noise : pint.Quantity
            Positive independent RMS power uncertainties in W, one per channel.
        """
        signal = np.asarray(jacobian.to("W").magnitude)
        sigma = np.asarray(noise.to("W").magnitude)
        if signal.ndim != 2 or not signal.size or len(names) != len(signal) or len(set(names)) != len(names) or sigma.shape != (len(signal),) or not np.isfinite(signal).all() or not np.isrealobj(signal) or not np.isrealobj(sigma) or not np.isfinite(sigma).all() or np.any(sigma <= 0):
            raise ValueError("Check channel names, real responses and positive finite uncertainties.")
        self.names = tuple(names)
        self._sigma_watts = sigma.copy()
        self.whitened = signal / self._sigma_watts[:, None]
        self.fisher = self.whitened.T @ self.whitened
        self.singular_values = np.linalg.svd(self.whitened, compute_uv=False)
        self.clearances: np.ndarray | None = None
        self.rank = int(np.linalg.matrix_rank(self.whitened))

    @classmethod
    def from_probe(cls, *, study: MomentRT.results.SensitivityStudy, increments: Mapping[str, Quantity], noise: Quantity) -> SensorOptimization:
        """
        Score candidate detector locations by regional absorption sensitivity.

        Parameters
        ----------
        study : SensitivityStudy
            One adjoint per candidate receiver on the same forward mesh.
        increments : mapping
            Positive absorption changes per named region in inverse metres.
        noise : pint.Quantity
            RMS power noise in W per detector.

        Returns
        -------
        SensorOptimization
            Select detector positions using optimize with an optional minimum gap.
        """
        columns = []
        for name, step in increments.items():
            MomentRT.units.validate_units(value=step, name=name, unit="1/m", shape=(), positive=True)
            index = study.region_names.index(name)
            columns.append(study.region_sensitivities().to("m").magnitude[:, index] * step.to("1/m").magnitude)
        if not columns:
            raise ValueError("Choose at least one absorption increment.")
        powers = np.array([item.collected_power.to("W").magnitude for item in study.sensitivities.values() if item.collected_power is not None])
        if len(powers) != len(study.sensitivities):
            raise ValueError("Measured detector powers are required.")
        design = cls(names=tuple(study.sensitivities), jacobian=-powers[:, None] * np.column_stack(columns) * MomentRT.ureg.W, noise=noise)
        detectors = [study.detectors[name] for name in design.names]
        centers = np.array([sensor.position.to("m").magnitude for sensor in detectors])
        radii = np.array([sensor.radius.to("m").magnitude for sensor in detectors])
        design.clearances = np.linalg.norm(centers[:, None] - centers[None, :], axis=2) - radii[:, None] - radii[None, :]
        return design

    @classmethod
    def from_studies(cls, *, studies: Mapping[str, MomentRT.results.SensitivityStudy], region: str, increments: Mapping[Literal["oxygen_saturation", "hydration", "blood_volume_fraction"], float], noise: Quantity) -> SensorOptimization:
        """
        Combine wavelength or geometry studies into one design.

        Parameters
        ----------
        studies : mapping
            Named adjoint studies in acquisition order.
        region : str
            A perfused dermal region present in each study.
        increments : mapping
            Parameter names and positive changes in absolute fraction.
        noise : pint.Quantity
            Power RMS vector in W, study first then detector order.

        Returns
        -------
        SensorOptimization
            Linearized design with one column per increment.
        """
        names: list[str] = []
        rows = []
        for label, study in studies.items():
            index = study.region_names.index(region)
            columns = []
            for parameter, step in increments.items():
                if not np.isfinite(step) or step <= 0 or parameter not in ("oxygen_saturation", "hydration", "blood_volume_fraction"):
                    raise ValueError("Use positive fractional physiological increments.")
                columns.append(study.physiological_sensitivities(parameter=parameter).magnitude[:, index] * step)
            powers_list = []
            for item in study.sensitivities.values():
                if item.collected_power is None:
                    raise ValueError("Detector power is required.")
                powers_list.append(item.collected_power.to("W").magnitude)
            powers = np.asarray(powers_list)
            rows.append(-np.column_stack(columns) * powers[:, None])
            names.extend(f"{label}/{key}" for key in study.detectors)
        return cls(names=names, jacobian=np.vstack(rows) * MomentRT.units.ureg.W, noise=noise)

    def fit(
        self,
        *,
        changes: Quantity,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], float]:
        """
        Estimate local parameter changes from detector power differences.

        Parameters
        ----------
        changes : pint.Quantity
            Signed measured minus baseline powers, shape (channels,), in channel order.

        Returns
        -------
        tuple
            Parameter estimates in multiples of the supplied increments, their
            covariance of shape (parameters, parameters) in squared increment
            units, and the sum of squared noise-normalized residuals. Assumes
            independent known noise and a locally linear response. Rank-deficient
            designs have no unique estimate and raise ValueError.
        """
        delta = np.asarray(changes.to("W").magnitude)
        if delta.shape != self._sigma_watts.shape or not np.isrealobj(delta) or not np.isfinite(delta).all():
            raise ValueError("Provide one finite real change in power per channel.")
        if self.rank < self.whitened.shape[1]:
            raise ValueError("The chosen channels cannot identify all parameters.")
        left, singular, right = np.linalg.svd(self.whitened, full_matrices=False)
        inverse = right.T / singular
        observed = delta / self._sigma_watts
        estimate = inverse @ (left.T @ observed)
        residual = self.whitened @ estimate - observed

        return estimate, inverse @ inverse.T, float(residual @ residual)

    def optimize(
        self,
        *,
        count: int,
        target: int | None = None,
        scenarios: Sequence[SensorOptimization] = (),
        minimum_gap: Quantity | None = None,
    ) -> tuple[tuple[str, ...], float]:
        """
        Select a finite channel subset by information or target contrast.

        Parameters
        ----------
        count : int
            Number of distinct channels. Enumerates up to 1000000 subsets.
        target : int, optional
            Target parameter column. Other columns are nuisance changes.
            Without a target maximize the log determinant of Fisher information.

        scenarios : sequence of SensorOptimization, optional
            Alternative designs on the same ordered channels and parameter
            increments. Maximize the worst score over these and the nominal
            design. Noise may differ between scenarios.
        minimum_gap : pint.Quantity, optional
            Minimum receiver rim spacing in metres for from_probe designs.

        Returns
        -------
        tuple
            Selected names and log determinant or nuisance-adjusted change SNR.
        """
        if type(count) is not int or not 1 <= count <= len(self.names) or comb(len(self.names), count) > 1000000:
            raise ValueError("Invalid subset size or too many combinations.")
        if target is not None and (type(target) is not int or not 0 <= target < self.whitened.shape[1]):
            raise ValueError("Invalid target index.")
        designs = (self, *scenarios)
        if any(other.names != self.names or other.whitened.shape != self.whitened.shape for other in designs):
            raise ValueError("Scenarios require the same ordered channels and parameter columns.")
        if minimum_gap is not None:
            MomentRT.units.validate_units(value=minimum_gap, unit="m", name="minimum_gap", shape=(), nonnegative=True)
            if self.clearances is None:
                raise ValueError("Use from_probe for physical spacing constraints.")
        best = -np.inf
        selected: tuple[str, ...] = ()
        for subset in combinations(range(len(self.names)), count):
            if minimum_gap is not None and self.clearances is not None:
                gap = minimum_gap.to("m").magnitude
                if any(self.clearances[i, j] < gap for i, j in combinations(subset, 2)):
                    continue
            worst = np.inf
            for design in designs:
                matrix = design.whitened[list(subset)]
                if target is None:
                    if np.linalg.matrix_rank(matrix) < matrix.shape[1]:
                        break
                    score = float(2 * np.log(np.linalg.svd(matrix, compute_uv=False)).sum())
                else:
                    nuisance = np.delete(matrix, target, axis=1)
                    signal = matrix[:, target]
                    if nuisance.shape[1] and np.linalg.matrix_rank(matrix) == np.linalg.matrix_rank(nuisance):
                        break
                    score = float(np.linalg.norm(signal - nuisance @ np.linalg.lstsq(nuisance, signal, rcond=None)[0]))
                    if score == 0:
                        break
                worst = min(worst, score)
            else:
                if worst > best:
                    best = worst
                    selected = tuple(self.names[i] for i in subset)
        if not selected:
            raise ValueError("No identifiable design for this target and channel count.")
        return selected, best
