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
        if signal.ndim != 2 or not signal.size or len(names) != len(signal) or len(set(names)) != len(names) or sigma.shape != (len(signal),) or not np.isfinite(signal).all() or not np.isrealobj(signal) or not np.isfinite(sigma).all() or np.any(sigma <= 0):
            raise ValueError("Check channel names, real responses and positive finite uncertainties.")
        self.names = tuple(names)
        self.whitened = signal / sigma[:, None]
        self.fisher = self.whitened.T @ self.whitened
        self.singular_values = np.linalg.svd(self.whitened, compute_uv=False)
        self.rank = int(np.linalg.matrix_rank(self.whitened))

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

    def optimize(self, *, count: int, target: int | None = None) -> tuple[tuple[str, ...], float]:
        """
        Select a finite channel subset by information or target contrast.

        Parameters
        ----------
        count : int
            Number of distinct channels. Enumerates up to 1000000 subsets.
        target : int, optional
            Target parameter column. Other columns are nuisance changes.
            Without a target maximize the log determinant of Fisher information.

        Returns
        -------
        tuple
            Selected names and log determinant or nuisance-adjusted change SNR.
        """
        if type(count) is not int or not 1 <= count <= len(self.names) or comb(len(self.names), count) > 1000000:
            raise ValueError("Invalid subset size or too many combinations.")
        if target is not None and (type(target) is not int or not 0 <= target < self.whitened.shape[1]):
            raise ValueError("Invalid target index.")
        best = -np.inf
        selected: tuple[str, ...] = ()
        for subset in combinations(range(len(self.names)), count):
            matrix = self.whitened[list(subset)]
            if target is None:
                if np.linalg.matrix_rank(matrix) < matrix.shape[1]:
                    continue
                score = float(2 * np.log(np.linalg.svd(matrix, compute_uv=False)).sum())
            else:
                nuisance = np.delete(matrix, target, axis=1)
                signal = matrix[:, target]
                if nuisance.shape[1] and np.linalg.matrix_rank(matrix) == np.linalg.matrix_rank(nuisance):
                    continue
                score = float(np.linalg.norm(signal - nuisance @ np.linalg.lstsq(nuisance, signal, rcond=None)[0]))
                if score == 0:
                    continue
            if score > best:
                best = score
                selected = tuple(self.names[i] for i in subset)
        if not selected:
            raise ValueError("No identifiable design for this target and channel count.")
        return selected, best
