"""Small, noise-weighted absorption inversions using grouped FEM cells."""

from __future__ import annotations
from collections.abc import Callable, Sequence
from dataclasses import dataclass
import numpy as np
from numpy.typing import ArrayLike, NDArray
from pint import Quantity
import MomentRT


@dataclass(kw_only=True)
class Recovery:
    """Estimated increments, predicted powers and numerical diagnostics.

    Attributes
    ----------
    change : pint.Quantity
        Group absorption changes in inverse metres.
    prediction : pint.Quantity
        Channel powers in W.
    objectives : tuple of float
        Accepted whitened penalized costs.
    rank : int
        Numerical rank of the final noise-weighted Jacobian before penalties.
    converged : bool
        Whether a projected step met the convergence tolerance.
    """

    change: Quantity
    prediction: Quantity
    objectives: tuple[float, ...]
    rank: int
    converged: bool


class Reconstruction:
    """
    Estimate grouped absorption changes from one or more P1 studies.

    Parameters
    ----------
    studies : sequence of SensitivityStudy
        Same mesh and element ordering. Rows follow study then detector order.
    labels : array_like
        Contiguous zero-based group for each element. Use -1 to exclude cells.
    measurements, noise : pint.Quantity
        Measured optical powers and independent RMS errors in W by row.
    scale : pint.Quantity
        Scalar or group prior scales for changes in inverse length.
    """

    def __init__(self, *, studies: Sequence[MomentRT.results.SensitivityStudy], labels: ArrayLike, measurements: Quantity, noise: Quantity, scale: Quantity) -> None:
        """
        Bin volume-integrated adjoints and prepare the reference observation.

        Parameters
        ----------
        studies : sequence of SensitivityStudy
            Same mesh and element ordering. Rows follow study then detector order.
        labels : array_like
            Contiguous zero-based group for each element. Use -1 to exclude cells.
        measurements, noise : pint.Quantity
            Measured optical powers and independent RMS errors in W by row.
        scale : pint.Quantity
            Scalar or group prior scales for changes in inverse length.
        """
        groups = np.asarray(labels)
        if groups.ndim != 1 or groups.dtype.kind not in "iu" or not groups.size or groups.min() < -1:
            raise ValueError("Expected integer group per element.")
        active = groups >= 0
        count = len(np.unique(groups[active]))
        if not count or groups.max() != count - 1:
            raise ValueError("Use contiguous groups starting at zero.")
        reference = None
        rows = []
        powers = []
        for study in studies:
            for item in study.sensitivities.values():
                positions = item.positions.to("m").magnitude
                if reference is None:
                    reference = positions
                if positions.shape != (len(groups), 3) or not np.array_equal(reference, positions):
                    raise ValueError("All studies must share the mesh and element order.")
                rows.append(np.bincount(groups[active], weights=item.absorption.to("W*m").magnitude[active], minlength=count))
                if item.collected_power is None:
                    raise ValueError("Detector power is required.")
                powers.append(item.collected_power.to("W").magnitude)
        self.matrix = np.array(rows)
        self.baseline = np.array(powers)
        self.target = np.asarray(measurements.to("W").magnitude)
        self.noise = np.asarray(noise.to("W").magnitude)
        self.scale = np.broadcast_to(scale.to("1/m").magnitude, (count,))
        if not rows or self.target.shape != (len(rows),) or self.noise.shape != self.target.shape or np.any(self.noise <= 0) or np.any(self.scale <= 0) or not all(np.isfinite(data).all() for data in (self.target, self.noise, self.scale, self.matrix, self.baseline)):
            raise ValueError("Check powers, Jacobian, positive errors and prior scales.")

    def solve(self, *, strength: float, initial: Quantity | None = None, method: str = "tikhonov", positive: bool = False, edges: ArrayLike | None = None, tv_strength: float = 0.0, max_iterations: int = 80, model: Callable[[Quantity], tuple[Quantity, Quantity]] | None = None) -> Recovery:
        """
        Minimize a whitened least-squares objective with optional graph TV.

        Parameters
        ----------
        strength : float
            Nonnegative squared-norm penalty weight in prior-scaled coordinates.
        initial : pint.Quantity, optional
            Warm start in inverse metres, one absorption change per group.
        method : str
            Tikhonov uses the fixed Jacobian. gauss_newton and lm optionally
            re-evaluate a nonlinear model after each trial.
        positive : bool
            Constrain changes to be nonnegative.
        edges : array_like, optional
            Adjacent group pairs (E,2) for smoothed total variation.
        tv_strength : float
            Weight of the absolute differences in prior-scaled coordinates.
        max_iterations : int
            Maximum outer steps.
        model : callable, optional
            Given a vector of increments in 1/m, return powers (D,) in W
            and derivatives (D,G) in W m. Omission uses a local linear model.

        Returns
        -------
        Recovery
            Small dense inverse solution. Check rank before interpretation.
        """
        if method not in ("tikhonov", "gauss_newton", "lm") or (model is not None and method == "tikhonov") or not np.isfinite([strength, tv_strength]).all() or min(strength, tv_strength) < 0 or type(max_iterations) is not int or max_iterations < 1:
            raise ValueError("Invalid reconstruction controls.")
        units = MomentRT.units.ureg
        count = len(self.scale)
        incidence = np.zeros((0, count))
        if tv_strength:
            pairs = np.asarray(edges)
            if pairs.ndim != 2 or pairs.shape[1] != 2 or not pairs.size or pairs.dtype.kind not in "iu" or pairs.min() < 0 or pairs.max() >= count:
                raise ValueError("Specify a graph of neighboring groups.")
            incidence = np.eye(count)[pairs[:, 0]] - np.eye(count)[pairs[:, 1]]
        x: NDArray[np.float64] = np.zeros(count)
        if initial is not None:
            MomentRT.units.validate_units(value=initial, unit="1/m", shape=(count,), name="initial", nonnegative=positive)
            x = np.asarray(initial.to("1/m").magnitude / self.scale, dtype=float)
        damping = 1e-3 if method == "lm" else 0.0

        def evaluate(*, candidate: NDArray[np.float64]) -> tuple[float, NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
            """Evaluate both initial and trial states with identical whitening."""
            delta = candidate * self.scale
            if model is None:
                prediction = self.baseline + self.matrix @ delta
                derivative = self.matrix
            else:
                signal, slope = model(delta / units.m)
                prediction = signal.to("W").magnitude
                derivative = slope.to("W*m").magnitude
                if np.shape(prediction) != self.target.shape or np.shape(derivative) != self.matrix.shape or not np.isfinite(prediction).all() or not np.isfinite(derivative).all():
                    raise ValueError("Invalid forward model response.")
            # Subtract large DC powers before adding the small perturbation.
            difference = (self.baseline - self.target) + self.matrix @ delta if model is None else prediction - self.target
            error = difference / self.noise
            objective = float(error @ error + strength * (candidate @ candidate) + 2 * tv_strength * np.sum(np.sqrt((incidence @ candidate) ** 2 + 1e-8) - 1e-4))
            return objective, prediction, error, derivative * self.scale[None, :] / self.noise[:, None]

        objective, accepted, residual, jacobian = evaluate(candidate=x)
        history = [objective]
        converged = False
        for _ in range(max_iterations):
            jumps = incidence @ x
            weights = tv_strength / np.sqrt(jumps**2 + 1e-8)
            penalty = strength * np.eye(count) + (incidence.T * weights) @ incidence
            gradient = jacobian.T @ residual + penalty @ x
            projected = x - np.maximum(0, x - gradient) if positive else gradient
            if np.linalg.norm(projected, np.inf) <= 1e-8 * (1 + np.linalg.norm(x)):
                converged = True
                break
            free = (x > 0) | (gradient < 0) if positive else np.ones(count, dtype=bool)
            hessian = jacobian.T @ jacobian + penalty + damping * np.eye(count)
            step = np.zeros_like(x)
            step[free] = np.linalg.lstsq(hessian[np.ix_(free, free)], -gradient[free], rcond=None)[0]
            if positive and gradient @ (np.maximum(0, x + step) - x) >= 0:
                step = -gradient / max(float(np.linalg.norm(hessian, np.inf)), 1.0)
            projected_step = np.maximum(0, x + step) - x if positive else step
            if method != "lm" and np.linalg.norm(projected_step, np.inf) <= 1e-12 * (1 + np.linalg.norm(x)):
                converged = True
                break
            for halving in range(24):
                candidate = x + step * 2.0 ** (-halving)
                if positive:
                    candidate = np.maximum(0, candidate)
                objective, prediction, error, trial_jacobian = evaluate(candidate=candidate)
                if objective < history[-1]:
                    history.append(objective)
                    x = candidate
                    accepted = prediction
                    residual = error
                    jacobian = trial_jacobian
                    damping *= 0.5
                    break
            else:
                if method == "lm":
                    damping *= 10
                    continue
                break
        return Recovery(change=x * self.scale / units.m, prediction=accepted * units.W, objectives=tuple(history), rank=int(np.linalg.matrix_rank(jacobian)), converged=converged)
