"""Projected solid-angle quadrature for external fiber cones and boundary traces."""

from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from numpy.typing import ArrayLike, NDArray
import MomentRT

_NODES, _WEIGHTS = np.polynomial.legendre.leggauss(32)


@dataclass
class Cone:
    """Sample-side ray directions, projected solid angles and reciprocal interface transmission."""

    directions: NDArray[np.float64]
    weights: NDArray[np.float64]
    cosine: NDArray[np.float64]
    axis: NDArray[np.float64]
    angle: float
    normal: np.ndarray
    gaussian_width: float | None
    samples: np.ndarray | None
    interface: MomentRT.InterfaceStack | None
    throughput: float
    critical_angle: float

    @classmethod
    def integrate(cls, *, face: str, extent: float, index: float, core_index: float | None, axis: ArrayLike | None, gaussian_width: float | None = None, profile: ArrayLike | None = None) -> Cone:
        """Integrate sample-side radiance about an outward axis (antipodal for launch).

        Parameters
        ----------
        face : str
            Sample face defining the visible hemisphere.
        extent : float
            Squared sine of the cone half-angle.
        index, core_index : float
            External and optional core indices. Omitting the core disables Fresnel loss.
        axis : array_like or None
            Cartesian outward direction, defaulting to the face normal.
        gaussian_width : float, optional
            Angular standard deviation in radians.
        profile : array_like, optional
            Nonnegative relative radiance samples from axis to rim at equal angle intervals.

        Returns
        -------
        Cone
            Transmitted projected weights in steradians and mean power transmission.
        """
        if face not in MomentRT.boundary.FACES:
            raise ValueError(f"face must be one of {MomentRT.boundary.FACES}.")
        normal = np.zeros(3)
        normal["xyz".index(face[0])] = -1 if face.endswith("min") else 1
        direction = normal if axis is None else np.asarray(axis, dtype=float)
        if direction.shape != (3,) or not np.isfinite(direction).all() or direction @ normal <= 0:
            raise ValueError("The fiber axis must point into the corresponding hemisphere.")
        direction = direction / np.max(np.abs(direction))
        direction = direction / np.linalg.norm(direction)
        angle = float(np.arcsin(np.sqrt(extent)))
        if gaussian_width is not None:
            if not np.isfinite(gaussian_width) or gaussian_width <= 0 or profile is not None:
                raise ValueError("Choose either a positive Gaussian width or a custom profile.")
            angle = min(angle, 9 * gaussian_width)
        samples = None if profile is None else np.array(profile, dtype=float)
        if samples is not None:
            if samples.ndim != 1 or not 2 <= samples.size <= 32 or not np.isfinite(samples).all() or np.any(samples < 0) or not samples.max() > 0:
                raise ValueError("Supply 2–32 finite nonnegative relative radiances with a positive peak.")
            samples /= samples.max()
        interface = None if core_index is None else MomentRT.InterfaceStack(indices=[index, core_index])
        rays, projected = cls._quadrature(axis=direction, normal=normal, angle=angle, samples=samples, gaussian_width=gaussian_width)
        incident = float(projected.sum())
        critical_angle = np.pi / 2
        if core_index is not None and core_index < index:
            # Total internal reflection is a second hard cap. Normalize to
            # the full incident current before removing extinguished rays.
            critical_angle = float(np.arcsin(core_index / index))
            rays, projected = cls._quadrature(axis=direction, normal=normal, angle=angle, samples=samples, gaussian_width=gaussian_width, critical_angle=critical_angle)
        cosine = np.clip(rays @ normal, 0, 1)
        if not incident > 0:
            raise ValueError("No illuminated directions in the fiber cone.")
        transmitted = projected if interface is None else projected * interface.transmission(cosine=cosine)
        return cls(rays, transmitted, cosine, direction, angle, normal, gaussian_width, samples, interface, float(transmitted.sum() / incident), critical_angle)

    @staticmethod
    def _quadrature(*, axis: np.ndarray, normal: np.ndarray, angle: float, samples: np.ndarray | None, gaussian_width: float | None, receiver: Cone | None = None, critical_angle: float = np.pi / 2) -> tuple[np.ndarray, np.ndarray]:
        """Integrate projected solid angle on rings clipped by face and receiver.

        Parameters
        ----------
        axis, normal : ndarray
            Unit vectors of shape (3,) in the outward hemisphere.
        angle, gaussian_width : float
            Cone half-angle and optional profile width in radians.
        samples : ndarray or None
            Relative radiance from axis to rim.
        receiver : Cone or None
            Optional second cap restricting the incident integral.
        critical_angle : float
            Largest transmitting polar angle about the normal in radians.

        Returns
        -------
        tuple
            Directions (N, 3) and projected radiance weights (N,).
        """
        tangent = np.cross(axis, np.eye(3)[np.argmin(np.abs(axis))])
        tangent /= np.linalg.norm(tangent)
        transverse = np.cross(axis, tangent)
        knots = np.linspace(0, angle, 2 if samples is None else len(samples))
        breaks: list[float] = knots.tolist()
        caps = [(normal, critical_angle)]
        if receiver is not None:
            caps.append((receiver.axis, receiver.angle))
        constraints = []
        for center, radius in caps:
            x, y = center @ tangent, center @ transverse
            distance = np.arctan2(np.hypot(x, y), center @ axis)
            if distance + angle <= radius:
                continue
            if distance >= radius + angle:
                return np.empty((0, 3)), np.empty(0)
            if distance < 1e-14:
                angle = min(angle, radius)
                breaks.append(angle)
                continue
            breaks.extend([abs(distance - radius), distance + radius])
            constraints.append((distance, radius, np.arctan2(y, x)))

        # Split rings at cap tangencies and profile knots. A sine substitution
        # removes the square-root endpoint singularity of the arc length.
        edges = np.unique(np.clip(breaks, 0, angle))
        nodes, weights = _NODES, _WEIGHTS
        half = np.diff(edges)[:, None] / 2
        theta = (edges[:-1, None] + half * (1 + np.sin(nodes * np.pi / 2))).ravel()
        radial = (half * (weights * np.pi / 2 * np.cos(nodes * np.pi / 2))).ravel() * np.sin(theta)
        if samples is not None:
            radial *= np.interp(theta, knots, samples)
        if gaussian_width is not None:
            radial *= np.exp(-0.5 * (theta / gaussian_width) ** 2)
        arcs = [(np.full_like(theta, -np.pi), np.full_like(theta, np.pi))]
        for distance, radius, phase in constraints:
            # Haversine form avoids cancellation for narrow, nearly coaxial cones.
            ratio = (np.sin(radius / 2) ** 2 - np.sin((theta - distance) / 2) ** 2) / (np.sin(theta) * np.sin(distance))
            span = 2 * np.arcsin(np.sqrt(np.clip(ratio, 0, 1)))
            clipped = []
            for left, right in arcs:
                for shift in (-2 * np.pi, 0, 2 * np.pi):
                    lo = np.maximum(left, phase + shift - span)
                    hi = np.minimum(right, phase + shift + span)
                    if np.any(hi > lo):
                        clipped.append((lo, hi))
            arcs = clipped
        if not arcs:
            return np.empty((0, 3)), np.empty(0)
        directions, measures = [], []
        for lo, hi in arcs:
            keep = hi > lo
            width = (hi[keep] - lo[keep])[:, None] / 2
            phi = lo[keep, None] + width * (1 + nodes)
            ring = np.cos(phi[..., None]) * tangent + np.sin(phi[..., None]) * transverse
            rays = (np.cos(theta[keep, None, None]) * axis + np.sin(theta[keep, None, None]) * ring).reshape(-1, 3)
            directions.append(rays)
            measures.append((width * weights * radial[keep, None]).ravel() * np.clip(rays @ normal, 0, 1))
        return np.concatenate(directions), np.concatenate(measures)

    def overlap(self, *, receiver: Cone) -> float:
        """Return the fraction of transmitted incident power in a receiver cone.

        Parameters
        ----------
        receiver : Cone
            Outward receiver on the same face.

        Returns
        -------
        float
            Dimensionless overlap including reciprocal transmission losses.
        """
        rays, weights = self._quadrature(axis=self.axis, normal=self.normal, angle=self.angle, samples=self.samples, gaussian_width=self.gaussian_width, receiver=receiver, critical_angle=min(self.critical_angle, receiver.critical_angle))
        for interface in (self.interface, receiver.interface):
            if interface is not None:
                weights *= interface.transmission(cosine=np.clip(rays @ self.normal, 0, 1))
        return float(weights.sum() / self.weights.sum())

    def basis(self, *, modes: list[tuple[int, int]], simplified: bool) -> np.ndarray:
        """Evaluate the solver's even harmonics, using the local normal for SPN."""
        if simplified:
            degrees = np.array([degree for degree, _ in modes])
            return np.polynomial.legendre.legvander(self.cosine, int(degrees.max()))[:, degrees] * np.sqrt((2 * degrees + 1) / (4 * np.pi))
        return MomentRT.P3._harmonics(directions=self.directions, modes=modes)


@dataclass
class AngularTrace:
    """Even face radiance coefficients in W/m² and incident irradiance per launch."""

    coefficients: np.ndarray
    modes: list[tuple[int, int]]
    simplified: bool
    incident: list[tuple[Cone | None, np.ndarray]]

    def accepted(self, *, cone: Cone, fraction: float) -> np.ndarray:
        """Integrate L(out) = 2 L(even) - L(in, antipode) against projected solid angle."""
        projection = cone.weights @ cone.basis(modes=self.modes, simplified=self.simplified)
        outgoing = 2 * np.einsum("a,atq->tq", projection, self.coefficients)
        for launch, irradiance in self.incident:
            share = fraction
            if launch is not None:
                share = launch.overlap(receiver=cone)
            outgoing -= irradiance * share
        return outgoing
