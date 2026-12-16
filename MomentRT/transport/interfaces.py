"""Lossless plane interfaces and discontinuous partial-current P1."""

from __future__ import annotations
from collections.abc import Mapping, Sequence
import numpy as np
from numpy.typing import ArrayLike, NDArray
import OptiFEM
import MomentRT


class InterfaceStack:
    """
    Parallel dielectric interfaces in the incoherent ray limit.

    Parameters
    ----------
    indices : sequence of float
        Positive real indices, from incident medium through optional
        air or coupling gel layers to the final medium. No absorption,
        lateral walk-off, thin-film interference or polarization mixing.
    """

    def __init__(self, *, indices: Sequence[float]) -> None:
        """
        Store the refractive indices in propagation order.

        Parameters
        ----------
        indices : sequence of float
            Positive real indices, from incident medium through optional
            air or coupling gel layers to the final medium. No absorption,
            lateral walk-off, thin-film interference or polarization mixing.
        """
        self.indices = np.array(indices, dtype=float)
        if self.indices.ndim != 1 or len(self.indices) < 2 or np.any(self.indices <= 0) or not np.isfinite(self.indices).all():
            raise ValueError("Supply at least two positive real refractive indices.")

    def transmission(self, *, cosine: ArrayLike) -> NDArray[np.float64]:
        """
        Return unpolarized power transmission including internal reflections.

        Parameters
        ----------
        cosine : array_like
            Direction cosine with respect to the incident normal in [0,1].

        Returns
        -------
        ndarray
            Transmitted power fraction of the same shape.
        """
        mu = np.asarray(cosine, dtype=float)
        if not np.all((mu >= 0) & (mu <= 1)):
            raise ValueError("Incident cosines must lie in [0,1].")
        tangent = self.indices[0] * np.sqrt(1 - mu**2)
        resistance = np.zeros((2, *mu.shape))
        for left, right in zip(self.indices[:-1], self.indices[1:]):
            if left == right:
                continue
            first = np.sqrt(np.maximum(0, 1 - (tangent / left) ** 2))
            second = np.sqrt(np.maximum(0, 1 - (tangent / right) ** 2))
            for pol, (a, b) in enumerate(((left * first, right * second), (right * first, left * second))):
                # R/(1-R) adds for reciprocal incoherent interfaces.
                resistance[pol] += np.divide((a - b) ** 2, 4 * a * b, out=np.full_like(mu, np.inf), where=(a * b) > 0)
        return (1 / (1 + resistance)).mean(axis=0)

    def diffuse_fraction(self, *, numerical_aperture: float | None = None) -> float:
        """
        Integrate Lambertian power through the stack into a normal fiber.

        Parameters
        ----------
        numerical_aperture : float, optional
            Maximum accepted n sin(theta). Omit to accept every transmitted ray.

        Returns
        -------
        float
            Accepted fraction relative to incident hemispherical power.
        """
        limit = float(self.indices.min())
        if numerical_aperture is not None:
            if not np.isfinite(numerical_aperture) or numerical_aperture < 0:
                raise ValueError("Invalid numerical aperture.")
            limit = min(limit, numerical_aperture)
        if limit == 0:
            return 0.0
        nodes, weights = np.polynomial.legendre.leggauss(64)
        # Integrate in normalized cosine at the limiting aperture to resolve
        # the critical angle and preserve reciprocity in both directions.
        fraction = (limit / self.indices[0]) ** 2
        t = (nodes + 1) / 2
        mu = np.sqrt(1 - fraction * (1 - t * t))
        return float(fraction * np.dot(weights * t, self.transmission(cosine=mu)))

    def boundary(self) -> MomentRT.boundary.RobinBoundary:
        """
        Return a Lambertian partial-current boundary accepting all exit angles.

        Returns
        -------
        RobinBoundary
            Condition derived from diffuse transmission.
        """
        return MomentRT.boundary.RobinBoundary(effective_reflectance=1 - self.diffuse_fraction())


class InterfaceP1:
    """
    Experimental discontinuous P1 with Lambertian interface currents.

    Parameters
    ----------
    boundaries : mapping
        Explicit external face conditions. Internal faces separate
        centroid-assigned material indices. Align the mesh to interfaces.
    """

    model_notes = ("Internal interfaces exchange diffuse partial currents. Nodal fluence averages one-sided traces for display.",)

    def __init__(self, *, boundaries: Mapping[MomentRT.boundary.Face, MomentRT.boundary.RobinBoundary | MomentRT.boundary.ReflectingBoundary]) -> None:
        """
        Validate all external face conditions.

        Parameters
        ----------
        boundaries : mapping
            Explicit external face conditions. Internal faces separate
            centroid-assigned material indices. Align the mesh to interfaces.
        """
        self.boundaries = MomentRT.transport.P1(boundaries=boundaries).boundaries

    def solve(self, *, medium: MomentRT.medium.StructuredMedium, source: MomentRT.source.UniformSurfaceSource, mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh) -> MomentRT.results.SimulationResult:
        """
        Solve diffusion with an independent trace on each side of an index jump.

        Parameters
        ----------
        medium : StructuredMedium
            Finite sample with nonabsorbing dielectric interfaces.
        source : UniformSurfaceSource
            Diffuse illumination already coupled into the medium.
        mesh : CartesianMesh or TetrahedralMesh
            Linear mesh with resolved material boundaries.

        Returns
        -------
        SimulationResult
            Averaged nodal display and exact element vertex values in
            diagnostics["element_fluence"], shape (T,4), in W/m².
        """
        prepared = MomentRT.transport.p1._PreparedDiffusion(medium=medium, mesh=mesh, source=source, boundaries=self.boundaries)
        geo = prepared.geometry
        units = MomentRT.units.ureg
        assert medium.background is not None
        samples = [medium.background, *(shape.material for shape in medium.structures)]
        materials = [item.at(wavelength=source.wavelength) for item in samples]
        absorption = np.array([item.absorption.to("1/m").magnitude for item in materials])[prepared.labels]
        diffusion = 1 / (3 * (absorption + np.array([item.reduced_scattering.to("1/m").magnitude for item in materials])[prepared.labels]))
        indices = np.array([item.refractive_index for item in materials])[prepared.labels]
        nodes = geo.tetrahedra
        # Each geometric vertex has one trace per distinct adjacent index.
        pairs, inverse = np.unique(np.column_stack((nodes.ravel(), np.repeat(indices, 4))), axis=0, return_inverse=True)
        cells = inverse.reshape(nodes.shape)
        original = pairs[:, 0].astype(int)
        space = OptiFEM.FunctionSpace(points=geo.points[original], cells=cells)
        size = len(original)
        exterior = {tuple(sorted(original[triangle])): triangle for triangle in space.boundary_facets}
        split_faces = {}
        leakage = np.zeros(len(space.boundary_facets))
        lookup = {tuple(sorted(triangle)): i for i, triangle in enumerate(space.boundary_facets)}
        for face, triangles in geo.faces.items():
            traces = []
            for triangle in triangles:
                trace = exterior[tuple(sorted(triangle))]
                mapping = dict(zip(original[trace], trace))
                traces.append([mapping[i] for i in triangle])
                leakage[lookup[tuple(sorted(trace))]] = self.boundaries[face].leakage_coefficient
            split_faces[face] = np.asarray(traces)
        operator = space.assembly_plan().assemble(diffusion=diffusion, reaction=absorption, boundary=leakage)
        faces = space.boundary_facets
        ordered = np.take_along_axis(faces, np.argsort(original[faces], axis=1), axis=1)
        order = np.lexsort(original[ordered].T)
        matches = np.all(original[ordered[order[1:]]] == original[ordered[order[:-1]]], axis=1)
        left = ordered[order[:-1][matches]]
        right = ordered[order[1:][matches]]
        if len(left):
            area = space.boundary_measures[order[:-1][matches]]
            mass = area[:, None, None] * (np.eye(3) + 1) / 12
            index_pairs = pairs[np.column_stack((left[:, 0], right[:, 0])), 1]
            coefficients = np.empty((len(left), 2))
            for first, second in np.unique(index_pairs, axis=0):
                transmission = np.array([InterfaceStack(indices=(first, second)).diffuse_fraction(), InterfaceStack(indices=(second, first)).diffuse_fraction()])
                denominator = 2 * (2 - transmission.sum())
                if denominator <= 1e-12:
                    raise ValueError("Nearly matched indices are ill-conditioned. Merge indistinguishable indices.")
                coefficients[np.all(index_pairs == [first, second], axis=1)] = transmission / denominator
            # The outgoing current on one side is exactly incoming on the other.
            for row, sign in ((left, 1), (right, -1)):
                for column, weight in ((left, coefficients[:, 0]), (right, -coefficients[:, 1])):
                    operator += OptiFEM.SparseMatrix.from_coo(size=size, rows=np.broadcast_to(row[:, :, None], mass.shape).ravel(), columns=np.broadcast_to(column[:, None, :], mass.shape).ravel(), values=(mass * (sign * weight[:, None, None])).ravel())
        load = np.zeros(size)
        local_load, _ = geo.source_load(source=source)
        condition = self.boundaries[source.face]
        assert isinstance(condition, MomentRT.boundary.RobinBoundary)
        np.add.at(load, split_faces[source.face].ravel(), local_load.ravel() * condition.source_factor)
        values = operator.solve(rhs=load)
        residual = float(np.linalg.norm(operator @ values - load) / np.linalg.norm(load))
        if not np.isfinite(residual) or residual > 1e-8:
            raise RuntimeError("Interface solve residual exceeded tolerance.")
        local = values[cells]
        flux = -diffusion[:, None] * np.einsum("ti,tij->tj", local, geo.gradients)
        unit = units.W / units.m**2
        escaping = {}
        fields: dict[str, MomentRT.fields.BoundaryField] = {}
        for face, triangles in split_faces.items():
            points, basis, weights = geo.quadrature[face]
            incident = prepared.unit_irradiance * source.optical_power.to("W").magnitude if face == source.face else 0
            outgoing = self.boundaries[face].leakage_coefficient * (values[triangles] @ basis.T - 2 * incident)
            escaping[face] = float(np.sum(weights * outgoing))
            fields[face] = MomentRT.fields.BoundaryField(face=face, positions=points * units.m, area_weights=weights * units.m**2, escaping_irradiance=outgoing * unit, sample_origin=medium.origin, sample_size=medium.size, wavelength=source.wavelength)
        balance, by_face = MomentRT.results._energy_accounting(incoming_power=source.optical_power, absorbed_watts=float(np.sum(geo.volumes * absorption * local.mean(axis=1))), escaping_watts=escaping)
        display = np.bincount(original, weights=values) / np.bincount(original)
        return MomentRT.results.SimulationResult(
            fluence=MomentRT.fields.ScalarField(mesh=mesh.copy(), values=display.reshape(mesh.shape) * unit, name="Trace-averaged fluence", metadata={"wavelength": source.wavelength, "transport": "Discontinuous partial-current P1", "sample_origin": medium.origin, "sample_size": medium.size}),
            flux=MomentRT.fields.VectorField(positions=geo.centers * units.m, values=flux * unit, name="Diffusive flux"),
            boundary_fields=fields,
            energy_balance=balance,
            outgoing_power_by_face=by_face,
            diagnostics={"linear_relative_residual": residual, "interface_faces": len(left), "element_fluence": local * unit, "source_quadrature_area": prepared.source_sampled_area * units.m**2, "source_geometric_area": prepared.source_geometric_area * units.m**2, "tetrahedron_count": len(nodes)},
        )
