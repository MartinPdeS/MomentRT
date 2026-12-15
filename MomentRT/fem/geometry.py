"""Prepared finite-element geometry and face-based calculations."""

from __future__ import annotations
from collections.abc import Mapping
from functools import cached_property
import numpy as np
from numpy.typing import NDArray
import OptiFEM
import MomentRT


class FiniteElementGeometry:
    """Prepare numerical geometry for a fixed finite tetrahedral mesh.

    Parameters
    ----------
    mesh : CartesianMesh or TetrahedralMesh
        Mesh providing nodes and tetrahedra. Cartesian cells are subdivided
        into six tetrahedra. Coordinates and quadrature are stored in SI units.

    Notes
    -----
    This numerical snapshot is prepared per solver call and must be rebuilt
    after changing the mesh. Element centers and gradients are not smoothed
    across material interfaces.
    """

    def __init__(self, *, mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh) -> None:
        """Initialize finite-element geometry from a mesh.

        Parameters
        ----------
        mesh : CartesianMesh or TetrahedralMesh
            Nodes and tetrahedra used for finite-element discretization.
        """

        self.points = mesh.points.to("m").magnitude.reshape(-1, 3)

        self.tetrahedra = mesh.tetrahedra if isinstance(mesh, MomentRT.mesh.TetrahedralMesh) else MomentRT.fem.tetrahedralize(mesh=mesh)

        self.volumes, self.gradients = MomentRT.fem.element_geometry(
            points=self.points,
            tetrahedra=self.tetrahedra,
        )

        self.centers = self.points[self.tetrahedra].mean(axis=1)

        self.faces = (
            mesh.faces
            if isinstance(mesh, MomentRT.mesh.TetrahedralMesh)
            else MomentRT.fem.boundary_triangles(
                tetrahedra=self.tetrahedra,
                shape=mesh.shape,
            )
        )

        self.quadrature = {
            face: MomentRT.fem.triangle_quadrature(
                points=self.points,
                triangles=triangles,
            )
            for face, triangles in self.faces.items()
        }

    def source_irradiance(self, *, source: MomentRT.source.UniformSurfaceSource) -> tuple[NDArray[np.float64], float]:
        """Evaluate incoming irradiance on the source's prepared face.

        Parameters
        ----------
        source : UniformSurfaceSource, SurfaceSource, or SurfaceSourceGroup
            Incoming diffuse illumination. Its optical power is already
            coupled into the sample.

        Returns
        -------
        tuple of ndarray and float
            Incoming irradiance in W/m², shape (F, 3), at the face quadrature
            points, and sampled source area in m². Group area is the sum of
            member areas, which can count overlapping footprints more than once.

        Raises
        ------
        SourceResolutionError
            If a source footprint contains no face quadrature points.
        """
        quadrature, _, weights = self.quadrature[source.face]

        return MomentRT.fem.source_irradiance(
            quadrature=quadrature,
            weights=weights,
            source=source,
        )

    def source_load(self, *, source: MomentRT.source.UniformSurfaceSource) -> tuple[NDArray[np.float64], float]:
        """Integrate incoming irradiance against the prepared face basis.

        Parameters
        ----------
        source : UniformSurfaceSource, SurfaceSource, or SurfaceSourceGroup
            Incoming diffuse illumination already coupled into the sample.

        Returns
        -------
        tuple of ndarray and float
            Triangle-local nodal loads in watts, shape (F, 3), and sampled
            source area in m². The Robin source factor is not applied.

        Notes
        -----
        The precomputed three-point rule normalizes sampled incoming power;
        footprint-area agreement alone does not establish mesh convergence.
        """
        _, barycentric, weights = self.quadrature[source.face]

        irradiance, sampled_area = self.source_irradiance(source=source)

        local_load = np.einsum("tq,qa->ta", weights * irradiance, barycentric)

        return local_load, sampled_area

    @cached_property
    def space(self) -> OptiFEM.FunctionSpace:
        """Return the native space in SI units, built only for matrix assembly."""
        return OptiFEM.FunctionSpace(
            points=self.points,
            cells=self.tetrahedra,
        )

    @property
    def backend(self) -> str:
        """Return the scalar element assembly backend."""
        return "OptiFEM"

    def region_matrices(self, *, labels: NDArray[np.int64]) -> dict[int, tuple[OptiFEM.SparseMatrix, OptiFEM.SparseMatrix]]:
        """Build the stiffness and mass operators used throughout a sweep.

        Parameters
        ----------
        labels : ndarray of int, shape (T,)
            Material label per tetrahedron, in input connectivity order.

        Returns
        -------
        dict
            Stiffness in metres and mass in cubic metres per occupied label.
        """
        operators = {}

        for label in np.unique(labels):
            coefficient = (labels == label).astype(float)

            operators[int(label)] = (
                self.space.stiffness(coefficient=coefficient),
                self.space.mass(coefficient=coefficient),
            )

        return operators

    @cached_property
    def _boundary_indices(self) -> dict[MomentRT.boundary.Face, NDArray[np.int64]]:
        """Match exterior triangles by node identity, independent of orientation."""
        indices = {tuple(nodes): index for index, nodes in enumerate(np.sort(self.space.boundary_facets, axis=1))}

        return {face: np.array([indices[tuple(sorted(nodes))] for nodes in triangles], dtype=np.int64) for face, triangles in self.faces.items()}

    def boundary_operator(self, *, coefficients: Mapping[MomentRT.boundary.Face, float]) -> OptiFEM.SparseMatrix:
        """Assemble a weighted surface mass matrix on selected faces.

        Parameters
        ----------
        coefficients : mapping of str to float
            Dimensionless weights by sample face. Omitted faces have zero weight.

        Returns
        -------
        OptiFEM.SparseMatrix
            Nodal surface mass matrix in square metres.
        """

        values = np.zeros(len(self.space.boundary_facets))

        for face, weight in coefficients.items():
            values[self._boundary_indices[face]] = weight

        return self.space.boundary_mass(coefficient=values)
