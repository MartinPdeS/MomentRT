"""Steady-state full three-dimensional P3 transport using even-parity FEM."""

from __future__ import annotations
from collections.abc import Callable, Mapping
from functools import cached_property
from inspect import signature
from math import factorial
import numpy as np
import TypedUnit
import OptiFEM
import MomentRT
from MomentRT._fiber import AngularTrace
from MomentRT.transport.p1 import _PreparedMoments


class P3:
    """
    Full steady-state three-dimensional P3 transport on a finite sample.

    Parameters
    ----------
    boundaries : mapping of str to RobinBoundary
        Six matched-index faces with zero effective reflectance. Reflecting and
        index-mismatched boundaries are not implemented by this P3 solver.

    spatial_order : int
        One for linear or two for quadratic tetrahedra.
    linear_solver : str
        Direct lu, block-Jacobi gmres or two-level schwarz CG.
    partitions : int
        Number of spatial slabs for Schwarz.
    progress : callable, optional
        Receive relative residuals as the solve advances.
    initial : SimulationResult, optional
        Previous moment fields for a Schwarz warm start.

    Notes
    -----
    Six even harmonics are solved with linear or quadratic tetrahedral FEM; ten odd
    harmonics are reconstructed elementwise. Materials provide normalized
    scattering phase-function moments. Incident radiance can vary
    with angle within each launch cone. P3 is an angular approximation and requires
    validation for the intended configuration.
    """

    model_notes: tuple[str, ...] = (
        "P3 is a steady-state full three-dimensional angular-moment approximation through degree 3, not a solution of the full radiative transfer equation.",
        "P3 projects angular launch profiles and supports only zero-reflectance Robin faces with equal refractive index throughout; reflecting faces and index jumps are unsupported.",
        "Fiber collection integrates the even-parity trace; validate the selected model against an independent reference for the intended use.",
    )

    order = 3
    simplified = False
    linear_solver = "lu"
    _EVEN = [(degree, order) for degree in (0, 2) for order in range(-degree, degree + 1)]
    _ODD = [(degree, order) for degree in (1, 3) for order in range(-degree, degree + 1)]

    @staticmethod
    def _harmonics(*, directions: np.ndarray, modes: list[tuple[int, int]]) -> np.ndarray:
        """Evaluate orthonormal real harmonics in the documented ordering."""
        z = np.clip(directions[:, 2], -1, 1)

        phi = np.arctan2(directions[:, 1], directions[:, 0])

        values = []

        for degree, order in modes:
            absolute = abs(order)

            scale = np.sqrt((2 * degree + 1) / (4 * np.pi) * factorial(degree - absolute) / factorial(degree + absolute))

            # Include the Condon–Shortley phase in the associated polynomial.
            legendre = (-np.sqrt(1 - z**2)) ** absolute * np.polynomial.Legendre.basis(degree).deriv(absolute)(z)

            if order < 0:
                values.append(np.sqrt(2) * scale * legendre * np.sin(absolute * phi))
            elif order > 0:
                values.append(np.sqrt(2) * scale * legendre * np.cos(absolute * phi))
            else:
                values.append(scale * legendre)

        return np.column_stack(values)

    @staticmethod
    def _angular_quadrature(*, order: int = 3, normal: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
        """Integrate the sphere or the outward hemisphere about an axis-aligned normal."""
        nodes: np.ndarray
        weights: np.ndarray
        nodes, weights = np.polynomial.legendre.leggauss(max(8, order + 2))

        if normal is not None:
            nodes = (nodes + 1) / 2

            weights = weights / 2

        azimuth = 2 * np.pi * np.arange(2 * len(nodes)) / (2 * len(nodes))

        mu, angle = np.meshgrid(nodes, azimuth, indexing="ij")

        transverse = np.sqrt(1 - mu**2)

        local = np.column_stack(
            (
                transverse.ravel() * np.cos(angle.ravel()),
                transverse.ravel() * np.sin(angle.ravel()),
                mu.ravel(),
            )
        )

        if normal is not None:
            tangent = np.eye(3)[(int(np.argmax(np.abs(normal))) + 1) % 3]

            other = np.cross(normal, tangent)

            local = local[:, 0, None] * tangent + local[:, 1, None] * other + local[:, 2, None] * normal

        return local, np.repeat(weights, len(azimuth)) * (2 * np.pi / len(azimuth))

    @classmethod
    def _angular_operators(
        cls,
        *,
        order: int = 3,
    ) -> tuple[
        np.ndarray,
        np.ndarray,
        dict[MomentRT.boundary.Face, np.ndarray],
        dict[MomentRT.boundary.Face, np.ndarray],
    ]:
        """Build exact P3 streaming and matched-index half-range matrices."""
        directions, weights = cls._angular_quadrature(order=order)

        even = cls._harmonics(directions=directions, modes=[(degree, m) for degree in range(0, order, 2) for m in range(-degree, degree + 1)])

        odd = cls._harmonics(directions=directions, modes=[(degree, m) for degree in range(1, order + 1, 2) for m in range(-degree, degree + 1)])

        streaming = np.einsum("q,qo,qi,qe->ioe", weights, odd, directions, even)

        current = np.einsum("q,qo,qi->io", weights, odd, directions)

        boundary = {}

        illumination = {}

        for face in MomentRT.boundary.FACES:
            normal = np.zeros(3)

            normal["xyz".index(face[0])] = -1 if face.endswith("min") else 1

            outward, face_weights = cls._angular_quadrature(normal=normal, order=order)

            face_even = cls._harmonics(directions=outward, modes=[(degree, m) for degree in range(0, order, 2) for m in range(-degree, degree + 1)])

            weighted_mu = face_weights * (outward @ normal)

            boundary[face] = 2 * np.einsum("q,qa,qb->ab", weighted_mu, face_even, face_even)

            illumination[face] = np.einsum("q,qa->a", weighted_mu, face_even) / np.pi

        return streaming, current, boundary, illumination

    def __init__(
        self,
        *,
        boundaries: Mapping[
            MomentRT.boundary.Face,
            MomentRT.boundary.RobinBoundary | MomentRT.boundary.ReflectingBoundary,
        ],
        spatial_order: int = 1,
        linear_solver: str = "lu",
        partitions: int = 4,
        progress: Callable[[float], None] | None = None,
        initial: MomentRT.results.SimulationResult | None = None,
    ) -> None:
        """
        Configure matched-index P3 boundaries.

        Parameters
        ----------
        boundaries : mapping of str to RobinBoundary
            Six zero-reflectance Robin faces.
        spatial_order : int
            One for linear or two for quadratic tetrahedra.
        linear_solver : str
            Direct lu, block-Jacobi gmres or two-level schwarz CG.
        partitions : int
            Number of spatial slabs for Schwarz.
        progress : callable, optional
            Receive relative residuals as the solve advances.
        initial : SimulationResult, optional
            Previous moment fields for a Schwarz warm start.
        """
        if type(spatial_order) is not int or spatial_order not in (1, 2) or type(partitions) is not int or partitions < 1:
            raise ValueError("Choose spatial order 1 or 2 and a positive partition count.")
        if linear_solver not in ("lu", "gmres", "schwarz") or initial is not None and linear_solver != "schwarz":
            raise ValueError("Choose lu, gmres or schwarz. Warm starts require schwarz.")
        self.spatial_order, self.linear_solver = spatial_order, linear_solver
        self.partitions, self.progress, self.initial = partitions, progress, initial
        if self.simplified:
            self.boundaries = MomentRT.transport.SP3(boundaries=boundaries).boundaries
            return
        validated = MomentRT.transport.diffusion.Diffusion(boundaries=boundaries)

        unsupported = [face for face, boundary in validated.boundaries.items() if not isinstance(boundary, MomentRT.boundary.RobinBoundary) or boundary.effective_reflectance != 0]

        if unsupported:
            raise ValueError(f"P3 supports only zero-reflectance Robin boundaries on all faces. Unsupported faces: {', '.join(unsupported)}.")

        self.boundaries = validated.boundaries

    def _prepare(
        self,
        *,
        medium: MomentRT.medium.StructuredMedium,
        source: MomentRT.source.UniformSurfaceSource,
        mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh,
    ) -> _PreparedP3:
        validated = MomentRT.transport.SP3(boundaries=self.boundaries) if self.simplified else P3(boundaries=self.boundaries)
        prepared = _PreparedP3(medium=medium, source=source, mesh=mesh, boundaries=validated.boundaries)
        prepared.model = self
        return prepared

    def solve(
        self,
        *,
        medium: MomentRT.medium.StructuredMedium,
        source: MomentRT.source.UniformSurfaceSource,
        mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh,
    ) -> MomentRT.results.SimulationResult:
        """
        Solve the P3 moment equations at the source wavelength.

        Parameters
        ----------
        medium : StructuredMedium
            Finite sample with explicitly configured material anisotropies.
        source : UniformSurfaceSource or SurfaceSource
            Incoming disk or full-face illumination.
        mesh : CartesianMesh or TetrahedralMesh
            Nodes spanning the sample.

        Returns
        -------
        SimulationResult
            Fluence, element-centered flux, detector boundary fields, and six
            named nodal even-moment coefficients.
        """
        prepared = self._prepare(medium=medium, source=source, mesh=mesh)

        return prepared.solve(medium=medium, source=source, mesh=mesh)


class PN(P3):
    """
    Experimental full odd-order spherical harmonics with matched Robin faces.

    Parameters
    ----------
    order : int
        Positive odd degree. Dense block assembly grows rapidly with order.
    boundaries : mapping
        Matched-index conditions on every face.
    spatial_order : int
        One for linear or two for quadratic tetrahedra.
    linear_solver : str
        Direct lu, block-Jacobi gmres or two-level schwarz CG.
    partitions : int
        Number of spatial slabs for Schwarz.
    progress : callable, optional
        Receive relative residuals as the solve advances.
    initial : SimulationResult, optional
        Previous moment fields for a Schwarz warm start.
    """

    def __init__(
        self,
        *,
        order: int,
        boundaries: Mapping[MomentRT.boundary.Face, MomentRT.boundary.RobinBoundary | MomentRT.boundary.ReflectingBoundary],
        spatial_order: int = 1,
        linear_solver: str = "lu",
        partitions: int = 4,
        progress: Callable[[float], None] | None = None,
        initial: MomentRT.results.SimulationResult | None = None,
    ) -> None:
        """
        Configure degree, boundary closure and sparse solution method.

        Parameters
        ----------
        order : int
            Positive odd degree. Dense block assembly grows rapidly with order.
        boundaries : mapping
            Matched-index conditions on every face.
        spatial_order : int
            One for linear or two for quadratic tetrahedra.
        linear_solver : str
            Direct lu, block-Jacobi gmres or two-level schwarz CG.
        partitions : int
            Number of spatial slabs for Schwarz.
        progress : callable, optional
            Receive relative residuals as the solve advances.
        initial : SimulationResult, optional
            Previous moment fields for a Schwarz warm start.
        """
        if type(order) is not int or order < 1 or order % 2 == 0:
            raise ValueError("Choose a positive odd angular order.")
        super().__init__(boundaries=boundaries, spatial_order=spatial_order, linear_solver=linear_solver, partitions=partitions, progress=progress, initial=initial)
        self.order = order
        self.linear_solver = linear_solver
        self.model_notes = (f"Experimental {'simplified' if self.simplified else 'full'} angular order {order} with angular fiber illumination and collection.",)


class SPN(PN):
    """
    Simplified odd-order Legendre system with matched Robin or reflecting walls.

    Parameters
    ----------
    order : int
        Positive odd degree.
    boundaries : mapping
        Explicit conditions on all six faces.
    spatial_order : int
        One for linear or two for quadratic tetrahedra.
    linear_solver : str
        Direct lu, block-Jacobi gmres or two-level schwarz CG.
    partitions : int
        Number of spatial slabs for Schwarz.
    progress : callable, optional
        Receive relative residuals as the solve advances.
    initial : SimulationResult, optional
        Previous moment fields for a Schwarz warm start.
    """

    simplified = True


class _PreparedP3(_PreparedMoments):
    """Prepare physical geometry once for one solve or wavelength sweep."""

    model: P3

    @cached_property
    def spatial(self) -> OptiFEM.FunctionSpace:
        """Return the shared linear or edge-enriched spatial space in metres."""
        return self.geometry.space.quadratic() if self.model.spatial_order == 2 else self.geometry.space

    @cached_property
    def traces(self) -> dict[str, tuple[np.ndarray, np.ndarray]]:
        """Match face nodes to boundary quadrature, retaining triangle orientation."""
        space = self.spatial
        edges = {}
        if space.order == 2:
            for k, (i, j) in enumerate(((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)), 4):
                for a, b, c in space.cells[:, [i, j, k]]:
                    edges[min(a, b), max(a, b)] = c
        traces: dict[str, tuple[np.ndarray, np.ndarray]] = {}
        for face, tri in self.geometry.faces.items():
            basis = self.geometry.quadrature[face][1]
            if space.order == 2:
                mid = np.array([[edges[min(a, b), max(a, b)] for a, b in zip(row, np.roll(row, -1))] for row in tri])
                tri = np.column_stack((tri, mid))
                basis = np.column_stack((basis * (2 * basis - 1), 4 * basis * np.roll(basis, -1, axis=1)))
            traces[face] = (tri, basis)
        return traces

    @cached_property
    def _face_masses(self) -> dict[MomentRT.boundary.Face, OptiFEM.SparseMatrix]:
        """Reuse the six half-range surface integrals across wavelengths."""
        facets = self.spatial.boundary_facets[:, :3]
        tags = {tuple(row): i for i, row in enumerate(np.sort(facets, axis=1))}
        masses = {}
        for face, tri in self.geometry.faces.items():
            mask = np.zeros(len(facets))
            mask[[tags[tuple(row)] for row in np.sort(tri, axis=1)]] = 1
            masses[face] = self.spatial.boundary_mass(coefficient=mask)
        return masses

    def solve(
        self,
        *,
        medium: MomentRT.medium.StructuredMedium,
        source: MomentRT.source.UniformSurfaceSource,
        mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh,
    ) -> MomentRT.results.SimulationResult:
        materials = MomentRT.transport.diffusion._finite_materials_at(medium=self.medium, wavelength=source.wavelength)

        names = ["background", *(shape.name for shape in self.medium.structures)]

        missing = [name for name, material in zip(names, materials) if material.anisotropy is None and isinstance(material.phase_function, MomentRT.phase_function.HenyeyGreenstein)]

        if missing:
            raise ValueError("P3 requires anisotropy on every material using Henyey–Greenstein; missing for: " + ", ".join(missing))

        TypedUnit.validate_quantity(
            registry=MomentRT.units.ureg,
            value=source.optical_power,
            unit="W",
            name="optical_power",
            shape=(),
            positive=True,
        )

        absorption = np.array([material.absorption.to("1/m").magnitude for material in materials])

        for material in materials:
            for field in ("absorption", "reduced_scattering"):
                MomentRT.units.validate_units(value=getattr(material, field), name=field, unit="1/m", shape=(), nonnegative=True)
        scattering = np.array([material.reduced_scattering.to("1/m").magnitude for material in materials])

        order = self.model.order
        name = f"{'SP' if self.model.simplified else 'P'}{order}"
        factors = np.array([material._transport_factors(order=order) for material in materials])
        if self.model.simplified:
            # Scalar even Legendre modes and one odd vector per odd degree.
            # Replicate the slab streaming coupling along the three spatial axes.
            even_modes = [(degree, 0) for degree in range(0, order, 2)]
            odd_modes = [(degree, axis) for degree in range(1, order + 1, 2) for axis in range(3)]
            nodes, angular_weights = np.polynomial.legendre.leggauss(order + 2)
            degrees = np.arange(order + 1)
            basis = np.sqrt((2 * degrees + 1) / (4 * np.pi))
            polynomials = np.polynomial.legendre.legvander(nodes, order) * basis
            coupling = 2 * np.pi * polynomials[:, 1::2].T @ ((angular_weights * nodes)[:, None] * polynomials[:, ::2])
            streaming = np.einsum("ij,oe->ioje", np.eye(3), coupling).reshape(3, len(odd_modes), len(even_modes))
            current = np.sqrt(4 * np.pi) * streaming[:, :, 0]
            mu = (nodes + 1) / 2
            half = (np.polynomial.legendre.legvander(mu, order) * basis)[:, ::2]
            boundary = 2 * np.pi * half.T @ ((angular_weights * mu)[:, None] * half)
            face_matrices = {face: boundary if isinstance(condition, MomentRT.boundary.RobinBoundary) else np.zeros_like(boundary) for face, condition in self.boundaries.items()}
            face_source = {face: half.T @ (angular_weights * mu) for face in self.boundaries}
        else:
            even_modes = [(degree, m) for degree in range(0, order, 2) for m in range(-degree, degree + 1)]
            odd_modes = [(degree, m) for degree in range(1, order + 1, 2) for m in range(-degree, degree + 1)]
            streaming, current, face_matrices, face_source = P3._angular_operators(order=order)

        geometry = self.geometry

        space = self.spatial
        count = len(space.points)
        vertices = len(geometry.points)
        elements = space.cells
        key = (absorption.tobytes(), scattering.tobytes(), factors.tobytes())
        reused_plan = getattr(self, "_coefficients", None) == key
        if not reused_plan:
            self._system = None
            self._coefficients = None
            local_shape = (len(elements), elements.shape[1], elements.shape[1])
            gradients = geometry.gradients[:, None]
            if space.order == 2:
                # The symmetric four-point rule integrates products of linear basis gradients exactly.
                bary = (1 - 1 / np.sqrt(5)) / 4 + np.eye(4) / np.sqrt(5)
                left, right = np.array(((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))).T
                gradients = np.concatenate(((4 * bary[None, :, :, None] - 1) * gradients, 4 * (bary[None, :, left, None] * gradients[:, :, right] + bary[None, :, right, None] * gradients[:, :, left])), axis=2)
            self.center_gradients = gradients.mean(axis=1)
            masses = {label: space.mass(coefficient=(self.labels == label).astype(float)) if space.order == 2 else pair[1] for label, pair in self.region_matrices.items()}
            rows = np.broadcast_to(elements[:, :, None], local_shape).ravel()
            columns = np.broadcast_to(elements[:, None, :], local_shape).ravel()

            blocks: list[list[OptiFEM.SparseMatrix]] = []

            region_operators = {}

            for label in self.region_matrices:
                selection = self.labels == label

                odd_sigma = np.array([absorption[label] + scattering[label] * factors[label, degree] for degree, _ in odd_modes])

                diffusion = np.einsum("ioe,o,jof->eijf", streaming, 1 / odd_sigma, streaming)

                even_sigma = np.array([absorption[label] if degree == 0 else absorption[label] + scattering[label] * factors[label, degree] for degree, _ in even_modes])

                region_operators[label] = (selection, diffusion, even_sigma)

            for a in range(len(even_modes)):
                blocks.append([])
                for b in range(len(even_modes)):
                    local = np.zeros(local_shape)

                    for selection, diffusion, _ in region_operators.values():
                        selected = gradients[selection]
                        volumes = geometry.volumes[selection]

                        local[selection] = (
                            volumes[:, None, None]
                            * np.einsum(
                                "tqai,ij,tqbj->tab",
                                selected,
                                diffusion[a, :, :, b],
                                selected,
                            )
                            / gradients.shape[1]
                        )

                    blocks[a].append(OptiFEM.SparseMatrix.from_coo(size=count, rows=rows, columns=columns, values=local.ravel()))

                    if a == b:
                        for label, (_, _, even_sigma) in region_operators.items():
                            blocks[a][b] += even_sigma[a] * masses[label]

            for face, matrix in self._face_masses.items():
                for a in range(len(even_modes)):
                    for b in range(len(even_modes)):
                        blocks[a][b] += face_matrices[face][a, b] * matrix

            operator = OptiFEM.SparseMatrix.from_blocks(blocks=blocks)
            if self.model.linear_solver == "schwarz":
                axis = np.ptp(space.points, axis=0).argmax()
                groups = np.empty(count, dtype=int)
                groups[np.argsort(space.points[:, axis], kind="stable")] = np.arange(count) * min(self.model.partitions, count) // count
                solver = OptiFEM.SchwarzSolver(matrix=operator, partitions=np.tile(groups, len(even_modes)), coarse=True)
            elif self.model.linear_solver == "gmres" and len(even_modes) > 1:
                solver = operator.factorize(method="gmres", preconditioner="block_jacobi", blocks=len(even_modes))
            else:
                solver = operator.factorize()
            self._system = (operator, solver)
            self._coefficients = key
        else:
            assert self._system is not None
            operator, solver = self._system

        power = source.optical_power.to("W").magnitude

        # Diffuse disks share the same projection. Finite cones require
        # individual angular projections even when their footprints overlap.
        drive = np.zeros((len(even_modes), count))
        for cone, irradiance, component in self.launches:
            if space.order == 2:
                face = self.source.face
                tri, basis = self.traces[face]
                local_load = (irradiance * geometry.quadrature[face][2]) @ basis
                condition = self.boundaries[face]
                assert isinstance(condition, MomentRT.boundary.RobinBoundary)
                component = np.bincount(tri.ravel(), weights=local_load.ravel(), minlength=count) * condition.source_factor
            projection = face_source[self.source.face]
            if cone is not None:
                # The antipodal ray has identical even harmonics.
                projection = np.average(cone.basis(modes=even_modes, simplified=self.model.simplified), axis=0, weights=cone.weights)
            drive += projection[:, None] * component
        load = drive.ravel() * power

        history: tuple[float, ...] = ()
        if self.model.linear_solver == "schwarz":
            initial: np.ndarray | None = None
            previous = self.model.initial
            if previous is not None:
                old = MomentRT.fem.FiniteElementGeometry(mesh=previous.fluence.mesh).space
                transfer = OptiFEM.FieldTransfer(source=old, target=geometry.space)
                initial = np.zeros_like(drive)
                for k, (degree, m) in enumerate(even_modes):
                    prior = previous.moments.get(f"l{degree}_m{m}")
                    if prior is not None:
                        initial[k, :vertices] = transfer.apply(values=prior.values.to("W/m**2").magnitude.ravel())
                if space.order == 2:
                    initial[:, elements[:, 4:]] = 0.5 * (initial[:, elements[:, [0, 1, 2, 0, 1, 2]]] + initial[:, elements[:, [1, 2, 0, 3, 3, 3]]])
                initial = initial.ravel()
            live = "callback" in signature(solver.solve).parameters
            options = {} if self.model.progress is None or not live else {"callback": self.model.progress}
            solution, history = solver.solve(rhs=load, initial=initial, rtol=1e-10, **options)
            if not live and self.model.progress is not None:
                for value in history:
                    self.model.progress(value)
        else:
            solution = solver.solve(rhs=load)

        if not np.all(np.isfinite(solution)):
            raise RuntimeError(f"The {name} solve returned nonfinite moments.")

        residual = np.linalg.norm(operator @ solution - load) / np.linalg.norm(load)

        if not history:
            history = (float(residual),)
            if self.model.progress is not None:
                self.model.progress(float(residual))
        if residual > 1e-8:
            raise RuntimeError(f"{name} linear residual is too large: {residual:g}.")

        even = solution.reshape(len(even_modes), count)

        scalar = np.sqrt(4 * np.pi) * even[0]

        gradients = np.einsum(
            "tek,tki->tei",
            even[:, elements].transpose(1, 0, 2),
            self.center_gradients,
        )

        odd_degrees = [degree for degree, _ in odd_modes]

        odd_sigma = absorption[self.labels, None] + scattering[self.labels, None] * factors[self.labels][:, odd_degrees]

        odd = -np.einsum("ioe,tei->to", streaming, gradients) / odd_sigma

        flux = np.einsum("io,to->ti", current, odd)

        absorbed = np.sum(absorption[self.labels] * geometry.volumes * (scalar[elements] @ (np.array([-0.05] * 4 + [0.2] * 6) if space.order == 2 else np.full(4, 0.25))))

        unit = MomentRT.units.ureg.watt / MomentRT.units.ureg.meter**2

        boundary_fields: dict[str, MomentRT.fields.BoundaryField] = {}

        escaping = {}

        for face, triangles in geometry.faces.items():
            quadrature, barycentric, weights = geometry.quadrature[face]

            triangles, barycentric = self.traces[face]
            even_face = np.einsum("qa,eta->etq", barycentric, even[:, triangles])

            incoming = self.unit_irradiance * power if face == self.source.face else 0

            net = np.sqrt(4 * np.pi) * (np.einsum("a,atq->tq", face_matrices[face][0], even_face) - 2 * face_source[face][0] * incoming)

            outgoing = net + incoming

            escaping[face] = float(np.sum(outgoing * weights))

            boundary_fields[face] = MomentRT.fields.BoundaryField(
                face=face,
                positions=quadrature * MomentRT.units.ureg.meter,
                area_weights=weights * MomentRT.units.ureg.meter**2,
                escaping_irradiance=outgoing * unit,
                sample_origin=self.medium.origin,
                sample_size=self.medium.size,
                wavelength=source.wavelength,
            )
            if isinstance(self.boundaries[face], MomentRT.boundary.RobinBoundary):
                incident = [(cone, irradiance * power) for cone, irradiance, _ in self.launches] if face == self.source.face else []
                boundary_fields[face]._angular = AngularTrace(even_face, even_modes, self.model.simplified, incident)

        result_mesh = self.mesh.copy()

        metadata = {
            "transport": f"steady-state {name} even-parity FEM",
            "wavelength": source.wavelength.copy(),
            "sample_origin": self.medium.origin.copy(),
            "sample_size": self.medium.size.copy(),
            "coefficient_sampling": "element centroid",
            "source_face": self.source.face,
        }

        moments = {
            f"l{degree}_m{order}": MomentRT.fields.ScalarField(
                mesh=result_mesh,
                values=even[index, :vertices].reshape(self.mesh.shape) * unit,
                name=f"{name} harmonic l={degree}, m={order}",
                metadata=metadata,
            )
            for index, (degree, order) in enumerate(even_modes)
        }

        reused = self.solve_count > 0

        self.solve_count += 1

        energy_balance, outgoing_power_by_face = MomentRT.results._energy_accounting(
            incoming_power=source.optical_power,
            absorbed_watts=absorbed,
            escaping_watts=escaping,
        )

        result = MomentRT.results.SimulationResult(
            fluence=MomentRT.fields.ScalarField(
                mesh=result_mesh,
                values=scalar[:vertices].reshape(self.mesh.shape) * unit,
                name="Fluence rate",
                metadata=metadata,
            ),
            flux=MomentRT.fields.VectorField(
                positions=geometry.centers * MomentRT.units.ureg.meter,
                values=flux * unit,
                name=f"{name} flux",
            ),
            moments=moments,
            energy_balance=energy_balance,
            outgoing_power_by_face=outgoing_power_by_face,
            diagnostics={
                "fem_backend": geometry.backend,
                "linear_solver": "OptiFEM",
                "linear_relative_residual": residual,
                "solver_method": self.model.linear_solver,
                "residual_history": history,
                "plan_reused": reused_plan,
                "spatial_order": space.order,
                "unknowns": len(solution),
                **({"quadratic_fluence": scalar * unit, "quadratic_cells": elements, "quadratic_points": space.points * MomentRT.units.ureg.m} if space.order == 2 else {}),
                "source_quadrature_area": self.source_sampled_area * MomentRT.units.ureg.meter**2,
                "source_geometric_area": self.source_geometric_area * MomentRT.units.ureg.meter**2,
                "tetrahedron_count": len(geometry.tetrahedra),
                "minimum_fluence": scalar.min() * unit,
                "preparation_reused": reused,
            },
            boundary_fields=boundary_fields,
        )
        if space.order == 2:
            result.fluence.quadratic = (elements, scalar * unit)
        return result
