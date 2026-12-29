"""Finite-sample steady-state P1 transport."""

from __future__ import annotations
import copy
from time import perf_counter
from functools import reduce
from collections.abc import Iterator, Mapping
from dataclasses import dataclass
import numpy as np
import TypedUnit
from numpy.typing import NDArray
from pint import Quantity
import OptiFEM
import MomentRT
from MomentRT._fiber import Cone


def _finite_materials_at(*, medium: MomentRT.medium.StructuredMedium, wavelength: Quantity) -> list[MomentRT.material.Material]:
    """Resolve finite material coefficients and the supported interface convention.

    Parameters
    ----------
    medium : StructuredMedium
        Finite sample with a background and no internal refractive-index jumps.
    wavelength : pint.Quantity
        Positive scalar vacuum wavelength, with length units.

    Returns
    -------
    list of Material
        Resolved background followed by structure materials; internal index
        jumps are rejected.
    """
    if medium.background is None:
        raise ValueError("Configure the sample background before solving.")

    materials = [
        medium.background.at(wavelength=wavelength),
        *(shape.material.at(wavelength=wavelength) for shape in medium.structures),
    ]

    if any(material.refractive_index != materials[0].refractive_index for material in materials):
        names = ["background", *(shape.name for shape in medium.structures)]

        indices = ", ".join(f"{name!r}={material.refractive_index:g}" for name, material in zip(names, materials))

        raise ValueError(f"Internal refractive-index jumps are not supported by this continuous-fluence FEM solver at {wavelength:~P}: {indices}.")

    return materials


class P1:
    """
    Steady-state P1 diffusion with linear tetrahedral finite elements.

    Geometry preparation is scoped to a solve or wavelength sweep. No persistent
    cache survives changes to a sample, source, mesh, or boundary configuration.

    Parameters
    ----------
    boundaries : mapping of str to RobinBoundary or ReflectingBoundary
        Conditions for exactly all six sample faces. Reflecting faces cannot
        carry illumination.
    retain_adjoint : bool, optional
        Keep the prepared solver and FEM data for detector sensitivities.
        Default is False. Each retained wavelength needs its own factors.
    linear_solver : str, optional
        Choose lu, ldlt, cg, auto (CG), or matrix_free. Defaults to LU on CPU and CG for device requests.
    backend : str, optional
        Choose cpu (default), auto, metal or cuda. GPU support requires assembled CG.
    precision : str, optional
        Choose float64 (default) or mixed with double-precision residual checks. Metal requires mixed.
    preconditioner : str, optional
        Choose auto, none, jacobi, incomplete_cholesky or amg for assembled CG.
    workers : int, optional
        Native worker limit from 1 to 64 for planned assembly and independent CPU CG source columns.
    initial : ScalarField, optional
        Previous fluence in W/m² for a CG warm start, transferred on the linear mesh.

    Notes
    -----
    The steady-state P1 equation is -div(D grad(Phi)) + mu_a Phi = 0,
    with J = -D grad(Phi). Linear tetrahedra use centroid-sampled material
    coefficients. Fluence is continuous across interfaces; internal
    refractive-index jumps are unsupported. Footprint and unaligned interface
    errors require mesh refinement. Geometry preparation is scoped to a
    solve or sweep, with no persistent cache.
    """

    model_notes: tuple[str, ...] = (
        "Diffusion is a steady-state P1 approximation on a finite sample, using linear tetrahedra and centroid-sampled material coefficients.",
        "Fluence is continuous across internal interfaces; refractive-index jumps are unsupported, while absorption and reduced scattering may vary.",
        "P1 diffusion is least reliable close to illumination and in weakly scattering regions; mesh refinement does not remove this model error.",
        "Robin effective_reflectance is supplied explicitly and is not inferred from refractive index.",
    )

    def __init__(
        self,
        *,
        boundaries: Mapping[
            MomentRT.boundary.Face,
            MomentRT.boundary.RobinBoundary | MomentRT.boundary.ReflectingBoundary,
        ],
        retain_adjoint: bool = False,
        linear_solver: str | None = None,
        backend: str = "cpu",
        precision: str = "float64",
        preconditioner: str = "auto",
        workers: int = 1,
        initial: MomentRT.fields.ScalarField | None = None,
    ) -> None:
        """
        Initialize the Diffusion configuration.

        Parameters
        ----------
        boundaries : mapping of str to RobinBoundary or ReflectingBoundary
            Conditions for exactly all six sample faces. Reflecting faces cannot
            carry illumination.
        retain_adjoint : bool, optional
            Keep the prepared solver and FEM data for detector sensitivities.
            Default is False. Each retained wavelength needs its own factors.
        linear_solver : str, optional
            Choose lu, ldlt, cg, auto (CG), or matrix_free. Defaults to LU on CPU and CG for device requests.
        backend : str, optional
            Choose cpu (default), auto, metal or cuda. GPU support requires assembled CG.
        precision : str, optional
            Choose float64 (default) or mixed with double-precision residual checks. Metal requires mixed.
        preconditioner : str, optional
            Choose auto, none, jacobi, incomplete_cholesky or amg for assembled CG.
        workers : int, optional
            Native worker limit from 1 to 64 for planned assembly and independent CPU CG source columns.
        initial : ScalarField, optional
            Previous fluence in W/m² for a CG warm start, transferred on the linear mesh.
        """

        if set(boundaries) != set(MomentRT.boundary.FACES):
            raise ValueError(f"Configure exactly these boundary faces: {MomentRT.boundary.FACES}.")

        if any(
            not isinstance(
                condition,
                (MomentRT.boundary.RobinBoundary, MomentRT.boundary.ReflectingBoundary),
            )
            for condition in boundaries.values()
        ):
            raise TypeError("Each face requires RobinBoundary or ReflectingBoundary.")

        if backend not in ("auto", "cpu", "metal", "cuda") or precision not in ("float64", "mixed"):
            raise ValueError("P1 requires cpu, auto, metal or cuda and float64 or mixed precision.")
        if backend == "metal" and precision != "mixed":
            raise ValueError("Metal requires mixed precision for P1.")
        if linear_solver is None:
            linear_solver = "lu" if backend == "cpu" and precision == "float64" else "cg"
        if (backend in ("metal", "cuda") or precision == "mixed") and (linear_solver not in ("auto", "cg") or preconditioner not in ("auto", "none", "jacobi")):
            raise ValueError("GPU and mixed precision require assembled CG with Jacobi or no preconditioner.")
        self.backend = backend
        self.precision = precision
        if linear_solver not in ("lu", "ldlt", "cg", "matrix_free", "auto"):
            raise ValueError("Unsupported P1 linear solver.")
        if type(workers) is not int or not 1 <= workers <= 64:
            raise ValueError("workers must be between 1 and 64.")
        if preconditioner not in ("none", "auto") and (linear_solver not in ("auto", "cg") or preconditioner not in ("jacobi", "incomplete_cholesky", "amg")):
            raise ValueError("This preconditioner requires assembled CG.")
        if initial is not None and linear_solver not in ("auto", "cg", "matrix_free"):
            raise ValueError("P1 warm starts require an iterative solver.")
        self.initial = initial
        self.linear_solver = "cg" if linear_solver == "auto" else linear_solver
        self.preconditioner = preconditioner
        self.workers = workers
        self.boundaries: dict[MomentRT.boundary.Face, MomentRT.boundary.RobinBoundary | MomentRT.boundary.ReflectingBoundary] = dict(boundaries)

        self.retain_adjoint = retain_adjoint

    def _prepare(
        self,
        *,
        medium: MomentRT.medium.StructuredMedium,
        source: MomentRT.source.UniformSurfaceSource,
        mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh,
    ) -> _PreparedDiffusion:
        """Prepare frozen finite-element geometry and source sampling.

        Parameters
        ----------
        medium : StructuredMedium
            Finite sample with a background and no internal refractive-index jumps.
        source : UniformSurfaceSource or SurfaceSource
            Incoming diffuse illumination on a Robin face; optical power is
            already coupled into the sample.
        mesh : CartesianMesh or TetrahedralMesh
            Nodal coordinates for sampling or finite-element discretization.

        Returns
        -------
        _PreparedDiffusion
            Frozen geometry and source footprint prepared for this solve or sweep.
        """

        return _PreparedDiffusion(
            medium=medium,
            source=source,
            mesh=mesh,
            boundaries=self.boundaries,
            retain_adjoint=self.retain_adjoint,
            options=self,
        )

    def solve(
        self,
        *,
        medium: MomentRT.medium.StructuredMedium,
        source: MomentRT.source.UniformSurfaceSource,
        mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh,
    ) -> MomentRT.results.SimulationResult:
        """
        Solve the transport equation for the supplied physical configuration.

        Parameters
        ----------
        medium : StructuredMedium
            Finite sample with a background and no internal refractive-index jumps.
        source : UniformSurfaceSource or SurfaceSource
            Incoming diffuse illumination on a Robin face; optical power is
            already coupled into the sample.
        mesh : CartesianMesh or TetrahedralMesh
            Nodal coordinates for sampling or finite-element discretization.

        Returns
        -------
        SimulationResult
            Finite-element fluence, element flux, boundary fields, and power balance.

        Raises
        ------
        TypeError
            If the medium or source is incompatible with the finite model.
        ValueError
            If the mesh does not span the sample, interfaces have refractive-index
            jumps, or a source does not fit on an illuminated Robin face.
        SourceResolutionError
            If no boundary quadrature point resolves the illumination footprint.
        """

        problem = self._prepare(medium=medium, source=source, mesh=mesh)

        return problem.solve(medium=medium, source=source, mesh=mesh)


class _PreparedDiffusion:
    """One frozen instrument geometry with wavelength-dependent bulk operators."""

    source_geometric_area: float
    source_sampled_area: float
    unit_irradiance: NDArray[np.float64]
    unit_load: NDArray[np.float64]

    def __init__(
        self,
        *,
        medium: MomentRT.medium.StructuredMedium,
        source: MomentRT.source.UniformSurfaceSource,
        mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh,
        boundaries: Mapping[
            MomentRT.boundary.Face,
            MomentRT.boundary.RobinBoundary | MomentRT.boundary.ReflectingBoundary,
        ],
        retain_adjoint: bool = False,
        options: P1 | None = None,
    ) -> None:
        """Initialize the _PreparedDiffusion configuration.

        Parameters
        ----------
        medium : StructuredMedium
            Finite sample with a background and no internal refractive-index jumps.
        source : UniformSurfaceSource or SurfaceSource
            Incoming diffuse illumination on a Robin face; optical power is
            already coupled into the sample.
        mesh : CartesianMesh or TetrahedralMesh
            Nodal coordinates for sampling or finite-element discretization.
        boundaries : mapping of str to RobinBoundary or ReflectingBoundary
            Conditions for exactly all six sample faces. Reflecting faces cannot
            carry illumination.
        options : P1, optional
            Scalar solver settings for the prepared problem.
        retain_adjoint : bool, optional
            Keep the prepared solver and FEM data for detector sensitivities.
            Default is False. Each retained wavelength needs its own factors.
        """

        if not isinstance(medium, MomentRT.medium.StructuredMedium):
            raise TypeError("Diffusion requires a finite StructuredMedium.")

        if not isinstance(source, MomentRT.source.UniformSurfaceSource):
            raise TypeError("Diffusion requires SurfaceSource or UniformSurfaceSource.")

        if medium.background is None:
            raise ValueError("Configure the sample background before solving.")

        if isinstance(mesh, MomentRT.mesh.TetrahedralMesh):
            mesh._validate_sample(sample=medium)

        TypedUnit.validate_quantity(
            registry=MomentRT.units.ureg,
            value=source.optical_power,
            unit="W",
            name="optical_power",
            shape=(),
            positive=True,
        )

        self.retain_adjoint = retain_adjoint

        self.medium = copy.deepcopy(medium)

        self.source = copy.deepcopy(source)

        self.boundaries = copy.deepcopy(boundaries)

        self.mesh = mesh.copy()

        lower = self.medium.origin.to("m").magnitude

        upper = (self.medium.origin + self.medium.size).to("m").magnitude

        mesh_lower, mesh_upper = self.mesh.bounds.to("m").magnitude

        if not np.allclose(mesh_lower, lower, rtol=1e-12, atol=1e-15) or not np.allclose(mesh_upper, upper, rtol=1e-12, atol=1e-15):
            raise ValueError("The mesh must span exactly the finite sample; use a mesh from_sample().")

        self.geometry = MomentRT.fem.FiniteElementGeometry(mesh=self.mesh)

        self.labels: NDArray[np.int64] = self.medium.material_labels(points=self.geometry.centers * MomentRT.units.ureg.meter)

        self.backend = options.backend if options else "cpu"
        self.precision = options.precision if options else "float64"
        self.active_backend = "cpu"
        self.method = options.linear_solver if options else "lu"
        self.preconditioner = options.preconditioner if options else "auto"
        self.workers = options.workers if options else 1
        self.previous: NDArray[np.float64] | None = None
        if options is not None and options.initial is not None:
            field = options.initial
            previous_space = MomentRT.fem.FiniteElementGeometry(mesh=field.mesh).space
            transfer = OptiFEM.FieldTransfer(source=previous_space, target=self.geometry.space)
            self.previous = transfer.apply(values=field.values.to("W/m**2").magnitude.ravel())
        self.direct: OptiFEM.LinearSolver | None = None
        self.plan = None
        if options is None:
            self.region_matrices: dict[int, tuple[OptiFEM.SparseMatrix, OptiFEM.SparseMatrix]] = self.geometry.region_matrices(labels=self.labels)
            self.boundary_matrix: OptiFEM.SparseMatrix = self.geometry.boundary_operator(
                coefficients={face: condition.leakage_coefficient for face, condition in self.boundaries.items()},
            )

        else:
            self.leakage_weights = np.zeros(len(self.geometry.space.boundary_facets))
            for face, indices in self.geometry._boundary_indices.items():
                self.leakage_weights[indices] = self.boundaries[face].leakage_coefficient
            if self.method != "matrix_free":
                self.plan = self.geometry.space.assembly_plan(workers=self.workers)

        node_count = len(self.geometry.points)
        self.nodal_leakage = {}

        for face, triangles in self.geometry.faces.items():
            _, _, weights = self.geometry.quadrature[face]

            areas = weights.sum(axis=1)

            beta = self.boundaries[face].leakage_coefficient

            leakage = np.zeros(node_count)

            np.add.at(leakage, triangles.ravel(), np.repeat(beta * areas / 3, 3))

            self.nodal_leakage[face] = leakage

        self.solve_count = 0
        self._sample_source()

    def _sample_source(self) -> None:
        """Validate one illumination and assemble its unit-power load."""
        lower = self.medium.origin.to("m").magnitude
        upper = (self.medium.origin + self.medium.size).to("m").magnitude
        node_count = len(self.geometry.points)
        condition = self.boundaries[self.source.face]

        if not isinstance(condition, MomentRT.boundary.RobinBoundary):
            raise ValueError(f"The illuminated face {self.source.face!r} requires a RobinBoundary.")

        axis = "xyz".index(self.source.face[0])

        in_plane = [index for index in range(3) if index != axis]

        if isinstance(self.source, MomentRT.source.SurfaceSourceGroup):
            for source in self.source.sources:
                position = source.position.to("m").magnitude

                face_coordinate = lower[axis] if source.face.endswith("min") else upper[axis]

                if not np.isclose(position[axis], face_coordinate, rtol=1e-12, atol=1e-15):
                    raise ValueError("Source position must lie on its configured face.")

                MomentRT._face_geometry.validate_face_disk(
                    sample=self.medium,
                    face=source.face,
                    position=source.position,
                    radius=source.radius,
                )

            self.source_geometric_area = sum(np.pi * source.radius.to("m").magnitude ** 2 for source in self.source.sources)
        elif isinstance(self.source, MomentRT.source.SurfaceSource):
            position = self.source.position.to("m").magnitude

            face_coordinate = lower[axis] if self.source.face.endswith("min") else upper[axis]

            if not np.isclose(position[axis], face_coordinate, rtol=1e-12, atol=1e-15):
                raise ValueError("Source position must lie on its configured face.")

            radius = self.source.radius.to("m").magnitude

            if np.any(position[in_plane] - radius < lower[in_plane]) or np.any(position[in_plane] + radius > upper[in_plane]):
                raise ValueError(
                    MomentRT._face_geometry.disk_bounds_message(
                        face=self.source.face,
                        position=self.source.position,
                        radius=self.source.radius,
                        lower=self.medium.origin,
                        upper=self.medium.origin + self.medium.size,
                        label="illumination disk",
                    )
                )

            self.source_geometric_area = np.pi * radius**2
        else:
            self.source_geometric_area = float(np.prod((upper - lower)[in_plane]))

        _, barycentric, weights = self.geometry.quadrature[self.source.face]

        # Keep distinct launch cones separate when disks share a face. Their
        # scalar irradiances still add for P1 and for the boundary power balance.
        members = self.source.sources if isinstance(self.source, MomentRT.source.SurfaceSourceGroup) else (self.source,)
        total_power = self.source.optical_power.to("W").magnitude
        self.source_sampled_area = 0.0
        indices = self.geometry.faces[self.source.face].ravel()
        self.launches: list[tuple[Cone | None, np.ndarray, np.ndarray]] = []
        for member in members:
            irradiance, area = self.geometry.source_irradiance(source=member)
            self.source_sampled_area += area
            irradiance /= total_power
            local = np.einsum("tq,qa->ta", weights * irradiance, barycentric)
            load = np.asarray(np.bincount(indices, weights=local.ravel(), minlength=node_count) * condition.source_factor, dtype=np.float64)
            self.launches.append((getattr(member, "_launch", None), irradiance, load))

        self.unit_irradiance = reduce(np.add, (entry[1] for entry in self.launches))
        self.unit_load = reduce(np.add, (entry[2] for entry in self.launches))

    def solve(
        self,
        *,
        medium: MomentRT.medium.StructuredMedium,
        source: MomentRT.source.UniformSurfaceSource,
        mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh,
    ) -> MomentRT.results.SimulationResult:
        """Solve the transport equation for the supplied physical configuration.

        Parameters
        ----------
        medium : StructuredMedium
            Finite sample with a background and no internal refractive-index jumps.
        source : UniformSurfaceSource or SurfaceSource
            Incoming diffuse illumination on a Robin face; optical power is
            already coupled into the sample.
        mesh : CartesianMesh or TetrahedralMesh
            Nodal coordinates for sampling or finite-element discretization.

        Returns
        -------
        SimulationResult
            Finite-element fluence, element flux, boundary fields, and power balance.
        """

        TypedUnit.validate_quantity(
            registry=MomentRT.units.ureg,
            value=source.optical_power,
            unit="W",
            name="optical_power",
            shape=(),
            positive=True,
        )

        start = perf_counter()
        matrix, absorption_by_region, diffusion_by_region = self._assemble(wavelength=source.wavelength)
        assembled = perf_counter()
        power = source.optical_power.to("W").magnitude

        load = self.unit_load * power

        solver = self._solver(matrix=matrix)
        prepared = perf_counter()
        if isinstance(solver, OptiFEM.LinearSolver) and self.method in ("cg", "matrix_free"):
            values = solver.solve(rhs=load, initial=self.previous)
            self.previous = values.copy()
        else:
            values = solver.solve(rhs=load)
        factors = solver if self.retain_adjoint else None

        solved = perf_counter()
        result = self._result(source=source, values=values, load=load, matrix=matrix, factors=factors, absorption_by_region=absorption_by_region, diffusion_by_region=diffusion_by_region)
        result.diagnostics.update(assembly_seconds=assembled - start, setup_seconds=prepared - assembled, linear_solve_seconds=solved - prepared)
        if isinstance(solver, OptiFEM.LinearSolver) and solver.iterations:
            result.diagnostics["iterations"] = solver.iterations[0]
        if isinstance(matrix, OptiFEM.SparseMatrix) and hasattr(matrix, "storage_bytes"):
            result.diagnostics["matrix_bytes"] = matrix.storage_bytes
        return result

    def _solver(self, *, matrix: OptiFEM.SparseMatrix | OptiFEM.ElementOperator) -> OptiFEM.SparseLU | OptiFEM.LinearSolver:
        """Keep retained adjoints independent of subsequent wavelength updates."""
        if isinstance(matrix, OptiFEM.ElementOperator):
            return OptiFEM.LinearSolver(matrix=matrix, method="cg", preconditioner="none", rtol=1e-12)
        if self.direct is not None:
            self.direct.refactor(matrix=matrix)
            return self.direct
        if hasattr(OptiFEM, "available_backends"):
            solver = matrix.factorize(method=self.method, preconditioner=self.preconditioner, rtol=1e-12, backend=self.backend, precision=self.precision, workers=self.workers)
            self.active_backend = getattr(solver, "backend", "cpu")
        elif self.backend in ("cpu", "auto") and self.precision == "float64":
            solver = matrix.factorize(method=self.method, preconditioner=self.preconditioner, rtol=1e-12)
        else:
            raise RuntimeError("Install an OptiFEM build with computing backend support.")
        if self.method == "ldlt" and not self.retain_adjoint and isinstance(solver, OptiFEM.LinearSolver):
            self.direct = solver
        return solver

    def _assemble(self, *, wavelength: Quantity) -> tuple[OptiFEM.SparseMatrix | OptiFEM.ElementOperator, NDArray[np.float64], NDArray[np.float64]]:
        """Build the source-independent operator once per wavelength."""
        materials = _finite_materials_at(medium=self.medium, wavelength=wavelength)

        absorption_by_region = np.array([material.absorption.to("1/m").magnitude for material in materials])

        scattering_by_region = np.array([material.reduced_scattering.to("1/m").magnitude for material in materials])

        diffusion_by_region = 1 / (3 * (absorption_by_region + scattering_by_region))

        if self.method == "matrix_free":
            operator = self.geometry.space.matrix_free(diffusion=diffusion_by_region[self.labels], reaction=absorption_by_region[self.labels], boundary=self.leakage_weights, workers=self.workers)
            return operator, absorption_by_region, diffusion_by_region
        if self.plan is not None:
            matrix = self.plan.assemble(diffusion=diffusion_by_region[self.labels], reaction=absorption_by_region[self.labels], boundary=self.leakage_weights)
            return matrix, absorption_by_region, diffusion_by_region
        matrix = self.boundary_matrix

        for label, (stiffness, mass) in self.region_matrices.items():
            matrix = matrix + stiffness * diffusion_by_region[label] + mass * absorption_by_region[label]

        return matrix, absorption_by_region, diffusion_by_region

    def solve_sources(self, *, sources: Mapping[str, MomentRT.source.UniformSurfaceSource], batch_size: int) -> Iterator[tuple[str, MomentRT.results.SimulationResult]]:
        """Reuse one prepared solver across named, independently illuminated right-hand sides."""
        matrix, absorption, diffusion = self._assemble(wavelength=self.source.wavelength)
        factors = self._solver(matrix=matrix)
        entries = list(sources.items())
        for start in range(0, len(entries), batch_size):
            batch = entries[start : start + batch_size]
            problems = []
            for offset, (_, source) in enumerate(batch):
                problem = copy.copy(self)
                if start + offset:
                    problem.source = copy.deepcopy(source)
                    problem._sample_source()
                problem.solve_count = start + offset
                problems.append(problem)
            loads = np.column_stack([problem.unit_load * problem.source.optical_power.to("W").magnitude for problem in problems])
            solutions = factors.solve(rhs=loads)
            for column, ((name, _), problem) in enumerate(zip(batch, problems)):
                yield name, problem._result(source=problem.source, values=solutions[:, column].copy(), load=loads[:, column], matrix=matrix, factors=factors if self.retain_adjoint else None, absorption_by_region=absorption, diffusion_by_region=diffusion)

    def _result(
        self,
        *,
        source: MomentRT.source.UniformSurfaceSource,
        values: NDArray[np.float64],
        load: NDArray[np.float64],
        matrix: OptiFEM.SparseMatrix | OptiFEM.ElementOperator,
        factors: OptiFEM.SparseLU | OptiFEM.LinearSolver | None,
        absorption_by_region: NDArray[np.float64],
        diffusion_by_region: NDArray[np.float64],
    ) -> MomentRT.results.SimulationResult:
        """Recover fields and energy accounting for one independent illumination."""
        power = source.optical_power.to("W").magnitude
        if not np.all(np.isfinite(values)):
            raise RuntimeError("The diffusion solve returned nonfinite fluence.")

        relative_residual = np.linalg.norm(matrix @ values - load) / np.linalg.norm(load)

        if relative_residual > 1e-8:
            raise RuntimeError(f"Diffusion linear residual is too large: {relative_residual:g}.")

        geometry = self.geometry

        absorption = absorption_by_region[self.labels]

        coefficient = diffusion_by_region[self.labels]

        absorbed = np.sum(absorption * geometry.volumes * values[geometry.tetrahedra].mean(axis=1))

        escaping = {face: float(weights @ values) for face, weights in self.nodal_leakage.items()}

        escaping[self.source.face] -= 2 * self.boundaries[self.source.face].leakage_coefficient * power

        boundary_fields: dict[str, MomentRT.fields.BoundaryField] = {}

        for face, triangles in geometry.faces.items():
            quadrature, barycentric, weights = geometry.quadrature[face]

            face_fluence = np.einsum("qa,ta->tq", barycentric, values[triangles])

            incoming = self.unit_irradiance * power if face == self.source.face else 0

            beta = self.boundaries[face].leakage_coefficient

            boundary_fields[face] = MomentRT.fields.BoundaryField(
                face=face,
                positions=quadrature * MomentRT.units.ureg.meter,
                area_weights=weights * MomentRT.units.ureg.meter**2,
                escaping_irradiance=beta * (face_fluence - 2 * incoming) * MomentRT.units.ureg.watt / MomentRT.units.ureg.meter**2,
                sample_origin=self.medium.origin,
                sample_size=self.medium.size,
                wavelength=source.wavelength,
            )

        flux_values = -coefficient[:, None] * np.einsum("ti,tij->tj", values[geometry.tetrahedra], geometry.gradients)

        fluence = MomentRT.fields.ScalarField(
            mesh=self.mesh.copy(),
            values=values.reshape(self.mesh.shape) * MomentRT.units.ureg.watt / MomentRT.units.ureg.meter**2,
            name="Fluence rate",
            metadata={
                "transport": "steady-state tetrahedral P1 FEM diffusion",
                "wavelength": source.wavelength.copy(),
                "coefficient_sampling": "element centroid",
                "source_face": self.source.face,
                "sample_origin": self.medium.origin.copy(),
                "sample_size": self.medium.size.copy(),
            },
        )

        flux = MomentRT.fields.VectorField(
            positions=geometry.centers * MomentRT.units.ureg.meter,
            values=flux_values * MomentRT.units.ureg.watt / MomentRT.units.ureg.meter**2,
            name="Diffusive flux",
        )

        reused = self.solve_count > 0

        self.solve_count += 1

        energy_balance, outgoing_power_by_face = MomentRT.results._energy_accounting(
            incoming_power=source.optical_power,
            absorbed_watts=absorbed,
            escaping_watts=escaping,
        )

        result = MomentRT.results.SimulationResult(
            fluence=fluence,
            flux=flux,
            energy_balance=energy_balance,
            outgoing_power_by_face=outgoing_power_by_face,
            diagnostics={
                "fem_backend": geometry.backend,
                "linear_solver": "OptiFEM",
                "method": self.method,
                "workers": self.workers,
                "backend": self.active_backend,
                "precision": self.precision,
                "preconditioner": self.preconditioner,
                "linear_relative_residual": relative_residual,
                "source_quadrature_area": self.source_sampled_area * MomentRT.units.ureg.meter**2,
                "source_geometric_area": self.source_geometric_area * MomentRT.units.ureg.meter**2,
                "tetrahedron_count": len(geometry.tetrahedra),
                "minimum_fluence": values.min() * MomentRT.units.ureg.watt / MomentRT.units.ureg.meter**2,
                "preparation_reused": reused,
            },
            boundary_fields=boundary_fields,
        )

        if factors is not None:
            result._adjoint = _P1Adjoint(
                source=copy.deepcopy(source),
                medium=self.medium,
                labels=self.labels,
                factors=factors,
                matrix=matrix,
                geometry=geometry,
                values=values,
                diffusion=coefficient,
                leakage={face: condition.leakage_coefficient for face, condition in self.boundaries.items()},
            )

        return result


@dataclass(kw_only=True)
class _P1Adjoint:
    """Retain one fixed monochromatic forward system in SI units."""

    source: MomentRT.source.UniformSurfaceSource
    medium: MomentRT.medium.StructuredMedium
    labels: NDArray[np.int64]
    factors: OptiFEM.SparseLU | OptiFEM.LinearSolver
    matrix: OptiFEM.SparseMatrix | OptiFEM.ElementOperator
    geometry: MomentRT.fem.FiniteElementGeometry
    values: NDArray[np.float64]
    diffusion: NDArray[np.float64]
    leakage: dict[MomentRT.boundary.Face, float]

    def sensitivity(
        self,
        *,
        result: MomentRT.results.SimulationResult,
        detector: MomentRT.detector.SurfaceDetector,
    ) -> MomentRT.results.DetectorSensitivity:
        """Differentiate the sampled aperture power at fixed source and boundaries."""
        return self.sensitivities(result=result, detectors={"single": detector}, batch_size=1)["single"]

    def _load(self, *, result: MomentRT.results.SimulationResult, detector: MomentRT.detector.SurfaceDetector) -> tuple[NDArray[np.float64], Quantity]:
        """Build a detector load with the forward quadrature and return baseline power."""
        selected, _, power, fraction = detector._sample_power(result=result)
        geometry = self.geometry
        face = detector.face
        _, barycentric, weights = geometry.quadrature[face]

        # The incident term in escaping irradiance is constant in both parameters.
        local = (weights * selected) @ barycentric * (self.leakage[face] * fraction)
        load = np.zeros_like(self.values)
        np.add.at(load, geometry.faces[face].ravel(), local.ravel())

        return load, power

    def sensitivities(self, *, result: MomentRT.results.SimulationResult, detectors: Mapping[str, MomentRT.detector.SurfaceDetector], batch_size: int) -> dict[str, MomentRT.results.DetectorSensitivity]:
        """Share forward gradients and solve bounded blocks of transpose loads."""
        if type(batch_size) is not int or batch_size < 1:
            raise ValueError("batch_size must be a positive integer.")
        geometry = self.geometry
        forward = self.values[geometry.tetrahedra]
        forward_gradient = np.einsum("ti,tij->tj", forward, geometry.gradients)
        entries = list(detectors.items())
        outputs = {}
        for start in range(0, len(entries), batch_size):
            batch = entries[start : start + batch_size]
            columns, powers = zip(*(self._load(result=result, detector=detector) for _, detector in batch))
            loads = np.column_stack(columns)
            # Scalar diffusion, absorption and Robin terms are symmetric.
            adjoints = self.factors.solve(rhs=loads)
            for column, (name, _) in enumerate(batch):
                outputs[name] = self._derivative(load=loads[:, column], adjoint=adjoints[:, column], power=powers[column], forward=forward, forward_gradient=forward_gradient, result=result)
        return outputs

    def _derivative(self, *, load: NDArray[np.float64], adjoint: NDArray[np.float64], power: Quantity, forward: NDArray[np.float64], forward_gradient: NDArray[np.float64], result: MomentRT.results.SimulationResult) -> MomentRT.results.DetectorSensitivity:
        """Contract an individual adjoint with the shared forward field."""
        geometry = self.geometry
        residual = np.linalg.norm(self.matrix @ adjoint - load)
        if np.any(load):
            residual /= np.linalg.norm(load)
        if not np.isfinite(residual) or residual > 1e-8:
            raise RuntimeError(f"P1 adjoint residual is too large: {residual:g}.")

        dual = adjoint[geometry.tetrahedra]
        dual_gradient = np.einsum("ti,tij->tj", dual, geometry.gradients)

        # Both coefficients change D by -3 D². Only absorption changes the
        # consistent tetrahedral mass term, V (I + 11ᵀ) / 20.
        scattering = 3 * self.diffusion**2 * geometry.volumes * np.einsum("ti,ti->t", forward_gradient, dual_gradient)
        mass = geometry.volumes * (np.einsum("ti,ti->t", forward, dual) + forward.sum(axis=1) * dual.sum(axis=1)) / 20

        units = MomentRT.units.ureg
        return MomentRT.results.DetectorSensitivity(
            collected_power=power,
            positions=geometry.centers * units.m,
            volumes=geometry.volumes * units.m**3,
            absorption=(scattering - mass) * units.W * units.m,
            reduced_scattering=scattering * units.W * units.m,
            linear_relative_residual=float(residual),
            adjoint=MomentRT.fields.ScalarField(
                mesh=result.fluence.mesh,
                values=adjoint.reshape(result.fluence.mesh.shape) * units.dimensionless,
                name="Detector importance",
                metadata=result.fluence.metadata,
            ),
        )


class _PreparedMoments(_PreparedDiffusion):
    """Reuse a higher-order factorization only within a fixed-wavelength batch."""

    _batch: bool = False
    _system: tuple[OptiFEM.SparseMatrix, OptiFEM.SparseLU | OptiFEM.LinearSolver] | None = None

    def solve_sources(self, *, sources: Mapping[str, MomentRT.source.UniformSurfaceSource], batch_size: int) -> Iterator[tuple[str, MomentRT.results.SimulationResult]]:
        """Stream one load at a time to bound memory for block angular systems."""
        problem = copy.copy(self)
        problem._batch = True
        for index, (name, source) in enumerate(sources.items()):
            if index:
                problem.source = source
                problem._sample_source()
            yield name, problem.solve(medium=problem.medium, source=source, mesh=problem.mesh)
