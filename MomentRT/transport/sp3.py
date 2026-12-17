"""Steady-state SP3 transport with matched-index Marshak boundaries."""

from __future__ import annotations
from collections.abc import Mapping
import numpy as np
import TypedUnit
import OptiFEM
import MomentRT
from MomentRT._fiber import AngularTrace
from MomentRT.transport.p1 import _PreparedMoments


class SP3:
    """
    Solve two coupled simplified P3 moments using tetrahedral elements.

    Parameters
    ----------
    boundaries : mapping of str to RobinBoundary or ReflectingBoundary
        Conditions on all six faces. Robin boundaries must have zero effective
        reflectance, corresponding to a matched-index vacuum boundary.

    Notes
    -----
    Each material supplies its phase function. Henyey–Greenstein materials
    require anisotropy; isotropic, Rayleigh, and tabulated functions provide
    their own first three normalized Legendre moments.
    Radiance is uniform within each incoming cone. Fluence is the
    zeroth moment, not the first composite unknown. The implementation assumes
    continuous composite moments across internal interfaces and rejects index
    jumps. SP3 is an approximation, and agreement with SP3 slab references does
    not establish accuracy against radiative transfer for a particular sensor.
    """

    model_notes: tuple[str, ...] = (
        "SP3 is a steady-state simplified P3 angular-moment approximation; it uses each material's normalized phase-function moments through degree 3.",
        "SP3 projects angular launch profiles onto Marshak moments, requires zero-reflectance Robin conditions on illuminated faces, permits reflecting unilluminated faces, and requires equal internal refractive indices.",
        "SP3 agreement with a slab reference verifies this implementation for that case, not accuracy for arbitrary geometries or sensors.",
        "Fiber collection uses an axisymmetric even-parity trace.",
    )

    def __init__(
        self,
        *,
        boundaries: Mapping[
            MomentRT.boundary.Face,
            MomentRT.boundary.RobinBoundary | MomentRT.boundary.ReflectingBoundary,
        ],
    ) -> None:
        """
        Configure the six sample boundary conditions.

        Parameters
        ----------
        boundaries : mapping of str to RobinBoundary or ReflectingBoundary
            Six face conditions; Robin reflectance must be zero.
        """
        validated = MomentRT.transport.diffusion.Diffusion(boundaries=boundaries)

        unsupported = [face for face, boundary in validated.boundaries.items() if isinstance(boundary, MomentRT.boundary.RobinBoundary) and boundary.effective_reflectance != 0]

        if unsupported:
            raise ValueError(f"SP3 supports only zero-reflectance Robin boundaries. Unsupported faces: {', '.join(unsupported)}.")

        self.boundaries: dict[MomentRT.boundary.Face, MomentRT.boundary.RobinBoundary | MomentRT.boundary.ReflectingBoundary] = validated.boundaries

    def _prepare(
        self,
        *,
        medium: MomentRT.medium.StructuredMedium,
        source: MomentRT.source.UniformSurfaceSource,
        mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh,
    ) -> _PreparedSP3:
        validated = SP3(boundaries=self.boundaries)

        return _PreparedSP3(
            medium=medium,
            source=source,
            mesh=mesh,
            boundaries=validated.boundaries,
        )

    def solve(
        self,
        *,
        medium: MomentRT.medium.StructuredMedium,
        source: MomentRT.source.UniformSurfaceSource,
        mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh,
    ) -> MomentRT.results.SimulationResult:
        """
        Solve the finite sample for one source wavelength.

        Parameters
        ----------
        medium : StructuredMedium
            Finite sample with a background and equal internal indices.
        source : UniformSurfaceSource or SurfaceSource
            Incoming diffuse power, uniformly distributed over the inward
            hemisphere at each point of the illuminated footprint.
        mesh : CartesianMesh or TetrahedralMesh
            Nodes spanning the finite sample.

        Returns
        -------
        SimulationResult
            Zeroth-moment fluence, first-moment flux, boundary fields, energy
            balance, and composite fields in ``moments``.
        """
        prepared = self._prepare(medium=medium, source=source, mesh=mesh)

        return prepared.solve(medium=medium, source=source, mesh=mesh)


class _PreparedSP3(_PreparedMoments):
    """Reuse the finite geometry and source quadrature during a sweep."""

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
    ) -> None:
        super().__init__(medium=medium, source=source, mesh=mesh, boundaries=boundaries)

    def solve(
        self,
        *,
        medium: MomentRT.medium.StructuredMedium,
        source: MomentRT.source.UniformSurfaceSource,
        mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh,
    ) -> MomentRT.results.SimulationResult:
        TypedUnit.validate_quantity(
            registry=MomentRT.units.ureg,
            value=source.optical_power,
            unit="W",
            name="optical_power",
            shape=(),
            positive=True,
        )

        materials = MomentRT.transport.diffusion._finite_materials_at(medium=self.medium, wavelength=source.wavelength)

        names = ["background", *(shape.name for shape in self.medium.structures)]

        missing = [name for name, material in zip(names, materials) if material.anisotropy is None and isinstance(material.phase_function, MomentRT.phase_function.HenyeyGreenstein)]

        if missing:
            raise ValueError("SP3 requires anisotropy on every material using Henyey–Greenstein; missing for: " + ", ".join(missing))

        phase_moments = np.array([material._phase_moments() for material in materials])

        anisotropy = phase_moments[:, 1]

        factors = np.array([material._transport_factors() for material in materials])

        mu_a = np.array([material.absorption.to("1/m").magnitude for material in materials])

        mu_s1 = np.array([material.reduced_scattering.to("1/m").magnitude for material in materials])

        mu_1 = mu_a + mu_s1

        mu_2 = mu_a + mu_s1 * factors[:, 2]

        mu_3 = mu_a + mu_s1 * factors[:, 3]

        if self._system is None:
            first = self.boundary_matrix

            second = self.boundary_matrix * (7 / 12)

            coupling = self.boundary_matrix * (-1 / 4)

            for label, (stiffness, mass) in self.region_matrices.items():
                first += stiffness * (1 / (3 * mu_1[label])) + mu_a[label] * mass

                second += stiffness * (1 / (7 * mu_3[label])) + (4 * mu_a[label] + 5 * mu_2[label]) / 9 * mass

                coupling += (-2 / 3) * mu_a[label] * mass

            matrix = OptiFEM.SparseMatrix.from_blocks(blocks=[[first, coupling], [coupling, second]])
            if self._batch:
                self._system = (matrix, matrix.factorize())
        else:
            matrix, _ = self._system

        power = source.optical_power.to("W").magnitude

        drive = self.unit_load * power

        # The second Marshak drive averages (5 mu² - 3)/2 with the
        # incident-current measure. Uniform radiance makes mu² uniform.
        second_drive = np.zeros_like(drive)
        for cone, _, component in self.launches:
            mean_square = 0.5 if cone is None else np.average(cone.cosine**2, weights=cone.weights)
            second_drive += (5 * mean_square - 3) / 2 * component
        load = np.concatenate((drive, power * second_drive))

        solution = matrix.solve(rhs=load) if self._system is None else self._system[1].solve(rhs=load)

        if not np.all(np.isfinite(solution)):
            raise RuntimeError("The SP3 solve returned nonfinite moments.")

        relative_residual = np.linalg.norm(matrix @ solution - load) / np.linalg.norm(load)

        if relative_residual > 1e-8:
            raise RuntimeError(f"SP3 linear residual is too large: {relative_residual:g}.")

        u, v = np.split(solution, 2)

        scalar = u - 2 * v / 3

        geometry = self.geometry

        unit = MomentRT.units.ureg.watt / MomentRT.units.ureg.meter**2

        metadata = {
            "transport": "steady-state tetrahedral SP3 FEM",
            "wavelength": source.wavelength.copy(),
            "anisotropy_by_region": tuple(anisotropy),
            "coefficient_sampling": "element centroid",
            "source_face": self.source.face,
            "sample_origin": self.medium.origin.copy(),
            "sample_size": self.medium.size.copy(),
        }

        result_mesh = self.mesh.copy()

        def field(*, values: np.ndarray, name: str) -> MomentRT.fields.ScalarField:
            return MomentRT.fields.ScalarField(
                mesh=result_mesh,
                values=values.reshape(self.mesh.shape) * unit,
                name=name,
                metadata=metadata,
            )

        absorbed = np.sum(mu_a[self.labels] * geometry.volumes * scalar[geometry.tetrahedra].mean(axis=1))

        boundary_fields: dict[str, MomentRT.fields.BoundaryField] = {}

        escaping = {}

        for face, triangles in geometry.faces.items():
            quadrature, barycentric, weights = geometry.quadrature[face]

            if isinstance(self.boundaries[face], MomentRT.boundary.ReflectingBoundary):
                outgoing = np.zeros(weights.shape)
            else:
                u_face = np.einsum("qa,ta->tq", barycentric, u[triangles])

                v_face = np.einsum("qa,ta->tq", barycentric, v[triangles])

                incoming = self.unit_irradiance * power if face == self.source.face else 0

                outgoing = u_face / 2 - v_face / 8 - incoming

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
                # SP3 variables satisfy phi0 = u - 2v/3 and phi2 = v/3.
                coefficients = np.stack((u_face - 2 * v_face / 3, np.sqrt(5) * v_face / 3)) / np.sqrt(4 * np.pi)
                boundary_fields[face]._angular = AngularTrace(coefficients, [(0, 0), (2, 0)], True, incident)

        flux_values = -np.einsum("ti,tij->tj", u[geometry.tetrahedra], geometry.gradients) / (3 * mu_1[self.labels, None])

        reused = self.solve_count > 0

        self.solve_count += 1

        energy_balance, outgoing_power_by_face = MomentRT.results._energy_accounting(
            incoming_power=source.optical_power,
            absorbed_watts=absorbed,
            escaping_watts=escaping,
        )

        return MomentRT.results.SimulationResult(
            fluence=field(values=scalar, name="Fluence rate"),
            flux=MomentRT.fields.VectorField(
                positions=geometry.centers * MomentRT.units.ureg.meter,
                values=flux_values * unit,
                name="SP3 flux",
            ),
            moments={
                "composite_1": field(values=u, name="SP3 composite moment 1"),
                "composite_2": field(values=v, name="SP3 composite moment 2"),
            },
            energy_balance=energy_balance,
            outgoing_power_by_face=outgoing_power_by_face,
            diagnostics={
                "fem_backend": geometry.backend,
                "linear_solver": "OptiFEM",
                "linear_relative_residual": relative_residual,
                "source_quadrature_area": self.source_sampled_area * MomentRT.units.ureg.meter**2,
                "source_geometric_area": self.source_geometric_area * MomentRT.units.ureg.meter**2,
                "tetrahedron_count": len(geometry.tetrahedra),
                "minimum_fluence": scalar.min() * unit,
                "preparation_reused": reused,
                "anisotropy_by_region": tuple(anisotropy),
            },
            boundary_fields=boundary_fields,
        )
