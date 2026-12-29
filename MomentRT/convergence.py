"""Detector mesh-refinement workflow implementation."""

from __future__ import annotations
import copy
import logging
import time
from collections.abc import Iterable
from typing import cast
import numpy as np
import TypedUnit
from pint import Quantity
import MomentRT

_LOGGER = logging.getLogger(__name__)


class MeshConvergence:
    """
    Configure a detector-power mesh-refinement study at one wavelength.

    Parameters
    ----------
    simulation : Simulation
        Finite simulation with a surface source and named detectors. Its source
        wavelength is used for every mesh.
    mesh_shapes : iterable of tuple of int or None, optional
        Cartesian node shapes, ordered from coarse to fine. Supply exactly one
        of this and ``mesh_resolutions``. Default is None.
    mesh_resolutions : iterable of pint.Quantity or None, optional
        Strictly decreasing tetrahedral target sizes with length units.
        Default is None.
    contact_resolution : pint.Quantity or None, optional
        Tetrahedral target size near source and detector disks. Supply with
        ``contact_distance``. Default is None.
    contact_distance : pint.Quantity or None, optional
        Distance from each contact defining local refinement. Default is None.
    power_rtol : float, optional
        Relative detector-power tolerance. Default is 0.01.
    area_rtol : float, optional
        Relative footprint-area tolerance. Default is 0.02.
    power_atol : pint.Quantity or None, optional
        Absolute detector-power tolerance, with power units. None uses zero.
        Default is None.
    required_consecutive : int, optional
        Number of passing refinements required at the fine end. Default is 2.
    progress : bool, optional
        Print a live table as mesh levels finish. Default is True.

    Notes
    -----
    A passing mesh study does not establish the accuracy of the transport model.
    The simulation is sampled at run time and is not mutated by the study.
    Set the ``MomentRT.convergence`` logger to INFO for progress and values.
    """

    def __init__(
        self,
        *,
        simulation: MomentRT.simulation.Simulation,
        mesh_shapes: Iterable[tuple[int, int, int]] | None = None,
        mesh_resolutions: Iterable[Quantity] | None = None,
        contact_resolution: Quantity | None = None,
        contact_distance: Quantity | None = None,
        power_rtol: float = 0.01,
        area_rtol: float = 0.02,
        power_atol: Quantity | None = None,
        required_consecutive: int = 2,
        progress: bool = True,
    ) -> None:
        """
        Store the simulation and the explicit coarse-to-fine study settings.

        Parameters
        ----------
        simulation : Simulation
            Finite detector simulation sampled when the study runs.
        mesh_shapes : iterable of tuple of int or None, optional
            Cartesian node shapes. Supply this or ``mesh_resolutions``.
            Default is None.
        mesh_resolutions : iterable of pint.Quantity or None, optional
            Tetrahedral target sizes with length units. Default is None.
        contact_resolution : pint.Quantity or None, optional
            Tetrahedral target size near contacts. Default is None.
        contact_distance : pint.Quantity or None, optional
            Radius of contact refinement zones. Default is None.
        power_rtol : float, optional
            Relative detector-power tolerance. Default is 0.01.
        area_rtol : float, optional
            Relative footprint-area tolerance. Default is 0.02.
        power_atol : pint.Quantity or None, optional
            Absolute power tolerance, with power units. Default is None.
        required_consecutive : int, optional
            Number of passing refinements required at the fine end. Default is 2.
        progress : bool, optional
            Print a live table as mesh levels finish. Default is True.
        """
        self.simulation = simulation
        self.mesh_shapes = None if mesh_shapes is None else tuple(mesh_shapes)
        self.mesh_resolutions = None if mesh_resolutions is None else tuple(mesh_resolutions)
        self.contact_resolution = contact_resolution
        self.contact_distance = contact_distance
        self.power_rtol = power_rtol
        self.area_rtol = area_rtol
        self.power_atol = power_atol
        self.required_consecutive = required_consecutive
        if not isinstance(progress, bool):
            raise TypeError("progress must be a bool.")
        self.progress = progress

    def run(self) -> MomentRT.results.DetectorConvergenceResult:
        """
        Run the mesh study with the current simulation configuration.

        Returns
        -------
        DetectorConvergenceResult
            Per-mesh detector powers, footprint diagnostics, and convergence
            assessment. Unresolved levels and negative outputs are retained.
        """
        return MomentRT.convergence._DetectorConvergenceStudy(
            simulation=self.simulation,
        ).run(
            mesh_shapes=self.mesh_shapes,
            mesh_resolutions=self.mesh_resolutions,
            contact_resolution=self.contact_resolution,
            contact_distance=self.contact_distance,
            power_rtol=self.power_rtol,
            area_rtol=self.area_rtol,
            power_atol=self.power_atol,
            required_consecutive=self.required_consecutive,
            progress=self.progress,
        )


class _SpectralConvergenceStudy:
    """Refine wavelength quadrature for a fixed broadband simulation."""

    def __init__(self, *, simulation: MomentRT.simulation.Simulation) -> None:
        self.simulation = simulation

    def run(
        self,
        *,
        wavelength_grids: Iterable[Quantity],
        include_table_knots: bool,
        power_rtol: float,
        photocurrent_rtol: float,
        power_atol: Quantity | None,
        photocurrent_atol: Quantity | None,
        required_consecutive: int,
    ) -> MomentRT.results.SpectralConvergenceResult:
        """Run nested quadrature grids without changing geometry or source data."""
        if self.simulation.source.spectrum is None:
            raise ValueError("Spectral convergence requires a source spectrum.")
        if not self.simulation.detectors:
            raise ValueError("Configure at least one detector for spectral convergence.")
        for name, value in (
            ("power_rtol", power_rtol),
            ("photocurrent_rtol", photocurrent_rtol),
        ):
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)) or not np.isfinite(value) or value < 0:
                raise ValueError(f"{name} must be a finite nonnegative plain number.")
        if isinstance(required_consecutive, (bool, np.bool_)) or not isinstance(required_consecutive, (int, np.integer)) or required_consecutive < 1:
            raise ValueError("required_consecutive must be a positive integer.")
        if not isinstance(include_table_knots, bool):
            raise TypeError("include_table_knots must be a bool.")
        power_atol = 0 * MomentRT.units.ureg.watt if power_atol is None else power_atol
        photocurrent_atol = 0 * MomentRT.units.ureg.ampere if photocurrent_atol is None else photocurrent_atol
        for name, absolute_tolerance, unit in (
            ("power_atol", power_atol, "W"),
            ("photocurrent_atol", photocurrent_atol, "A"),
        ):
            TypedUnit.validate_quantity(
                registry=MomentRT.units.ureg,
                value=absolute_tolerance,
                unit=unit,
                name=name,
                shape=(),
                nonnegative=True,
            )

        configuration = copy.copy(self.simulation)
        configuration.medium = copy.deepcopy(self.simulation.medium)
        configuration.source = copy.deepcopy(self.simulation.source)
        configuration.detectors = copy.deepcopy(self.simulation.detectors)
        configuration.solver = copy.deepcopy(self.simulation.solver)
        configuration.mesh = self.simulation.mesh.copy()
        spectrum = configuration.source.spectrum
        assert spectrum is not None
        knots = [spectrum.wavelengths]
        if include_table_knots:
            medium = configuration.medium
            materials: list[MomentRT.material.Material | MomentRT.material.SpectralMaterial | None] = (
                [medium.material]
                if isinstance(medium, MomentRT.medium.HomogeneousMedium)
                else [
                    medium.background,
                    *(shape.material for shape in medium.structures),
                ]
            )
            knots.extend(material.wavelengths for material in materials if isinstance(material, MomentRT.material.SpectralMaterial))
            knots.extend(detector.responsivity.wavelengths for detector in configuration.detectors.values() if detector.responsivity is not None)
        grid_unit = spectrum.wavelengths.units
        lower, upper = spectrum.wavelengths.magnitude[[0, -1]]
        tolerance = 8 * np.finfo(float).eps * max(abs(lower), abs(upper))
        fixed_knots = np.concatenate([grid.to(grid_unit).magnitude for grid in knots])
        fixed_knots = fixed_knots[(fixed_knots >= lower) & (fixed_knots <= upper)]
        grids: list[Quantity] = []
        for requested in wavelength_grids:
            TypedUnit.validate_quantity(
                registry=MomentRT.units.ureg,
                value=requested,
                unit="m",
                name="wavelength grid",
                positive=True,
            )
            if requested.ndim != 1 or len(requested) < 2:
                raise ValueError("Each wavelength grid must contain at least two samples.")
            values = requested.to(grid_unit).magnitude
            if np.any(np.diff(values) <= 0):
                raise ValueError("Each wavelength grid must be strictly increasing.")
            if abs(values[0] - lower) > tolerance or abs(values[-1] - upper) > tolerance:
                raise ValueError("Every grid must span the original source interval.")
            values = np.sort(np.concatenate((values, fixed_knots)))
            values = values[np.concatenate(([True], np.diff(values) > tolerance))]
            values[[0, -1]] = [lower, upper]
            if grids:
                previous = grids[-1].magnitude
                if len(values) <= len(previous) or not np.all(np.any(np.abs(previous[:, None] - values[None, :]) <= tolerance, axis=1)):
                    raise ValueError("Grids must be nested and add wavelengths after table knots are included.")
            grids.append(values * grid_unit)
        if len(grids) < 2:
            raise ValueError("Supply at least two coarse-to-fine wavelength grids.")

        results: list[MomentRT.results.BroadbandSimulationResult | None] = []
        level_errors = []
        for grid in grids:
            candidate = copy.copy(configuration)
            candidate.source = copy.copy(configuration.source)
            candidate.source.spectrum = spectrum.resample(wavelengths=grid)
            errors = {}
            try:
                result = candidate.run()
                assert isinstance(result, MomentRT.results.BroadbandSimulationResult)
                for name, measurement in result.detectors.items():
                    if measurement.collected_power.magnitude < 0 or (measurement.photocurrent is not None and measurement.photocurrent.magnitude < 0):
                        errors[f"detector:{name}"] = "Negative integrated detector output."
                for reference in result.reference_results.results:
                    minimum = reference.minimum_fluence
                    if minimum is not None and minimum.magnitude < 0:
                        errors["fluence"] = "Negative nodal fluence in a reference solve."
                    for name, reference_measurement in reference.detectors.items():
                        if reference_measurement.minimum_escaping_irradiance.magnitude < 0:
                            errors[f"detector:{name}"] = "Negative escaping irradiance in the aperture."
                results.append(result)
            except (ValueError, TypeError, RuntimeError) as error:
                results.append(None)
                errors["simulation"] = str(error)
            level_errors.append(errors)
        return MomentRT.results.SpectralConvergenceResult(
            wavelength_grids=grids,
            results=results,
            detectors=configuration.detectors,
            level_errors=level_errors,
            power_rtol=power_rtol,
            photocurrent_rtol=photocurrent_rtol,
            power_atol=power_atol,
            photocurrent_atol=photocurrent_atol,
            required_consecutive=required_consecutive,
        )


class _DetectorConvergenceStudy:
    """Run a detector convergence study for a simulation snapshot.

    Parameters
    ----------
    simulation : Simulation
        Configuration to copy for independent refinement levels.
    """

    def __init__(self, *, simulation: MomentRT.simulation.Simulation) -> None:
        self.simulation = simulation

    def run(
        self,
        *,
        mesh_shapes: Iterable[tuple[int, int, int]] | None,
        mesh_resolutions: Iterable[Quantity] | None,
        contact_resolution: Quantity | None,
        contact_distance: Quantity | None,
        power_rtol: float,
        area_rtol: float,
        power_atol: Quantity | None,
        required_consecutive: int,
        progress: bool = False,
    ) -> MomentRT.results.DetectorConvergenceResult:
        """Run the finite-detector refinement study on independent mesh snapshots.

        Parameters
        ----------
        mesh_shapes : iterable of tuple of int or None
            At least two coarse-to-fine Cartesian node shapes. Each shape must
            refine at least one axis and coarsen none. Supply this or
            ``mesh_resolutions``, but not both.
        mesh_resolutions : iterable of pint.Quantity or None
            At least two strictly decreasing global tetrahedral target sizes.
            Supply this or ``mesh_shapes``, but not both.
        contact_resolution : pint.Quantity or None
            Optional local target element size near sources and detectors.
            Required together with ``contact_distance`` and only with
            ``mesh_resolutions``.
        contact_distance : pint.Quantity or None
            Positive distance defining each local contact refinement zone.
        power_rtol : float
            Nonnegative relative power tolerance against adjacent and finest meshes.
        area_rtol : float
            Nonnegative relative tolerance of sampled source and detector areas
            against their geometric areas.
        power_atol : pint.Quantity or None
            Nonnegative absolute power tolerance. None means zero watts.
        required_consecutive : int
            Positive number of consecutive passing refinements required at the
            fine end of the mesh sequence.

        progress : bool, optional
            Print a live table as levels finish. Default is False.

        Returns
        -------
        DetectorConvergenceResult
            Completed study including unresolved levels and refinement diagnostics.
        """

        study_started = time.perf_counter()

        if not isinstance(self.simulation.medium, MomentRT.medium.StructuredMedium) or not isinstance(
            self.simulation.solver,
            (
                MomentRT.transport.diffusion.Diffusion,
                MomentRT.transport.sp3.SP3,
                MomentRT.transport.p3.P3,
            ),
        ):
            raise TypeError("Detector convergence requires a finite Diffusion, SP3, or P3 simulation.")

        if not self.simulation.detectors:
            raise ValueError("Configure at least one detector for a convergence study.")

        if not isinstance(
            self.simulation.source,
            (
                MomentRT.source.UniformSurfaceSource,
                MomentRT.source.SurfaceSourceGroup,
            ),
        ):
            raise TypeError("Detector convergence requires a finite surface source.")

        if (mesh_shapes is None) == (mesh_resolutions is None):
            raise ValueError("Supply exactly one of mesh_shapes or mesh_resolutions.")

        if (contact_resolution is None) != (contact_distance is None):
            raise ValueError("contact_resolution and contact_distance must be supplied together.")

        if mesh_shapes is not None and contact_resolution is not None:
            raise ValueError("Contact refinement applies only to tetrahedral meshes.")

        for name, value in (("power_rtol", power_rtol), ("area_rtol", area_rtol)):
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, float, np.integer, np.floating)) or not np.isfinite(value) or value < 0:
                raise ValueError(f"{name} must be a finite nonnegative plain number.")

        if isinstance(required_consecutive, (bool, np.bool_)) or not isinstance(required_consecutive, (int, np.integer)) or required_consecutive < 1:
            raise ValueError("required_consecutive must be a positive integer.")

        if power_atol is None:
            power_atol = 0 * MomentRT.units.ureg.watt

        TypedUnit.validate_quantity(
            registry=MomentRT.units.ureg,
            value=power_atol,
            unit="W",
            name="power_atol",
            shape=(),
            nonnegative=True,
        )

        if self.simulation.source.spectrum is not None:
            raise ValueError("Detector convergence studies require a monochromatic source; check representative wavelengths before broadband integration.")

        medium = copy.deepcopy(self.simulation.medium)

        source = copy.deepcopy(self.simulation.source)

        solver = copy.deepcopy(self.simulation.solver)

        detectors = copy.deepcopy(self.simulation.detectors)

        MomentRT.transport.diffusion._finite_materials_at(medium=medium, wavelength=source.wavelength)

        for detector in detectors.values():
            detector._validate_sample(sample_origin=medium.origin, sample_size=medium.size)

        meshes: list[MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh] = []
        contacts: list[object] = []

        _LOGGER.info(
            "Starting detector mesh convergence at %s: power rtol %.2g, power atol %s, area rtol %.2g, required consecutive refinements %d",
            f"{source.wavelength:~P}",
            power_rtol,
            f"{power_atol:~P}",
            area_rtol,
            required_consecutive,
        )

        if mesh_shapes is not None:
            shapes = tuple(mesh_shapes)

            if len(shapes) < 2:
                raise ValueError("Supply at least two mesh_shapes from coarse to fine.")

            for previous, current in zip(shapes[:-1], shapes[1:]):
                if np.any(np.asarray(current) < previous) or current == previous:
                    raise ValueError("Each mesh must refine at least one axis and coarsen none.")

            requests: tuple[tuple[int, int, int] | Quantity, ...] = shapes
        else:
            resolutions = tuple(mesh_resolutions or ())

            if len(resolutions) < 2:
                raise ValueError("Supply at least two mesh_resolutions from coarse to fine.")

            for index, resolution in enumerate(resolutions):
                MomentRT.mesh.TetrahedralMesh._validate_resolution(resolution=resolution)

                if index and not resolutions[index - 1] > resolution:
                    raise ValueError("mesh_resolutions must decrease strictly from coarse to fine.")

            if contact_resolution is not None:
                assert contact_distance is not None
                MomentRT.mesh.TetrahedralMesh._validate_resolution(resolution=contact_resolution)

                TypedUnit.validate_quantity(
                    registry=MomentRT.units.ureg,
                    value=contact_distance,
                    unit="m",
                    name="contact_distance",
                    shape=(),
                    positive=True,
                )

                if any(contact_resolution > resolution for resolution in resolutions):
                    raise ValueError("contact_resolution must not exceed any global mesh resolution.")

            if isinstance(self.simulation.source, MomentRT.source.SurfaceSource):
                contacts.append(source)

            contacts.extend(detectors.values())

            requests = resolutions

        if isinstance(source, MomentRT.source.SurfaceSourceGroup):
            source_geometric_area = sum(np.pi * member.radius**2 for member in source.sources)
        elif isinstance(source, MomentRT.source.SurfaceSource):
            source_geometric_area = np.pi * source.radius**2
        else:
            axis = "xyz".index(source.face[0])

            source_geometric_area = np.prod(medium.size[[index for index in range(3) if index != axis]])

        results: list[MomentRT.results.SimulationResult | None] = []

        rejected_areas: dict[tuple[int, str], Quantity] = {}
        level_errors = []

        if progress:
            columns = [
                f"{'Mesh':>13}",
                f"{'Nodes':>9}",
                f"{'Time (s)':>9}",
                f"{'Source err':>10}",
            ]
            for name in detectors:
                columns.extend([f"{name + ' µW':>13}", f"{'Δ power':>9}", f"{'Area err':>9}"])
            header = "  ".join(columns)
            print(f"Detector mesh convergence at {source.wavelength:~P}", flush=True)
            print(header, flush=True)
            print("-" * len(header), flush=True)

        for index, request in enumerate(requests):
            level_started = time.perf_counter()
            started = level_started
            if isinstance(request, tuple):
                _LOGGER.info("Preparing mesh %d/%d: shape %s", index + 1, len(requests), request)
                mesh: MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh = MomentRT.mesh.CartesianMesh.from_sample(sample=medium, shape=request)
            else:
                _LOGGER.info(
                    "Preparing mesh %d/%d: target resolution %s",
                    index + 1,
                    len(requests),
                    f"{request:~P}",
                )
                mesh = MomentRT.mesh.TetrahedralMesh.from_sample(sample=medium, resolution=request)
                if contact_resolution is not None:
                    assert contact_distance is not None
                    mesh.refine_near(
                        objects=contacts,
                        resolution=contact_resolution,
                        distance=contact_distance,
                    )
                _LOGGER.info(
                    "Prepared mesh %d/%d: %d nodes, %d tetrahedra in %.2f s",
                    index + 1,
                    len(requests),
                    len(mesh.points),
                    len(mesh.tetrahedra),
                    time.perf_counter() - started,
                )

            meshes.append(mesh)
            started = time.perf_counter()
            node_count = int(np.prod(mesh.shape)) if isinstance(mesh, MomentRT.mesh.CartesianMesh) else len(mesh.points)
            _LOGGER.info("Solving mesh %d/%d: %d nodes", index + 1, len(requests), node_count)
            candidate = copy.copy(self.simulation)

            candidate.medium = medium

            candidate.source = source

            candidate.mesh = mesh

            candidate.solver = solver

            candidate.detectors = {}

            errors = {}

            try:
                result = cast(MomentRT.results.SimulationResult, candidate.run())
            except MomentRT.source.SourceResolutionError as error:
                results.append(None)

                level_errors.append({"source": str(error)})
                if progress:
                    label = str(request) if isinstance(request, tuple) else f"{request:~P}"
                    print(
                        f"{label:>13}  {node_count:>9,}  {time.perf_counter() - level_started:>9.2f}  {'—':>10}  unresolved source: {error}",
                        flush=True,
                    )
                _LOGGER.info("Mesh %d/%d unresolved source: %s", index + 1, len(requests), error)

                continue

            for name, detector in detectors.items():
                try:
                    measurement = detector.measure(result=result)
                except MomentRT.detector.NegativeDetectorPowerError as error:
                    errors[f"detector:{name}"] = str(error)
                    rejected_areas[index, name] = error.sampled_area
                    continue
                except MomentRT.detector.DetectorResolutionError as error:
                    errors[f"detector:{name}"] = str(error)

                    continue

                result.detectors[name] = measurement

                if measurement.minimum_escaping_irradiance.magnitude < 0:
                    errors[f"detector:{name}"] = "Negative escaping irradiance in the aperture."

            if cast(Quantity, result.diagnostics["minimum_fluence"]).magnitude < 0:
                errors["fluence"] = "Negative nodal fluence."

            results.append(result)

            level_errors.append(errors)

            _LOGGER.info(
                "Mesh %d/%d complete in %.2f s: source sampled area %s, geometric area %s",
                index + 1,
                len(requests),
                time.perf_counter() - started,
                f"{result.source_sampled_area:~P}",
                f"{source_geometric_area:~P}",
            )

            for name, measurement in result.detectors.items():
                _LOGGER.info(
                    "Mesh %d/%d detector %s: collected power %s, sampled area %s, geometric area %s",
                    index + 1,
                    len(requests),
                    name,
                    f"{measurement.collected_power:~P}",
                    f"{measurement.sampled_area:~P}",
                    f"{measurement.geometric_area:~P}",
                )

            if errors:
                _LOGGER.info("Mesh %d/%d diagnostics: %s", index + 1, len(requests), errors)

            if progress:
                label = str(request) if isinstance(request, tuple) else f"{request:~P}"
                source_error = abs((cast(Quantity, result.source_sampled_area) / source_geometric_area).to("").magnitude - 1)
                cells = [
                    f"{label:>13}",
                    f"{node_count:>9,}",
                    f"{time.perf_counter() - level_started:>9.2f}",
                    f"{source_error:>9.2%}",
                ]
                previous_result = results[-2] if len(results) > 1 else None
                for name in detectors:
                    current_measurement = result.detectors.get(name)
                    if current_measurement is None:
                        cells.extend([f"{'—':>13}", f"{'—':>9}", f"{'—':>9}"])
                        continue
                    power = current_measurement.collected_power.to("uW").magnitude
                    area_error = abs((current_measurement.sampled_area / current_measurement.geometric_area).to("").magnitude - 1)
                    previous_measurement = None if previous_result is None else previous_result.detectors.get(name)
                    if previous_measurement is None:
                        change = "—"
                    else:
                        previous_power = previous_measurement.collected_power.to("uW").magnitude
                        change = f"{abs(power - previous_power) / abs(power):.2%}" if power != 0 else "0.00%" if previous_power == 0 else "∞"
                    cells.extend([f"{power:>13.4g}", f"{change:>9}", f"{area_error:>8.2%}"])
                print("  ".join(cells), flush=True)
                for label, message in errors.items():
                    print(f"  {label}: {message}", flush=True)

        report = MomentRT.results.DetectorConvergenceResult(
            meshes=meshes,
            results=results,
            detectors=detectors,
            source_geometric_area=source_geometric_area,
            wavelength=source.wavelength,
            level_errors=level_errors,
            rejected_areas=rejected_areas,
            power_rtol=power_rtol,
            area_rtol=area_rtol,
            power_atol=power_atol,
            required_consecutive=required_consecutive,
        )

        _LOGGER.info("Mesh convergence complete. Converged: %s", report.converged)

        if progress:
            print(report.assessment(), flush=True)
            print(f"Total time: {time.perf_counter() - study_started:.2f} s", flush=True)

        return report


class AdaptiveScan:
    """Track detector power and mesh history during local detector-guided refinement.

    Attributes
    ----------
    result : SimulationResult
        Last solution including the detector adjoint context.
    powers : pint.Quantity
        Accepted power in watts on each mesh.
    cells : tuple of int
        Tetrahedron counts in solve order.
    converged : bool
        Two successive stable power changes with resolved sampled areas.
    area_errors : list of float
        Maximum relative sampled-area error among the sources and monitored detector.
    budget_reached : bool
        True when the refinement has exhausted the node budget.
    channel_powers : dict
        Power histories in watts by illumination and detector.
    changes : list
        Largest fractional change among monitored channels, initially None.
    estimated_error : float or None
        Maximum of the last two changes, a mesh sensitivity estimate without a guaranteed bound.
    stagnated : bool
        True after repeated lack of progress above the target.
    """

    def __init__(
        self, *, simulation: MomentRT.simulation.Simulation, detector: str, tolerance: float, max_iterations: int, fraction: float, area_tolerance: float, retain_meshes: bool = False, max_nodes: int | None = None, refine_interfaces: bool = False, all_detectors: bool = False, per_source: bool = False
    ) -> None:
        """Run the detector-specific refinement requested by Simulation.run_adaptive."""
        diffusion = isinstance(simulation.solver, MomentRT.transport.P1)
        interface_model = isinstance(simulation.solver, MomentRT.transport.interfaces.InterfaceP1)
        if interface_model and per_source:
            raise ValueError("InterfaceP1 requires combined illumination.")
        if not (diffusion or interface_model or isinstance(simulation.solver, (MomentRT.transport.P3, MomentRT.transport.SP3))) or simulation.source.spectrum is not None:
            raise ValueError("Adaptive scans require steady monochromatic P1, SP3, PN or InterfaceP1.")
        if detector not in simulation.detectors or not (0 < tolerance < 1 and 0 < fraction <= 1 and 0 < area_tolerance < 1) or type(max_iterations) is not int or max_iterations < 1:
            raise ValueError("Invalid detector or adaptive controls.")
        if max_nodes is not None and (type(max_nodes) is not int or max_nodes < np.prod(simulation.mesh.shape)):
            raise ValueError("The initial mesh exceeds the adaptive node budget.")
        self.budget_reached = False
        self.area_errors: list[float] = []
        current = copy.copy(simulation)
        current.solver = copy.copy(simulation.solver)
        if isinstance(current.solver, MomentRT.transport.P1):
            current.solver.retain_adjoint = True
        monitored = tuple(current.detectors) if all_detectors else (detector,)
        self.changes: list[float | None] = []
        self.channel_powers: dict[str, list[float]] = {}
        self.estimated_error: float | None = None
        self.stagnated = False
        scores: list[float] = []
        if not isinstance(current.source, MomentRT.source.UniformSurfaceSource) or not isinstance(current.medium, MomentRT.medium.StructuredMedium):
            raise TypeError("Refinement requires a finite sample with surface illumination.")
        self.meshes: list[MomentRT.mesh.CartesianMesh | MomentRT.mesh.TetrahedralMesh] = []
        history: list[float] = []
        sizes = []
        stable = 0
        units = MomentRT.units.ureg
        for iteration in range(max_iterations):
            sources = {"Total": current.source}
            if per_source and isinstance(current.source, MomentRT.source.SurfaceSourceGroup):
                sources.update({f"S{i}": member for i, member in enumerate(current.source.sources, 1)})
            rows = current.iter_sources(sources=sources, batch_size=4) if len(sources) > 1 else iter([("Total", current._run_monochromatic())])
            changes = []
            for source_name, row in rows:
                if source_name == "Total":
                    result = row
                for name in monitored:
                    value = float(row.detectors[name].collected_power.to("W").magnitude)
                    if not np.isfinite(value) or value <= 0:
                        raise ValueError(f"Adaptive scans require positive detector power at {source_name} / {name}.")
                    trace = self.channel_powers.setdefault(f"{source_name} / {name}", [])
                    if trace:
                        changes.append(abs(value - trace[-1]) / value)
                    trace.append(value)
            del row, rows
            power = self.channel_powers[f"Total / {detector}"][-1]
            change = max(changes) if changes else None
            self.changes.append(change)
            if iteration >= 2:
                self.estimated_error = max(float(v) for v in self.changes[-2:] if v is not None)
            sampled = result.diagnostics["source_quadrature_area"]
            geometric = result.diagnostics["source_geometric_area"]
            assert isinstance(sampled, Quantity) and isinstance(geometric, Quantity)
            area_error = abs(float(sampled / geometric) - 1)
            for name in monitored:
                measurement = result.detectors[name]
                area_error = max(area_error, abs(float(measurement.sampled_area / measurement.geometric_area) - 1))
            geometry = result._adjoint.geometry if result._adjoint is not None else MomentRT.fem.FiniteElementGeometry(mesh=current.mesh)
            if isinstance(current.source, MomentRT.source.SurfaceSourceGroup):
                for member in current.source.sources:
                    _, area = geometry.source_irradiance(source=member)
                    area_error = max(area_error, abs(area / (np.pi * member.radius.to("m").magnitude ** 2) - 1))
            self.area_errors.append(area_error)
            stable = stable + 1 if change is not None and change <= tolerance and area_error <= area_tolerance else 0
            if change is not None:
                scores.append(max(change / tolerance, area_error / area_tolerance))
                if len(scores) >= 4 and min(scores[-4:]) > 1 and min(scores[-3:]) >= 0.99 * scores[-4]:
                    self.stagnated = True
            history.append(power)
            sizes.append(result.diagnostics["tetrahedron_count"])
            if retain_meshes:
                self.meshes.append(result.fluence.mesh)
            if self.stagnated or stable >= 2 or iteration + 1 == max_iterations:
                break
            context = result._adjoint
            space = geometry.space
            if max_nodes is not None and len(space.points) >= max_nodes:
                self.budget_reached = True
                break
            leakage = np.zeros(len(space.boundary_facets))
            drive = np.zeros_like(leakage)
            aperture = np.zeros_like(leakage)
            labels = current.medium.material_labels(points=geometry.centers * units.m)
            if context is not None:
                for face, indices in geometry._boundary_indices.items():
                    leakage[indices] = context.leakage[face]
                materials = MomentRT.transport.p1._finite_materials_at(medium=current.medium, wavelength=current.source.wavelength)
                reaction = np.array([item.absorption.to("1/m").magnitude for item in materials])[context.labels]
                zero = np.zeros_like(reaction)
                source_face = current.source.face
                incoming, _ = geometry.source_irradiance(source=current.source)
                assert isinstance(current.solver, MomentRT.transport.P1)
                condition = current.solver.boundaries[source_face]
                assert isinstance(condition, MomentRT.boundary.RobinBoundary)
                surface = geometry.quadrature[source_face][2]
                drive[geometry._boundary_indices[source_face]] = condition.source_factor * (incoming * surface).sum(axis=1) / surface.sum(axis=1)
                forward, _ = space._space.indicators(context.values, context.diffusion, reaction, zero, leakage, drive)
                weights = np.zeros_like(forward)
                for name in monitored:
                    sensor = current.detectors[name]
                    sensitivity = result.sensitivity(detector=name)
                    assert sensitivity.adjoint is not None
                    selected, _, _, acceptance = sensor._sample_power(result=result)
                    surface = geometry.quadrature[sensor.face][2]
                    load = np.zeros_like(leakage)
                    load[geometry._boundary_indices[sensor.face]] = context.leakage[sensor.face] * acceptance * (selected * surface).sum(axis=1) / surface.sum(axis=1)
                    aperture += load
                    backward, _ = space._space.indicators(sensitivity.adjoint.values.magnitude.ravel(), context.diffusion, reaction, zero, leakage, load)
                    indicator = np.sqrt(forward) * np.sqrt(backward)
                    # Equal weight per receiver keeps weak channels in the marking objective.
                    if indicator.sum() > 0:
                        weights += indicator / indicator.sum()
            else:
                # A detector-weighted spatial variation indicator, not an adjoint error bound.
                incoming, _ = geometry.source_irradiance(source=current.source)
                drive[geometry._boundary_indices[current.source.face]] = incoming.sum(axis=1)
                local = result.diagnostics.get("element_fluence")
                values = local.magnitude if isinstance(local, Quantity) else result.fluence.values.magnitude.ravel()[space.cells]
                quadratic = result.diagnostics.get("quadratic_fluence")
                if isinstance(quadratic, Quantity):
                    values = quadratic.magnitude[result.diagnostics["quadratic_cells"]]
                variation = np.ptp(values, axis=1)
                for field in result.moments.values():
                    variation += np.ptp(field.values.magnitude.ravel()[space.cells], axis=1)
                weights = np.zeros(len(values))
                for name in monitored:
                    sensor = current.detectors[name]
                    selected, _, _, _ = sensor._sample_power(result=result)
                    aperture[geometry._boundary_indices[sensor.face]] += selected.mean(axis=1)
                    distance = np.linalg.norm(geometry.centers - sensor.position.to("m").magnitude, axis=1)
                    indicator = variation * geometry.volumes ** (2 / 3) / (sensor.radius.to("m").magnitude + distance) ** 2
                    if indicator.sum() > 0:
                        weights += indicator / indicator.sum()
                if not weights.any():
                    weights = geometry.volumes.copy()
                if isinstance(current.solver, MomentRT.transport.P3) and current.solver.linear_solver == "schwarz":
                    current.solver.initial = result
            if isinstance(current.solver, MomentRT.transport.P1) and current.solver.linear_solver in ("cg", "matrix_free") and len(sources) == 1:
                current.solver.initial = result.fluence
            ranked = np.argsort(-weights, kind="stable")
            count = 1 + np.searchsorted(np.cumsum(weights[ranked]), fraction * weights.sum())
            marked = ranked[:count]
            if refine_interfaces or interface_model:
                # A vertex shared by different materials marks a sampled interface.
                low = np.full(len(space.points), labels.max())
                high = np.full(len(space.points), labels.min())
                np.minimum.at(low, space.cells, labels[:, None])
                np.maximum.at(high, space.cells, labels[:, None])
                interface = (low != high)[space.cells].any(axis=1)
                # Keep a share of the refinement work for interfaces without
                # letting a large planar layer consume the entire mesh budget.
                candidates = ranked[interface[ranked]]
                marked = np.union1d(marked, candidates[: max(1, count // 4)])
                for footprint in (drive, aperture):
                    nodes = np.unique(space.boundary_facets[footprint != 0])
                    touching = np.asarray(np.isin(space.cells, nodes).any(axis=1))
                    marked = np.union1d(marked, ranked[touching[ranked]][: max(1, count // 8)])
            if area_error > area_tolerance:
                contact_nodes = np.unique(space.boundary_facets[(drive != 0) | (aperture != 0)])
                marked = np.union1d(marked, np.flatnonzero(np.asarray(np.isin(space.cells, contact_nodes).any(axis=1))))
            if max_nodes is not None:
                # OptiFEM inserts at most one longest-edge midpoint per mark.
                remaining = max_nodes - len(space.points)
                if len(marked) > remaining:
                    marked = marked[np.argsort(-weights[marked], kind="stable")[:remaining]]
            refined = space.refine(marked=marked)
            if max_nodes is not None and len(refined.points) > max_nodes:
                self.budget_reached = True
                break
            current.mesh = MomentRT.mesh.TetrahedralMesh(points=refined.points * units.m, tetrahedra=refined.cells)
        self.result = result
        self.converged = stable >= 2
        self.powers = np.array(history) * units.W
        self.cells = tuple(sizes)

    def plot(self, *, max_edges: int = 20000, show: bool = True) -> MomentRT.plotting.Figure:
        """
        Inspect successive meshes with a shared camera.

        Parameters
        ----------
        max_edges : int
            Maximum displayed edges per step.
        show : bool
            Open the figure.

        Returns
        -------
        Figure
            Slider labelled by cell count and collected power.
        """
        if not self.meshes:
            raise ValueError("Run with retain_meshes=True to inspect refinement.")
        figure = MomentRT.plotting.make_figure(length_unit="mm")
        owners = []
        for index, mesh in enumerate(self.meshes):
            for trace in mesh.plot(max_edges=max_edges, show=False).data:
                trace.visible = index == 0
                figure.add_trace(trace)
                owners.append(index)
        steps = [dict(label=f"{count} cells · {power:.4g} µW", method="update", args=[{"visible": [owner == index for owner in owners]}]) for index, (count, power) in enumerate(zip(self.cells, self.powers.to("uW").magnitude))]
        figure.update_layout(scene_uirevision="mesh", scene_zaxis_autorange="reversed", margin=dict(b=55, l=40, r=40), sliders=[dict(steps=steps, len=0.8, x=0.1)])
        if show:
            figure.show()
        return figure
