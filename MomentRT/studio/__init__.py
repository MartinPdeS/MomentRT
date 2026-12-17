"""Local web editor for finite MomentRT contact experiments."""

from __future__ import annotations
from collections.abc import Callable
from typing import Any
import copy
import math
import time
import numpy as np
import MomentRT
from MomentRT.models.skin import ShimojoThreeLayer850nm


def evaluate(
    *,
    project: dict[str, Any],
    action: str,
    detector: str = "D1",
    reference: bool = False,
    active_source: int | None = None,
    progress: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    """Build and inspect or solve one finite contact experiment.

    Parameters
    ----------
    project : dict
        Studio settings in mm, inverse mm, nm and mW. All disks
        lie on the top face at z = 0. Mesh targets, contact distance
        and display spacing are in mm. Legacy projects use Cartesian grids.
    action : str
        Requested system, mesh, validation, measurement, solve or sensitivity operation.
    detector : str
        Detector name for P1 sensitivity, starting at D1.
    reference : bool
        Return display grids without spherical optical contrast, retaining
        the original mesh refinement, layers, sources and detectors.

    active_source : int or None
        Zero-based emitting disk for an isolated measurement. All contacts
        still participate in refinement. None activates the full source group.
    progress : callable or None
        Receive stage names during interactive runs.

    Returns
    -------
    dict
        Figures, nodal fluence in W/m², powers in µW and diagnostics for the requested operation.
        Sensitivity returns a dimensionless adjoint and, for positive power, signed fractional
        absorption loss density in inverse square mm. A single resolution cannot establish convergence.
    """
    units = MomentRT.ureg
    solvers = {"P1": MomentRT.P1, "SP3": MomentRT.SP3, "P3": MomentRT.P3}
    model = project["solver"]
    if model not in solvers or action not in (
        "system",
        "mesh",
        "validate",
        "measure",
        "solve",
        "sensitivity",
    ):
        raise ValueError("Unknown solver or operation.")

    for collection in ("sources", "detectors", "spheres"):
        objects = project.get(collection, [])
        if not isinstance(objects, list) or len(objects) > 16:
            raise ValueError("Studio supports up to 16 objects of each type.")
        for item in objects:
            if not isinstance(item, dict) or any(type(value) not in (int, float) or not math.isfinite(value) for value in item.values()):
                raise ValueError(f"Invalid numerical settings in {collection}.")

    for key, value in project.items():
        if key in ("sources", "detectors", "spheres"):
            continue
        if key not in ("name", "sample", "solver", "view", "meshType", "refine") and (type(value) not in (int, float) or not math.isfinite(value)):
            raise ValueError(f"Enter a finite number for {key}.")

    width = project["width"]
    depth = project["depth"]
    step = project["step"]
    if not (0.1 <= width <= 100 and 0.1 <= depth <= 100 and 0.01 <= step <= 100):
        raise ValueError("Use dimensions of 0.1–100 mm and a mesh step of 0.01–100 mm.")
    nodes = (math.ceil(width / step) + 1) ** 2 * (math.ceil(depth / step) + 1)
    limit = {"P1": 25000, "SP3": 9000, "P3": 2500}[model]
    if nodes > limit:
        raise ValueError(f"Increase the mesh step. Studio limits {model} to {limit:,} grid nodes.")

    mesh_type = project.get("meshType", "Cartesian")
    if mesh_type not in ("Tetrahedral", "Cartesian"):
        raise ValueError("Unknown mesh type.")
    refinement = project.get("refine", "None") if mesh_type == "Tetrahedral" else "None"
    if refinement not in ("None", "Sources", "Detectors", "Both"):
        raise ValueError("Unknown contact refinement.")
    display_step = project.get("displayStep", 0.25)
    if mesh_type == "Tetrahedral" and action in ("validate", "solve", "sensitivity"):
        if not 0.01 <= display_step <= 100:
            raise ValueError("Use display spacing of 0.01–100 mm.")
        display_shape = (math.ceil(width / display_step) + 1, math.ceil(depth / display_step) + 1)
        if display_shape[0] ** 2 * display_shape[1] > 100000 or max(display_shape) > 256:
            raise ValueError("Increase display spacing. Limit the volume to 100,000 samples and 256 per axis.")

    origin = (-width / 2, -width / 2, 0) * units.mm
    size = (width, width, depth) * units.mm
    if project["sample"] == "Skin":
        if project["wavelength"] != 850:
            raise ValueError("The Shimojo preset requires 850 nm.")
        sample = ShimojoThreeLayer850nm(origin=origin, size=size)
    else:
        sample = MomentRT.StructuredMedium(origin=origin, size=size)
        for region in ("base", "layer"):
            material = MomentRT.Material(
                phase_function=MomentRT.HenyeyGreenstein(),
                absorption=project[region + "Absorption"] / units.mm,
                reduced_scattering=project[region + "Scattering"] / units.mm,
                anisotropy=project["anisotropy"],
                refractive_index=project["index"],
            )
            if region == "base":
                sample.add_background(material=material)
                if project["sample"] == "Uniform":
                    break
            elif project["sample"] == "Layered":
                sample.add_layer(name="Upper layer", thickness=project["thickness"] * units.mm, material=material)
            else:
                raise ValueError("Unknown sample.")

    if reference and action not in ("solve", "sensitivity"):
        raise ValueError("Reference fields require a solve or sensitivity operation.")
    # StructuredMedium stores structures as a tuple. Preserve the layer stack
    # before appending spheres, while still meshing the complete geometry.
    optical_medium = copy.copy(sample) if reference else sample
    for index, sphere in enumerate(project.get("spheres", []), start=1):
        sample.add_structures(
            MomentRT.Sphere(
                center=(sphere["x"], sphere["y"], sphere["z"]) * units.mm,
                radius=sphere["radius"] * units.mm,
                name=f"Inclusion {index}",
                material=MomentRT.Material(
                    phase_function=MomentRT.HenyeyGreenstein(),
                    absorption=sphere["absorption"] / units.mm,
                    reduced_scattering=sphere["scattering"] / units.mm,
                    anisotropy=project["anisotropy"],
                    refractive_index=1.4 if project["sample"] == "Skin" else project["index"],
                ),
            ),
        )

    # Version 1 placed one source and one detector on the x axis.
    sources = project["sources"] if "sources" in project else [dict(x=project["sourceX"], y=0, radius=project["sourceRadius"], power=project["power"])]
    apertures = project["detectors"] if "detectors" in project else [dict(x=project["detectorX"], y=0, radius=project["detectorRadius"])]
    if not sources or not apertures:
        raise ValueError("Add at least one source and one detector.")

    disks = [
        MomentRT.SurfaceSource.on_face(
            sample=sample,
            face="z_min",
            coordinates={"x": item["x"] * units.mm, "y": item["y"] * units.mm},
            radius=item["radius"] * units.mm,
            wavelength=project["wavelength"] * units.nm,
            optical_power=item["power"] * units.mW,
            name=f"Source {index}",
        )
        for index, item in enumerate(sources, start=1)
    ]
    source = disks[0] if len(disks) == 1 else MomentRT.SurfaceSourceGroup(sources=disks)
    if active_source is not None:
        if action != "measure" or type(active_source) is not int or not 0 <= active_source < len(disks):
            raise ValueError("Select an existing source for measurement.")
        source = disks[active_source]
    detectors = {
        f"D{index}": MomentRT.SurfaceDetector.full_hemisphere_on_face(
            sample=sample,
            face="z_min",
            coordinates={"x": item["x"] * units.mm, "y": item["y"] * units.mm},
            radius=item["radius"] * units.mm,
            name=f"Detector {index}",
        )
        for index, item in enumerate(apertures, start=1)
    }
    if progress:
        progress("Meshing")
    mesh: MomentRT.TetrahedralMesh | MomentRT.CartesianMesh
    if mesh_type == "Tetrahedral":
        contacts: list[MomentRT.SurfaceSource | MomentRT.SurfaceDetector] = []
        if refinement in ("Sources", "Both"):
            contacts.extend(disks)
        if refinement in ("Detectors", "Both"):
            contacts.extend(detectors.values())
        if contacts:
            fine = project["contactStep"]
            distance = project["contactDistance"]
            if not 0.01 <= fine <= step or distance <= 0:
                raise ValueError("Use a positive refinement distance and a contact size from 0.01 mm to the global size.")
            # Bound work before asking the native mesher to refine the contact neighborhoods.
            extent = max(float(contact.radius.to("mm").magnitude) for contact in contacts) + distance
            local_volume = min(width, 2 * extent) ** 2 * min(depth, extent)
            if local_volume / fine**3 > limit:
                raise ValueError("Increase the contact size or reduce the refinement distance.")
        mesh = MomentRT.TetrahedralMesh.from_sample(
            sample=sample,
            resolution=step * units.mm,
        )
        if contacts:
            mesh.refine_near(
                objects=contacts,
                resolution=fine * units.mm,
                distance=distance * units.mm,
            )
    else:
        mesh = MomentRT.CartesianMesh.from_sample(
            sample=sample,
            resolution=step * units.mm,
        )
    if reference and isinstance(mesh, MomentRT.TetrahedralMesh):
        # The reference uses the fitted vertices and elements as an explicit
        # mesh. Its medium no longer contains the spherical interfaces.
        mesh = MomentRT.TetrahedralMesh(points=mesh.points, tetrahedra=mesh.tetrahedra)
    node_count = math.prod(mesh.shape)
    if node_count > limit:
        raise ValueError(f"{node_count:,} nodes exceed the Studio {model} limit of {limit:,}. Increase element sizes or reduce refinement.")
    boundaries = MomentRT.Boundaries.uniform(condition=MomentRT.RobinBoundary(effective_reflectance=project["reflectance"]))
    if action == "sensitivity":
        if model != "P1":
            raise ValueError("Detector sensitivities require P1.")
        if detector not in detectors:
            raise ValueError("Select an existing detector.")
    simulation = MomentRT.Simulation(
        medium=optical_medium,
        mesh=mesh,
        source=source,
        detectors=detectors,
        solver=MomentRT.P1(boundaries=boundaries, retain_adjoint=True) if action == "sensitivity" else solvers[model](boundaries=boundaries),
    )
    if action == "system":
        return {"figure": simulation.plot_system(show=False)}
    preview: dict[str, Any] = {}
    if action in ("mesh", "solve", "sensitivity"):
        points = mesh.points.to("mm").magnitude.reshape(-1, 3)
        cells = mesh.tetrahedra if isinstance(mesh, MomentRT.TetrahedralMesh) else MomentRT.fem.tetrahedralize(mesh=mesh)
    if action in ("mesh", "solve") and not reference:
        vertices = points[cells]
        volumes = np.abs(np.linalg.det(vertices[:, 1:] - vertices[:, :1])) / 6
        first, second = np.triu_indices(4, k=1)
        edges = np.linalg.norm(vertices[:, first] - vertices[:, second], axis=2)
        # The tetrahedral mean ratio equals one for an equilateral tetrahedron.
        quality = 12 * (3 * volumes) ** (2 / 3) / np.sum(edges**2, axis=1)
        preview = {
            "figure": mesh.plot(max_edges=25000, show=False),
            "stats": {
                "nodes": node_count,
                "elements": len(cells),
                "edgeMin": float(edges.min()),
                "edgeMax": float(edges.max()),
                "volume": float(volumes.sum()),
                "qualityMin": float(quality.min()),
                "qualityMedian": float(np.median(quality)),
            },
        }
        if isinstance(mesh, MomentRT.TetrahedralMesh):
            preview["surface"] = points[mesh.faces["z_min"], :2].tolist()
        if action == "mesh":
            return preview

    if progress:
        progress("Checking mesh and contacts")
    report = simulation.validate()
    response: dict[str, Any] = {"report": report.summary(), "valid": report.valid}
    if action in ("measure", "solve", "sensitivity") and report.valid:
        if progress:
            progress("Assembling and solving")
        started = time.perf_counter()
        result = simulation.run()
        if progress:
            progress("Preparing results")
        response["solveSeconds"] = time.perf_counter() - started
        if not isinstance(result, MomentRT.SimulationResult):
            raise TypeError("Studio requires a steady-state monochromatic result.")
        if action == "sensitivity":
            sensitivity = result.sensitivity(detector=detector)
            if sensitivity.adjoint is None:
                raise ValueError("P1 did not retain an adjoint field.")
            response["residual"] = sensitivity.linear_relative_residual
            fields = {"adjoint": sensitivity.adjoint}
            if not reference:
                response["nodes"] = np.column_stack((points, sensitivity.adjoint.values.magnitude.ravel())).tolist()
            if sensitivity.collected_power is not None and sensitivity.collected_power.magnitude > 0:
                contributions = sensitivity.relative_absorption.to("mm").magnitude
                element_volumes = sensitivity.volumes.to("mm**3").magnitude
                density = contributions / element_volumes
                if not reference:
                    response["elements"] = np.column_stack((sensitivity.positions.to("mm").magnitude, element_volumes, density)).tolist()
                # Lump the element integrals and volumes equally to the four vertices.
                # The common factor of 1/4 cancels in the nodal density.
                weights = np.bincount(cells.ravel(), weights=np.repeat(element_volumes, 4))
                integrated = np.bincount(cells.ravel(), weights=np.repeat(contributions, 4))
                fields["banana"] = MomentRT.ScalarField(
                    mesh=mesh,
                    values=(integrated / weights).reshape(mesh.shape) / units.mm**2,
                    name="Relative absorption loss density",
                )
            for key, field in fields.items():
                interpolated = isinstance(mesh, MomentRT.TetrahedralMesh)
                sampled = field.resample(resolution=display_step * units.mm) if interpolated else field
                minimum = float(field.values.magnitude.min())
                if key == "banana":
                    minimum = min(minimum, float(density.min()))
                response[key] = {
                    "shape": sampled.mesh.shape,
                    "values": sampled.values.to(field.values.units).magnitude.ravel().tolist(),
                    "interpolated": interpolated,
                    "nodalMinimum": minimum,
                    "unit": "mm⁻²" if key == "banana" else "dimensionless",
                    "signed": key == "banana" and minimum < 0,
                }
            return response
        response.update(
            report=result.summary() + "\n\n" + report.summary(),
            linearResidual=result.linear_relative_residual,
            power=f"{result.detectors['D1'].collected_power.to('uW'):~.5gP}",
            energy={key: value.to("uW").magnitude for key, value in result.energy_balance.items()},
            readings={key: item.collected_power.to("uW").magnitude for key, item in result.detectors.items()},
        )
        if action == "measure":
            return response

        display = result.fluence
        nodal_values = result.fluence.values.to("W/m**2").magnitude
        if isinstance(mesh, MomentRT.TetrahedralMesh):
            display = result.fluence.resample(resolution=display_step * units.mm)
        response["grid"] = {
            "shape": display.mesh.shape,
            "values": display.values.to("W/m**2").magnitude.ravel().tolist(),
            "interpolated": isinstance(mesh, MomentRT.TetrahedralMesh),
            "nodalMinimum": float(nodal_values.min()),
        }
        if reference:
            return response
        if isinstance(mesh, MomentRT.TetrahedralMesh):
            # Sample each depth profile on the FEM field independently of the volume texture.
            positions = np.empty((len(disks), 101, 3))
            for index, disk in enumerate(disks):
                positions[index, :, :2] = disk.position.to("mm").magnitude[:2]
            positions[:, :, 2] = np.linspace(0, depth, 101)
            response["profiles"] = mesh._interpolate(
                points=positions * units.mm,
                values=nodal_values,
            ).tolist()
            response["nodes"] = np.column_stack((points, nodal_values)).tolist()

        # Select real element centers near regular bin centers, without
        # averaging vectors across material boundaries or biasing fine regions.
        flux = None
        if result.flux is not None:
            centers = result.flux.positions.to("mm").magnitude
            vectors = result.flux.values.to("W/m**2").magnitude
            scaled = (centers - origin.to("mm").magnitude) * 18 / size.to("mm").magnitude
            bins = np.floor(scaled).astype(int)
            distance_squared = np.sum((scaled - bins - 0.5) ** 2, axis=1)
            order = np.argsort(distance_squared, kind="stable")
            _, first_indices = np.unique(bins[order], axis=0, return_index=True)
            selected = order[first_indices]
            flux = {
                "samples": np.column_stack((centers[selected], vectors[selected])).tolist(),
                "maximum": float(np.linalg.norm(vectors, axis=1).max()),
            }

        response.update(
            mesh=preview,
            flux=flux,
            figure=display.plot(
                view=project["view"],
                scale="linear",
                overlays=[*disks, *detectors.values()],
                show=False,
            ),
        )
    return response
