"""Deterministic light transport using angular-moment methods."""

from __future__ import annotations
import MomentRT.workflows
import MomentRT._face_geometry
import MomentRT._version
import MomentRT.boundary
import MomentRT.convergence as convergence  # noqa: F401 -- public submodule
import MomentRT.detector
import MomentRT.design
import MomentRT.fem as fem  # noqa: F401 -- public submodule
import MomentRT.fields
import MomentRT.geometry
import MomentRT.instrumentation
import MomentRT.material
import MomentRT.materials
import MomentRT.medium
import MomentRT.mesh
import MomentRT.models
import MomentRT.phase_function
import MomentRT.plotting as plotting  # noqa: F401 -- public submodule
import MomentRT.results
import MomentRT.reconstruction
import MomentRT.sections
import MomentRT.simulation
import MomentRT.source
import MomentRT.transport
import MomentRT.transport.diffusion
import MomentRT.transport.infinite_p1
import MomentRT.transport.frequency
import MomentRT.transport.interfaces
import MomentRT.transport.p1
import MomentRT.transport.p3
import MomentRT.transport.sp3
import MomentRT.transport.transient_p1
import MomentRT.units
import MomentRT.validation

__version__ = MomentRT._version.__version__
ReflectingBoundary = MomentRT.boundary.ReflectingBoundary
RobinBoundary = MomentRT.boundary.RobinBoundary
Boundaries = MomentRT.boundary.Boundaries
DetectorResolutionError = MomentRT.detector.DetectorResolutionError
NegativeDetectorPowerError = MomentRT.detector.NegativeDetectorPowerError
SurfaceDetector = MomentRT.detector.SurfaceDetector
Reconstruction = MomentRT.reconstruction.Reconstruction
SensorOptimization = MomentRT.design.SensorOptimization
Photodiode = MomentRT.instrumentation.Photodiode
PhotodiodeReading = MomentRT.instrumentation.PhotodiodeReading
OpticalFilter = MomentRT.instrumentation.OpticalFilter
DetectorResponsivity = MomentRT.detector.DetectorResponsivity
SourceSpectrum = MomentRT.source.SourceSpectrum
BroadbandDetectorResult = MomentRT.results.BroadbandDetectorResult
BroadbandSimulationResult = MomentRT.results.BroadbandSimulationResult
SpectralConvergenceResult = MomentRT.results.SpectralConvergenceResult
P1 = MomentRT.transport.P1
InfiniteP1 = MomentRT.transport.InfiniteP1
Diffusion = MomentRT.transport.Diffusion
InfiniteDiffusion = MomentRT.transport.InfiniteDiffusion
BoundaryField = MomentRT.fields.BoundaryField
ScalarField = MomentRT.fields.ScalarField
VectorField = MomentRT.fields.VectorField
Box = MomentRT.geometry.Box
Layer = MomentRT.geometry.Layer
Sphere = MomentRT.geometry.Sphere
Material = MomentRT.material.Material
SpectralMaterial = MomentRT.material.SpectralMaterial
Water = MomentRT.materials.Water
Intralipid = MomentRT.materials.Intralipid
Epidermis = MomentRT.materials.Epidermis
Dermis = MomentRT.materials.Dermis
PerfusedDermis = MomentRT.materials.PerfusedDermis
SpectralTissue = MomentRT.materials.SpectralTissue
HomogeneousMedium = MomentRT.medium.HomogeneousMedium
StructuredMedium = MomentRT.medium.StructuredMedium
CartesianMesh = MomentRT.mesh.CartesianMesh
TetrahedralMesh = MomentRT.mesh.TetrahedralMesh
MeshConvergence = MomentRT.convergence.MeshConvergence
DetectorConvergenceResult = MomentRT.results.DetectorConvergenceResult
DetectorResult = MomentRT.results.DetectorResult
DetectorSensitivity = MomentRT.results.DetectorSensitivity
SensitivityStudy = MomentRT.results.SensitivityStudy
SimulationResult = MomentRT.results.SimulationResult
SpectralSimulationResult = MomentRT.results.SpectralSimulationResult
SampleSection = MomentRT.sections.SampleSection
TransportSolver = MomentRT.simulation.TransportSolver
Simulation = MomentRT.simulation.Simulation
SP3 = MomentRT.transport.SP3
P3 = MomentRT.transport.P3
PN = MomentRT.transport.p3.PN
SPN = MomentRT.transport.p3.SPN
InterfaceP1 = MomentRT.transport.interfaces.InterfaceP1
InterfaceStack = MomentRT.transport.interfaces.InterfaceStack
FrequencyDomainP1 = MomentRT.transport.frequency.FrequencyDomainP1
FrequencyResult = MomentRT.transport.frequency.FrequencyResult
TransientP1 = MomentRT.transport.TransientP1
TransientResult = MomentRT.results.TransientResult
PhaseFunction = MomentRT.phase_function.PhaseFunction
HenyeyGreenstein = MomentRT.phase_function.HenyeyGreenstein
Isotropic = MomentRT.phase_function.Isotropic
Rayleigh = MomentRT.phase_function.Rayleigh
TabulatedPhaseFunction = MomentRT.phase_function.Tabulated
ValidationReport = MomentRT.validation.ValidationReport
PointSource = MomentRT.source.PointSource
SourceResolutionError = MomentRT.source.SourceResolutionError
SurfaceSource = MomentRT.source.SurfaceSource
SurfaceSourceGroup = MomentRT.source.SurfaceSourceGroup
UniformSurfaceSource = MomentRT.source.UniformSurfaceSource
ureg = MomentRT.units.ureg

photothermal = MomentRT.workflows.photothermal
save_fields = MomentRT.workflows.save_fields
HeatingResult = MomentRT.workflows.HeatingResult

__all__ = [
    "photothermal",
    "save_fields",
    "HeatingResult",
    "Reconstruction",
    "SensorOptimization",
    "SpectralTissue",
    "InterfaceStack",
    "InterfaceP1",
    "PN",
    "SPN",
    "FrequencyDomainP1",
    "FrequencyResult",
    "TransientP1",
    "TransientResult",
    "SpectralConvergenceResult",
    "SourceSpectrum",
    "Photodiode",
    "PhotodiodeReading",
    "OpticalFilter",
    "DetectorResponsivity",
    "BroadbandDetectorResult",
    "BroadbandSimulationResult",
    "PhaseFunction",
    "HenyeyGreenstein",
    "Isotropic",
    "Rayleigh",
    "TabulatedPhaseFunction",
    "P1",
    "InfiniteP1",
    "P3",
    "ValidationReport",
    "Boundaries",
    "SP3",
    "TransportSolver",
    "MeshConvergence",
    "DetectorConvergenceResult",
    "DetectorResolutionError",
    "NegativeDetectorPowerError",
    "SourceResolutionError",
    "BoundaryField",
    "DetectorResult",
    "SpectralMaterial",
    "SpectralSimulationResult",
    "SurfaceDetector",
    "Diffusion",
    "RobinBoundary",
    "ReflectingBoundary",
    "SurfaceSource",
    "SurfaceSourceGroup",
    "UniformSurfaceSource",
    "VectorField",
    "Box",
    "Layer",
    "Sphere",
    "StructuredMedium",
    "CartesianMesh",
    "TetrahedralMesh",
    "HomogeneousMedium",
    "InfiniteDiffusion",
    "Material",
    "Water",
    "Intralipid",
    "Epidermis",
    "Dermis",
    "PerfusedDermis",
    "PointSource",
    "SampleSection",
    "ScalarField",
    "Simulation",
    "DetectorSensitivity",
    "SensitivityStudy",
    "SimulationResult",
    "ureg",
    "__version__",
]
