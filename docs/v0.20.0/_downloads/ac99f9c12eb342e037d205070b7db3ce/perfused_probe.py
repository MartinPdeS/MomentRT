"""
Measure oxygen sensitivity with a fiber probe
=============================================

Compare red and near-infrared illumination of a perfused dermis. Then pass
an illustrative LED spectrum through the same probe, filter and photodiode.
See :doc:`the model and data sources </physiological_probe>` for the
hemoglobin table, units, noise assumptions and limitations.
"""

# sphinx_gallery_thumbnail_path = '_static/images/gallery_systems/perfused_probe.png'
import matplotlib.pyplot as plt
import numpy as np
import MomentRT as rt

u = rt.ureg

# %%
# Build the sample and probe
# --------------------------
# The optical values and contact sizes are illustrative. Use a single
# compartment to isolate the sign of the hemoglobin response. The finite
# mesh is deliberately small for this example.

dermis = rt.PerfusedDermis(
    blood_volume_fraction=0.03,
    oxygen_saturation=0.8,
    hydration=0.65,
    hemoglobin_concentration=150 * u.g / u.L,
    reduced_scattering_at_500nm=2 / u.mm,
    scattering_power=1.2,
    refractive_index=1.4,
    anisotropy=0.9,
)
sample = rt.StructuredMedium(origin=(-3, -2, 0) * u.mm, size=(6, 4, 3) * u.mm)
sample.add_background(material=dermis)
mesh = rt.CartesianMesh.from_sample(sample=sample, shape=(19, 13, 10))
boundaries = rt.Boundaries.uniform(condition=rt.RobinBoundary(effective_reflectance=0))
sources = {
    f"Launch {x}": rt.SurfaceSource.fiber_on_face(
        sample=sample,
        face="z_min",
        coordinates=(x, 0) * u.mm,
        core_diameter=1 * u.mm,
        wavelength=850 * u.nm,
        launched_power=2 * u.mW,
        coupling_efficiency=0.5,
    )
    for x in (-2, -1)
}
detectors = {
    f"Receiver {x}": rt.SurfaceDetector.fiber_on_face(
        sample=sample,
        face="z_min",
        coordinates=(x, 0) * u.mm,
        core_diameter=1 * u.mm,
        numerical_aperture=0.22,
        coupling_index=1.4,
    )
    for x in (1, 2)
}
simulation = rt.Simulation(
    medium=sample,
    mesh=mesh,
    source=sources["Launch -2"],
    detectors=detectors,
    solver=rt.P1(boundaries=boundaries, retain_adjoint=True),
)

# %%
# Scan independent launch positions
# ---------------------------------
# Each matrix entry is the fraction of coupled optical power collected.
# Rows follow the launch coordinates and columns follow the receivers.
# All four channels share one factorization. The volume shows only the
# first launch, with both receiving fibers.

transfer = simulation.transfer_matrix(sources=sources)
print("Power transfer (parts per million)", transfer.magnitude * 1e6)
sweep = simulation.sweep(wavelengths=np.array([660, 850]) * u.nm)
gallery_system_figure = sweep.results[1].fluence.plot(
    view="volume",
    scale="log",
    overlays=[simulation.source, *detectors.values()],
    opacity=0.25,
    show=False,
)

# %%
# Predict the signal from a one percentage point change
# ------------------------------------------------------
# The returned derivative is a fractional **loss** per unit saturation.
# Negate it and multiply by 0.01 to predict the fractional power change
# when oxygen saturation rises from 0.80 to 0.81. The absorption spectra
# cross between these wavelengths, reversing the sign of the response.

changes = []
for result in sweep.results:
    study = result.sensitivities()
    loss = study.physiological_sensitivities(parameter="oxygen_saturation")
    changes.append(-0.01 * loss.magnitude[:, 0])

figure, (spectra, response) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
wavelengths = np.arange(600, 951, 2) * u.nm
absorption = dermis.absorption.to("1/mm").magnitude
knots = dermis.wavelengths.to("nm").magnitude
baseline = np.interp(wavelengths.magnitude, knots, absorption)
slopes = np.array([dermis.absorption_derivative(parameter="oxygen_saturation", wavelength=w).to("1/mm").magnitude for w in wavelengths])
for saturation, color in [(0.8, "#146480"), (0.9, "#bc522e")]:
    spectra.plot(wavelengths.magnitude, baseline + (saturation - 0.8) * slopes, label=f"{saturation:.0%} saturation", color=color)
spectra.set(xlabel="Vacuum wavelength (nm)", ylabel="Absorption (mm⁻¹)")
spectra.legend(frameon=False)
for index, (wavelength, color) in enumerate([(660, "#bc522e"), (850, "#146480")]):
    response.bar(np.arange(2) + (index - 0.5) * 0.34, 100 * changes[index], width=0.34, label=f"{wavelength} nm", color=color)
response.axhline(0, color="0.3", linewidth=0.8)
response.set_xticks([0, 1], ["3 mm", "4 mm"])
response.set(xlabel="Source–detector spacing", ylabel="Predicted power change (%)")
response.legend(frameon=False)
plt.show()

# %%
# Integrate the LED spectrum before computing noise
# -------------------------------------------------
# Use a normalized Gaussian approximation to a coupled LED source.
# The LED grid also sets the integration grid. Refine both wavelength
# and spatial sampling before drawing design conclusions. No adjoint
# factors are needed for this readout.

grid = np.arange(810, 891, 5) * u.nm
led = rt.models.spectrum.Gaussian(wavelengths=grid, center=850 * u.nm, fwhm=30 * u.nm, optical_power=2 * u.mW)
launch = rt.SurfaceSource.fiber_on_face(sample=sample, face="z_min", coordinates=(-2, 0) * u.mm, core_diameter=1 * u.mm, spectrum=led, coupling_efficiency=0.5)
measurement = rt.Simulation(medium=sample, mesh=mesh, solver=rt.P1(boundaries=boundaries), source=launch, detectors=detectors).run()
diode = rt.Photodiode(
    responsivity=rt.DetectorResponsivity(wavelengths=[810, 890] * u.nm, responsivity=[0.48, 0.54] * u.A / u.W),
    optical_filter=rt.OpticalFilter(wavelengths=[810, 840, 860, 890] * u.nm, transmission=[0, 0.9, 0.9, 0]),
    dark_current=1 * u.nA,
    noise_density=2 * u.pA / u.Hz**0.5,
    bandwidth=100 * u.Hz,
    saturation_current=10 * u.uA,
)
for name, detector in measurement.detectors.items():
    reading = diode.read(measurement=detector)
    print(f"{name} · signal {reading.photocurrent.to('nA'):.3f~P}, RMS noise {reading.noise.to('pA'):.2f~P}, SNR {reading.snr:.1f}")
