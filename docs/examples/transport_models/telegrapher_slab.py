r"""
Solve the telegrapher equation in a modulated slab
==================================================

How far behind the source does the fluence oscillation arrive at the exit?
Illuminate a homogeneous slab with a diffuse current proportional to
:math:`1-\cos(\omega t)`. Compare the time-domain P1 finite-element solution
with the closed-form periodic solution of the :doc:`/time_dependent` equation.
Reflecting lateral walls and uniform illumination give a one-dimensional
reference with the same boundary conditions as the three-dimensional mesh.
"""

from __future__ import annotations
import matplotlib.pyplot as plt
import numpy as np
import MomentRT

# %%
# Drive the slab until the startup transient has decayed
# ------------------------------------------------------
# The slab starts dark. The mean incident power is 1 mW, and the modulation
# period is 100 ps. Both end faces use a matched-index partial-current
# boundary. The optical coefficients and energy speed are illustrative.
unit = MomentRT.ureg
size = np.array([2.0, 2.0, 2.0]) * unit.mm
period = 100 * unit.ps
energy_speed = 0.2 * unit.mm / unit.ps
absorption = 0.02 / unit.mm
reduced_scattering = 1.0 / unit.mm
mean_power = 1 * unit.mW
times = np.arange(601) * unit.ps
phase = 2 * np.pi * (times / period).to("").magnitude

slab = MomentRT.StructuredMedium(origin=np.zeros(3) * unit.mm, size=size)
slab.add_background(
    material=MomentRT.Material(
        absorption=absorption,
        reduced_scattering=reduced_scattering,
        refractive_index=1.0,
        phase_function=MomentRT.Isotropic(),
    )
)
mesh = MomentRT.CartesianMesh.from_sample(sample=slab, shape=(3, 3, 33))
boundaries = {face: MomentRT.ReflectingBoundary() for face in MomentRT.boundary.FACES}
for face in ("z_min", "z_max"):
    boundaries[face] = MomentRT.RobinBoundary(effective_reflectance=0)

simulation = MomentRT.Simulation(
    medium=slab,
    mesh=mesh,
    source=MomentRT.UniformSurfaceSource(
        face="z_min", wavelength=850 * unit.nm, optical_power=mean_power
    ),
    solver=MomentRT.TransientP1(
        boundaries=boundaries,
        times=times,
        power_profile=1 - np.cos(phase),
        energy_speed=energy_speed,
    ),
)
result = simulation.run()
fluence = np.array(
    [
        frame.fluence.values.to("mW/mm^2").magnitude.mean(axis=(0, 1))
        for frame in result.frames
    ]
)

# %%
# Construct the periodic slab solution
# ------------------------------------
# With the :math:`e^{i\omega t}` convention the fluence amplitude obeys
# :math:`\widehat\Phi''=k^2\widehat\Phi`, with
# :math:`D_\omega=[3(\mu_a+\mu_s'+i\omega/v)]^{-1}` and
# :math:`k^2=(\mu_a+i\omega/v)/D_\omega`.
# At the entrance, :math:`-D_\omega\widehat\Phi'(0)+\beta\widehat\Phi(0)=2I`;
# at the exit, :math:`D_\omega\widehat\Phi'(L)+\beta\widehat\Phi(L)=0`.
# Here :math:`I` is the incident irradiance and :math:`\beta=1/2`.
# Evaluate the solution at zero frequency for the mean and at the drive
# frequency for the modulation. All numerical lengths below are in mm.

depth = np.unique(mesh.points.to("mm").magnitude[:, 2])
thickness = size[2].to("mm").magnitude
irradiance = (mean_power / (size[0] * size[1])).to("mW/mm^2").magnitude
beta = 0.5
responses = []
for omega in (0 / period, 2 * np.pi / period):
    # omega/v has the same inverse-length units as the optical coefficients.
    frequency_term = (omega / energy_speed).to("1/mm").magnitude
    diffusion = 1 / (
        3
        * ((absorption + reduced_scattering).to("1/mm").magnitude + 1j * frequency_term)
    )
    wave_number = np.sqrt(
        (absorption.to("1/mm").magnitude + 1j * frequency_term) / diffusion
    )
    admittance = diffusion * wave_number
    denominator = 2 * beta * np.cosh(wave_number * thickness) + (
        admittance + beta**2 / admittance
    ) * np.sinh(wave_number * thickness)
    shape = np.cosh(wave_number * (thickness - depth)) + beta / admittance * np.sinh(
        wave_number * (thickness - depth)
    )
    responses.append(2 * irradiance * shape / denominator)
steady, harmonic = responses

# %%
# Read the exit trace and the phase delay through the slab
# --------------------------------------------------------
# Plot the last two periods, when the periodic reference applies. Extract the
# numerical harmonic from one complete period, excluding the repeated endpoint.
# Delay is relative to the incident modulation and is expressed in picoseconds.
time_ps = times.to("ps").magnitude
period_ps = period.to("ps").magnitude
trace = time_ps >= time_ps[-1] - 2 * period_ps
cycle = (time_ps >= time_ps[-1] - period_ps) & (time_ps < time_ps[-1])
numerical_harmonic = -2 * np.mean(
    fluence[cycle] * np.exp(-1j * phase[cycle, None]), axis=0
)
exit_reference = steady[-1].real - np.real(harmonic[-1] * np.exp(1j * phase[trace]))
phase_to_time = -period_ps / (2 * np.pi)
reference_delay = phase_to_time * np.unwrap(np.angle(harmonic))
numerical_delay = phase_to_time * np.unwrap(np.angle(numerical_harmonic))
print(
    f"Exit modulation delay: {numerical_delay[-1]:.2f} ps (FEM), {reference_delay[-1]:.2f} ps (analytical)"
)
print(
    f"Exit amplitude error: {abs(abs(numerical_harmonic[-1]) / abs(harmonic[-1]) - 1):.2%}"
)

figure, (signal, delay) = plt.subplots(1, 2, figsize=(9, 3.7), layout="constrained")
signal.plot(time_ps[trace], exit_reference, color="#215d73", label="Analytical")
signal.plot(
    time_ps[trace][::8],
    fluence[trace, -1][::8],
    "o",
    markersize=4,
    fillstyle="none",
    color="#b95127",
    label="Transient P1",
)
signal.set(
    xlabel="Time (ps)",
    ylabel="Exit fluence rate (mW/mm²)",
    title="Modulation at the exit",
)
figure.legend(*signal.get_legend_handles_labels(), loc="outside upper center", ncols=2, frameon=False)
delay.plot(depth, reference_delay, color="#215d73")
delay.plot(
    depth[::2],
    numerical_delay[::2],
    "o",
    markersize=4,
    fillstyle="none",
    color="#b95127",
)
delay.set(
    xlabel="Depth (mm)", ylabel="Phase delay (ps)", title="Delay relative to the source"
)
for axis in (signal, delay):
    axis.spines[["top", "right"]].set_visible(False)
    axis.grid(axis="y", alpha=0.2)
