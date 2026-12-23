Modulation, angular order and refracting interfaces
===================================================

These extensions answer different experimental questions. A modulated
source gives a phase delay. Angular moments represent directional structure.
An index jump changes how two media exchange light. MomentRT implements
each extension in a separate solver. For example, ``FrequencyDomainP1``
assumes a common refractive index even when absorption varies by layer.

What phase measures
-------------------

Write the physical signal as :math:`\mathrm{Re}\{\hat P e^{i\omega t}\}`
with :math:`\omega=2\pi f`. A delayed copy of the input has phase
:math:`-\omega\tau` modulo :math:`2\pi`. A measured phase alone cannot
resolve delays separated by whole modulation periods. In a scattering
medium many path lengths contribute to the same phasor.

Substitute the harmonic fields into the :doc:`time-dependent P1 equations
<../time_dependent>`. With energy speed :math:`v`, define
:math:`s=i\omega/v` in inverse metres. Away from the illuminated boundary,

.. math::

   \nabla\cdot\hat{\mathbf J}+(\mu_a+s)\hat\Phi &= 0,\\
   (\mu_a+\mu_s'+s)\hat{\mathbf J} &= -\tfrac13\nabla\hat\Phi.

Eliminating current gives a complex diffusion coefficient and scalar equation

.. math::

   D_\omega=\frac{1}{3(\mu_a+\mu_s'+s)},\qquad
   -\nabla\cdot(D_\omega\nabla\hat\Phi)+(\mu_a+s)\hat\Phi=0.

The shift in the denominator retains current relaxation. Dropping it would
make current respond instantaneously to the fluence gradient. At zero
frequency both shifts vanish, so the same mesh and boundary loads should
reproduce steady P1. The Robin term is unchanged because the boundary model
stores no energy.

The balance diagnostic integrates the first equation. With the incident
power already coupled into the medium, the following difference has units W.

.. math::

   B=\hat P_\mathrm{in}-\sum_f\hat P_{\mathrm{escape},f}
     -\int_V\mu_a\hat\Phi\,dV-s\int_V\hat\Phi\,dV.

Both real and imaginary parts should be small relative to the drive.
Summing magnitudes would discard phase cancellation. In the
:doc:`worked example <../advanced>`, 100 MHz and
:math:`v=2\times10^8` m/s give :math:`s=i\pi` m⁻¹. On the specified grid
the receiver gives about 18.57 µW at −0.0109 rad. These values check the
sign and unit conventions on that grid. The example also shows why the
aperture still needs refinement.

Differentiating a phasor
~~~~~~~~~~~~~~~~~~~~~~~~

For a fixed optical drive and collection geometry let
:math:`A u=b` and :math:`\hat P=c^Tu-p_0`. Here :math:`p_0` subtracts the
direct incident term on an illuminated detector face. A real parameter
change gives :math:`A\,du=-(dA)u`. Solving :math:`A^Tz=c` once gives

.. math::

   d\hat P=-z^T(dA)u,\qquad
   d|\hat P|=\frac{\mathrm{Re}(\overline{\hat P}\,d\hat P)}{|\hat P|},
   \qquad d\arg\hat P=\mathrm{Im}(d\hat P/\hat P).

The power derivative is complex linear in the field increment, hence the
ordinary transpose. Complex symmetry lets the solver reuse the forward
factorization. Conjugation enters when differentiating the magnitude.
Both amplitude and phase formulas above require a nonzero signal.
``absorption_derivative[name]`` gives W m per tetrahedron. Sum over the
perturbed elements before converting the complex change to magnitude or
phase. The regression tests check a slab solution, the DC limit and a
centered absorption perturbation.

How many angular unknowns?
--------------------------

For odd :math:`N=2k+1`, ``PN`` extends the :doc:`P3 construction <../p3>`
to every spherical harmonic through degree :math:`N`. A degree :math:`l`
contributes :math:`2l+1` harmonics. The collision rate in inverse length is

.. math::

   \sigma_l=\mu_a+\mu_s'\frac{1-g_l}{1-g_1}.

Here :math:`g_l` is the Legendre moment of the normalized scattering law.
For Henyey–Greenstein the ratio is :math:`1+g+\cdots+g^{l-1}` for
:math:`l\ge1`. This sum avoids cancellation near :math:`g=1`. Two phase
functions with the same first moment can have different high-order rates.

Streaming couples opposite parities. If :math:`A_i` maps even harmonics
to odd ones along direction :math:`i`, elimination gives the spatial
coupling :math:`A_i^T\Sigma_o^{-1}A_j`, where :math:`\Sigma_o` contains
the odd collision rates. Only even coefficients enter the global solve.

.. list-table:: Scalar unknowns per mesh node after elimination
   :header-rows: 1

   * - Order
     - Full PN
     - Simplified SPN
   * - 1
     - 1
     - 1
   * - 3
     - 6
     - 2
   * - 5
     - 15
     - 3
   * - 7
     - 28
     - 4

The full count is :math:`\sum_{j=0}^k(4j+1)=(k+1)(2k+1)`.
``SPN`` retains one scalar for each even Legendre degree and applies
the one-dimensional streaming coupling along each Cartesian axis.
It loses directional information in exchange for smaller blocks.
See :doc:`../sp3` for the order-three case. Full PN requires matched
Robin faces. SPN also allows reflecting walls. Both assume diffuse
illumination and Lambertian detector acceptance.

For a quick independent check, let scattering tend to zero in a slab of
absorption optical thickness one. A ray with direction cosine :math:`m`
travels a distance proportional to :math:`1/m`. Weighting isotropic
incident radiance by projected area gives transmitted fraction

.. math::

   T=2\int_0^1 m \exp(-1/m)\,dm \simeq 0.219384.

With reflecting sides and 65 depth nodes the test gives 0.219202 for SP5
and 0.219907 for SP7. The error changes sign. Check spatial resolution
and order independently before interpreting such differences.

How an index jump changes the field
-----------------------------------

``InterfaceStack`` handles parallel, lossless layers. Conservation of
:math:`p=n\sin\theta` across interfaces fixes all ray angles. A ray cannot
propagate if :math:`p` exceeds any layer index. For a single interface
between indices :math:`n_1,n_2`, write :math:`m_i=\cos\theta_i`. The
power reflectances for the two linear polarizations are

.. math::

   R_s=\left(\frac{n_1m_1-n_2m_2}{n_1m_1+n_2m_2}\right)^2,\quad
   R_p=\left(\frac{n_2m_1-n_1m_2}{n_2m_1+n_1m_2}\right)^2.

Summing repeated incoherent reflections between two interfaces yields
:math:`T=(1-R_1)(1-R_2)/(1-R_1R_2)`. Rearrangement gives an additive
rule for any number of interfaces, applied separately to each polarization.

.. math::

   T_q=\left(1+\sum_j \frac{R_{q,j}}{1-R_{q,j}}\right)^{-1},
   \qquad F=2\int_{m_\mathrm{min}}^1 \frac{T_s+T_p}{2}\,m\,dm.

For a normal fiber set :math:`p_{\max}=\min(\mathrm{NA},\min_j n_j)`
and :math:`m_\mathrm{min}=\sqrt{1-(p_{\max}/n_\mathrm{in})^2}`.
With identical indices this gives :math:`F=(p_{\max}/n_\mathrm{in})^2`.
Use this fraction once when budgeting coupling. ``boundary()`` uses the
whole exit hemisphere and sets effective reflectance to :math:`1-F`.
Gap thickness, absorption, lateral walk-off and coherent films lie outside
this model.

Internal interfaces require two traces
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Let positive current :math:`J` point from medium 1 to 2. P1 gives
incident partial currents :math:`\Phi_1/4+J/2` and
:math:`\Phi_2/4-J/2` on opposite sides. With hemispherical transmittances
:math:`F_{12},F_{21}`, subtract the transmitted currents and set their
difference equal to :math:`J`. Collecting terms gives

.. math::

   F_{12}\Phi_1-F_{21}\Phi_2=2(2-F_{12}-F_{21})J.

Equal indices enforce continuity of fluence. At unequal indices even
zero net flow can require different fluences. ``InterfaceP1`` splits
vertex values by adjacent index and contributes equal and opposite currents
to the two weak equations. It shares vertices for identical indices.
Nearly identical indices make the current formula ill-conditioned.

Use an interface-aligned mesh and read ``diagnostics["element_fluence"]``
for the four values on each tetrahedron. Averaging the traces for the
nodal display hides the physical jump. The planar regression propagates
fluence and current analytically through each layer using the same
interface law. This checks its discretization. The diffuse closure still
needs independent validation for a particular instrument.
