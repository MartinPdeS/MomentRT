Which tissue changes can a sensor distinguish?
==============================================

A detector may respond strongly to oxygen saturation and just as strongly
to blood volume. A single power then leaves two possible explanations.
This chapter follows the units from an optical spectrum to a measurement
design and a spatial inverse problem.

Building a tissue spectrum
--------------------------

``SpectralTissue`` takes a wavelength grid between 400 and 1000 nm.
Let :math:`f_w,f_b` be water and blood volume fractions, :math:`s` oxygen
saturation, and :math:`C` hemoglobin concentration within blood in g/L.
The model combines the water coefficient and tabulated decadic molar
extinction coefficients :math:`\epsilon` as

.. math::

   \mu_a(\lambda)={}&f_w\mu_{a,w}(\lambda)\\
    &+ f_b\ln(10)\frac{C}{64500}
        [s\epsilon_{\mathrm{HbO_2}}(\lambda)+(1-s)\epsilon_{\mathrm{Hb}}(\lambda)]\\
    &+\sum_j a_j(\lambda).

Dividing by molar mass in g/mol gives mol/L. The factor :math:`\ln(10)`
converts base-ten attenuation to exponential attenuation. With extinction
in L mol⁻¹ cm⁻¹ the result is in cm⁻¹. Each extra contribution :math:`a_j`
already includes its concentration. Record the source of each extra
spectrum in ``provenance`` and inspect ``components`` to check for
double counting.

The tissue selection sets the reduced-scattering fit

.. math::

   \mu_s'(\lambda)=a\left(\frac{\lambda}{500\,\mathrm{nm}}\right)^{-b}.

For example, the muscle fit has :math:`a=13` cm⁻¹ and :math:`b=0.926`,
giving 1.3 mm⁻¹ at 500 nm. The coefficients come from
`Jacques (2013), Table 1 <https://omlc.org/news/dec14/Jacques_PMB2013/Jacques_PMB2013.pdf>`_.
Composition, index and anisotropy remain explicit inputs. Whole blood
requires a supplied scattering law. For the separate physiological
derivative workflow use :doc:`PerfusedDermis <../physiological_probe>`.

From derivatives to candidate channels
--------------------------------------

A channel can represent a wavelength, a contact separation or an aperture.
Let :math:`H_{ij}` be the predicted power change in channel :math:`i` for
one **specified step** :math:`\delta_j` of parameter :math:`j`. For a
negative log-power sensitivity :math:`L_{ij}=-\partial\log P_i/\partial p_j`,

.. math::

   H_{ij}=-P_i L_{ij}\delta_j,\qquad
   B_{ij}=H_{ij}/\sigma_i,\qquad F=B^TB.

``SensorOptimization.from_studies`` performs this conversion for one
perfused region. A step of 0.01 means one percentage point. With direct
construction pass ``jacobian`` as the step-scaled matrix :math:`H` in W.
Positive independent RMS errors :math:`\sigma_i` in W make :math:`B`
dimensionless. This weighting assumes independent Gaussian errors with
fixed variance. Correlated drift requires a separate covariance model.

For a fixed channel count the default objective maximizes
:math:`\log\det F=2\sum_j\log s_j(B)` using singular values of the
selected rows. A rank-deficient subset cannot separate all requested
parameters. If only column :math:`b` matters, collect the other columns in
:math:`N`. The score for ``target`` is

.. math::

   \|b-NN^+b\|_2=\min_a\|b-Na\|_2.

It measures the part of the target response that nuisance changes cannot
reproduce, in noise units. In the :doc:`worked example <../advanced>` the
rows are (1, 1), (2, 2) and (1, 0). The first two together give zero
independent target information. Pairing either with the third gives target
score one. The determinant criterion prefers the second and third because
the second gives stronger information about the nuisance parameter.
The search enumerates subsets and rejects more than a million combinations.

Recovering a hidden absorber
----------------------------

In the :doc:`four-site example <../gallery/inverse_problems/hidden_absorber>`,
four sources and four detectors give 16 measured powers. Each column of the
matrix represents a candidate cube. For tetrahedra assigned to group
:math:`j`, use the absolute power derivatives from :doc:`detector_math`,

.. math::

   G_{ij}=\sum_{e\in j}\frac{\partial P_i}{\partial\mu_{a,e}},\qquad
   P(x)=P_0+GSx.

The sum already includes element volumes. Multiplying by volume again
would make the answer mesh dependent. Labels start at zero and -1 fixes
a tetrahedron to the background. Every study must use the same element
ordering. Stack measurements by study and then by detector insertion order.
The diagonal matrix :math:`S` contains positive absorption scales in m⁻¹,
so the unknown :math:`x` is dimensionless and ``change`` returns :math:`Sx`.
For the linear model the solver subtracts the two large baseline powers
before adding the small perturbation to reduce cancellation.

Let :math:`W=\mathrm{diag}(1/\sigma_i)`, let :math:`y` be the measured
powers and let each row of :math:`E` subtract two neighboring group values.
The minimized objective is

.. math::

   \mathcal L(x)={}&\|W(P(x)-y)\|_2^2+\alpha\|x\|_2^2\\
   &+2\gamma\sum_k\left(\sqrt{(Ex)_k^2+\varepsilon^2}-\varepsilon\right),
   \qquad\varepsilon=10^{-4}.

* ``strength`` sets :math:`\alpha`. Increasing it shrinks changes toward
  zero, particularly in poorly observed directions.
* ``tv_strength`` sets :math:`\gamma`. Supply ``edges`` as pairs of group
  indices. Smoothed total variation penalizes small jumps quadratically
  and large ones approximately linearly. It operates on scaled increments.
* ``positive=True`` constrains the increments to be nonnegative. Leave it
  off when absorption may decrease.

Without graph or positivity constraints the linear solution satisfies

.. math::

   (B^TB+\alpha I)x=B^TW(y-P_0),\qquad B=WGS.

For nonlinear fits, ``model`` receives the physical increments and returns
updated powers and a physical Jacobian in W m. Gauss–Newton linearizes at
each accepted estimate. Levenberg–Marquardt adds diagonal damping to the
step equation. The solver reweights graph differences, projects bounded
trials and shortens steps until the objective decreases. Without a callback
all three methods use the fixed first-order model.

The example recovers about 1.9995 m⁻¹ at the site with a simulated 2 m⁻¹
increase. That comparison uses noiseless data, known depth, identical
meshes and shared P1 physics. To test a real design, inspect the rank
before penalties, the objective history and the channel residuals. Repeat
with perturbed optical properties, independent meshes and realistic noise.
Regularization can select a stable estimate even when the data alone
cannot identify it uniquely.
