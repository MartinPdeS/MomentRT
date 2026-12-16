From a matrix solve to a sensitivity banana
===========================================

A bright region in a fluence plot receives a lot of light. How much does
that region affect a particular detector? Answering this requires a second
field that measures the detector's response to a local change. The same
field helps decide where to spend extra mesh resolution.

Which work can the solver reuse?
--------------------------------

For linear tetrahedra, write the :doc:`finite P1 system <../finite_element>`
as :math:`Au=b`. Let :math:`K_e,M_e` denote local gradient and mass
matrices and :math:`B_f` the boundary mass matrix. With local contributions
scattered to global node indices,

.. math::

   A=\sum_e(D_e K_e+\mu_{a,e} M_e)+\sum_f\beta_f B_f,\qquad
   D_e=\frac{1}{3(\mu_{a,e}+\mu'_{s,e})}.

Here :math:`\beta_f` is the Robin leakage coefficient. The field has units
W m⁻², the matrix has units m² and the load has units W. The assembled
operator is symmetric. For any nodal vector representing a field :math:`w`,

.. math::

   w^TAw=\int_V(D|\nabla w|^2+\mu_a w^2)\,dV+
            \int_{\partial V}\beta w^2\,dS.

Positive diffusion and nonnegative absorption and leakage give a
nonnegative quadratic form. Absorption or leakage must also constrain
constant fields on each connected component to obtain positive
definiteness. This is the basis for using conjugate gradients (CG).

.. list-table:: What changes between solves?
   :header-rows: 1
   :widths: 28 34 38

   * - Experiment
     - Reusable work
     - Work to repeat
   * - Move the source at fixed wavelength and material
     - Operator and solver setup
     - Sample each footprint and solve for the new load.
   * - Move the detector
     - Forward field and retained solver
     - Sample the aperture and solve its adjoint for derivatives.
   * - Sweep wavelengths on a fixed mesh
     - Geometry, connectivity and assembly plan
     - Update coefficients and numerical factors. CG can start from the preceding solution.
   * - Refine the mesh
     - Physical inputs
     - Rebuild geometry, labels and operators. Resample all contacts.

LU is the default direct solver. LDLᵀ exploits symmetry and can reuse
symbolic analysis when only entries change. Retaining adjoints keeps
separate solver state so a later wavelength cannot overwrite the earlier
one. ``workers`` limits native assembly parallelism.

Assembled CG can use diagonal scaling (Jacobi), an incomplete Cholesky
factor or algebraic multigrid (AMG). These change how CG approaches the
solution. The targeted equation stays the same. ``auto`` currently
selects CG. Matrix-free CG instead applies local element contributions
to a vector without storing the global sparse matrix. It has no
preconditioner here, so lower storage can cost extra iterations.

For a real comparison, run ``python tools/benchmark_transport.py``.
Compare detector power on the **same mesh** against LU, then compare
powers across meshes. The first experiment probes algebraic error. The
second includes geometry and quadrature error. A small relative residual
:math:`\|Au-b\|_2/\|b\|_2` can coexist with a poorly sampled detector.

Why solve the transpose?
------------------------

With fixed detector position, angular acceptance and boundary conditions,
write collected power as :math:`P=c^Tu-p_0`. The vector :math:`c` includes
the detector aperture weights and leakage. The term :math:`p_0` accounts for
incident illumination on that face. Hold source and detector fixed and
differentiate with respect to a coefficient :math:`q_e` in element :math:`e`.

.. math::

   A\,\partial_{q_e}u &= -(\partial_{q_e}A)u,\\
   A^Tz &= c,\\
   \partial_{q_e}P &= -z^T(\partial_{q_e}A)u.

One adjoint solve supplies derivatives for all tetrahedra. Symmetry allows
reuse of the forward solver. The adjoint :math:`z` is dimensionless.
Changing the source, acceptance or a boundary coefficient may introduce
additional derivatives of the load or measurement rule.

Both absorption and reduced scattering change diffusion by
:math:`\partial D/\partial q=-3D^2`. Only absorption also changes the
mass term. Define :math:`V_e` as tetrahedron volume. The two derivatives
returned in W m are

.. math::

   G_{s,e} &= 3D_e^2 V_e\,\nabla u_e\cdot\nabla z_e,\\
   G_{a,e} &= G_{s,e}-z_e^TM_eu_e,\qquad
   M_e=\frac{V_e}{20}(I+\mathbf 1\mathbf 1^T).

The mass term is the integral of forward fluence times detector
importance. Its spatial concentration gives the familiar banana.
The gradient term can change sign, especially close to a contact.
Using only the product of the fields would omit this contribution.
Compare the :doc:`three-dimensional banana <../gallery/inverse_problems/adjoint_banana>`
with the :doc:`moving absorber <../gallery/inverse_problems/banana_absorber>`.

From a derivative to a depth profile
------------------------------------

For positive baseline power the signed relative loss weight is
:math:`w_e=-G_e/P` in metres. A uniform small coefficient increase
:math:`\Delta q` over a region gives
:math:`-\Delta P/P\simeq\Delta q\sum_{e\in R}w_e`.
For example, a summed weight of 2 mm and an increment of 0.001 mm⁻¹
predict a 0.2% loss. A negative weight predicts an increase.

``density`` bins tetrahedra into Cartesian cells and divides the sum of
weights by the sum of volumes. The result is in m⁻². This prevents a
cell from appearing less important merely because it was subdivided.
``depth_profile`` integrates the density over each depth slab, returning
metres. Its cumulative form sums from the low-z face. A signed cumulative
curve can decrease. Its last sample must agree with the whole-domain
sum of region weights.

For two detectors :math:`i,j` define an element density
:math:`d_{i,e}=w_{i,e}/V_e`. ``spatial_metrics`` evaluates

.. math::

   C_{ij}&=\frac{\sum_e V_e d_{i,e}d_{j,e}}
    {\sqrt{\sum_e V_e d_{i,e}^2}\sqrt{\sum_e V_e d_{j,e}^2}},\\
   V_{\mathrm{eff},i}&=\frac{(\sum_e V_e|d_{i,e}|)^2}
                                  {\sum_e V_e d_{i,e}^2}.

Identical nonzero maps give overlap one. Opposite signs can give negative
overlap. A constant density confined to a volume gives that exact volume
as its effective volume. Scaling the map leaves both metrics unchanged.
Compare actual powers and noise before choosing between detectors.

Refining for a specific detector
--------------------------------

For a fixed discrete operator the exact algebraic output error equals
:math:`z^T(b-A\tilde u)` for an approximate solution :math:`\tilde u`.
After a good linear solve that residual is tiny even on a coarse mesh.
For mesh refinement, ``run_adaptive`` uses local finite-element residual
indicators for both fields. Marking uses facet-averaged loads. Each new
solve samples the contact geometry again at quadrature points.

Let :math:`\eta_e^{u},\eta_e^{z}` be the two nonnegative indicators.
Rank elements by :math:`r_e=\eta_e^{u}\eta_e^{z}` and mark the smallest
leading set :math:`S` reaching the requested fraction :math:`\theta`,

.. math::

   \sum_{e\in S}r_e\ge\theta\sum_e r_e.

Thus ``fraction=0.5`` targets half the total weight, which can occupy far
fewer than half the cells. This product is a marking heuristic. It gives
no certified error bound.

For two consecutive refinements the scan requires
:math:`|P_k-P_{k-1}|/P_k\le` ``tolerance`` and both sampled area errors
:math:`|A_\mathrm{sampled}/A_\mathrm{geometric}-1|` within
``area_tolerance``. A run that exhausts its budget still returns its last
solution. Check ``converged``, examine the history, and compare with
:doc:`independent mesh sequences <../convergence>`. An inclusion missed
on every starting element may generate no signal to drive refinement.
