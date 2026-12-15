MomentRT
========

.. image:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/HEAD/docs/images/logo-light.svg#gh-light-mode-only
   :alt: MomentRT logo
   :width: 100%

.. image:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/HEAD/docs/images/logo-dark.svg#gh-dark-mode-only
   :alt: MomentRT logo
   :width: 100%

.. list-table::
   :width: 100%
   :widths: 35 65
   :header-rows: 1

   * - Badge
     - Status
   * - Python versions
     - |mps-python|
   * - Documentation
     - |mps-docs|
   * - Tests
     - |mps-ci| |mps-coverage|
   * - PyPI
     - |mps-pypi| |mps-downloads|
   * - Conda
     - |mps-conda| |mps-conda-downloads| |mps-conda-release|

Python tools for deterministic light transport in scattering media using diffusion and spherical-harmonic finite-element models.

Model diffuse fluence in scattering materials and the power collected by a contact
sensor. The layered-skin example uses coefficients from one ex vivo dataset near 850
nm. Its P1 and detector approximations need independent validation for each intended
sensor.

See the `usage guide <https://github.com/MartinPdeS/MomentRT/blob/HEAD/USAGE.rst>`__ for further examples and implementation details.

Installation
------------

Requires Python ``>=3.11``.

.. code-block:: console

   $ python -m pip install MomentRT

Install from the ``martinpdes`` Conda channel:

.. code-block:: console

   $ conda install -c martinpdes momentrt

For an editable source installation:

.. code-block:: console

   $ git clone https://github.com/MartinPdeS/MomentRT.git
   $ cd MomentRT
   $ python -m pip install -e .

Model a contact sensor on layered skin
--------------------------------------

.. code-block:: python

   import MomentRT as rt
   from MomentRT.models.skin import ShimojoThreeLayer850nm

   ureg = rt.ureg

   sample = ShimojoThreeLayer850nm(
       origin=(-3, -3, 0) * ureg.mm,
       size=(6, 6, 4) * ureg.mm,
   )

   source = rt.SurfaceSource.on_face(
       sample=sample,
       face="z_min",
       coordinates={"x": -1 * ureg.mm, "y": 0 * ureg.mm},
       radius=0.8 * ureg.mm,
       wavelength=850 * ureg.nm,
       optical_power=1 * ureg.mW,
   )

   detector = rt.SurfaceDetector.full_hemisphere_on_face(
       sample=sample,
       face="z_min",
       coordinates={"x": 1 * ureg.mm, "y": 0 * ureg.mm},
       radius=0.8 * ureg.mm,
   )

   mesh = rt.TetrahedralMesh.from_sample(
       sample=sample,
       resolution=0.4 * ureg.mm,
   )
   mesh.refine_near(
       objects=[source, detector],
       resolution=0.2 * ureg.mm,
       distance=0.3 * ureg.mm,
   )

   solver = rt.P1(
       boundaries=rt.Boundaries.uniform(
           condition=rt.RobinBoundary(effective_reflectance=0),
       ),
   )
   simulation = rt.Simulation(
       medium=sample,
       source=source,
       mesh=mesh,
       solver=solver,
       detectors={"contact": detector},
   )

   result = simulation.run()
   measurement = result.detectors["contact"]

   print(f"Collected power: {measurement.collected_power.to('uW'):~P}")

.. figure:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/HEAD/docs/images/readme-skin-fluence.png

   Simulated fluence in the layered-skin contact-sensor model.

Documentation
-------------

Use the `MomentRT documentation <https://martinpdes.github.io/MomentRT/docs/latest/>`__ to work through
examples and look up the inputs and return values of individual functions.

Check the setup
---------------

Before a run, inspect the solver assumptions and sampled contact areas.

.. code-block:: python

   print(simulation.validate().summary())

Inspect the solution
--------------------

After a run, review the detector measurements, energy balance, and diagnostics.

.. code-block:: python

   print(result.summary())

Citation
--------

Cite the version used in your calculations with the `software citation metadata <https://github.com/MartinPdeS/MomentRT/blob/HEAD/CITATION.cff>`__.

Contributing
------------

Bug reports, worked examples, and documentation corrections are welcome.
To set up a development checkout and run the tests, follow the `contributing guide <https://github.com/MartinPdeS/MomentRT/blob/HEAD/CONTRIBUTING.rst>`__.

Contact
-------

For questions, contact `Martin Poinsinet de Sivry-Houle <mailto:martin.poinsinet.de.sivry@gmail.com?subject=MomentRT>`__.

License
-------

MomentRT is licensed under `MIT <https://github.com/MartinPdeS/MomentRT/blob/HEAD/LICENSE>`__.

.. |mps-python| image:: https://img.shields.io/pypi/pyversions/momentrt.svg
   :alt: Supported Python versions
   :target: https://pypi.org/project/momentrt/

.. |mps-pypi| image:: https://img.shields.io/pypi/v/momentrt.svg
   :alt: PyPI version
   :target: https://pypi.org/project/momentrt/

.. |mps-downloads| image:: https://img.shields.io/pypi/dm/momentrt.svg
   :alt: Monthly PyPI downloads
   :target: https://pypistats.org/packages/momentrt

.. |mps-docs| image:: https://github.com/MartinPdeS/MomentRT/actions/workflows/deploy_documentation.yml/badge.svg
   :alt: Documentation
   :target: https://martinpdes.github.io/MomentRT/docs/latest/

.. |mps-ci| image:: https://github.com/MartinPdeS/MomentRT/actions/workflows/tests.yml/badge.svg
   :alt: Tests
   :target: https://github.com/MartinPdeS/MomentRT/actions/workflows/tests.yml

.. |mps-coverage| image:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/python-coverage-comment-action-data/badge.svg
   :alt: Test coverage
   :target: https://htmlpreview.github.io/?https://github.com/MartinPdeS/MomentRT/blob/python-coverage-comment-action-data/htmlcov/index.html

.. |mps-conda| image:: https://anaconda.org/martinpdes/momentrt/badges/version.svg
   :alt: Anaconda version
   :target: https://anaconda.org/martinpdes/momentrt

.. |mps-conda-downloads| image:: https://anaconda.org/martinpdes/momentrt/badges/downloads.svg
   :alt: Anaconda downloads
   :target: https://anaconda.org/martinpdes/momentrt

.. |mps-conda-release| image:: https://anaconda.org/martinpdes/momentrt/badges/latest_release_relative_date.svg
   :alt: Latest Anaconda release
   :target: https://anaconda.org/martinpdes/momentrt
