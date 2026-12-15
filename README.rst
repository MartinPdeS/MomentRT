MomentRT
========

.. image:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/HEAD/docs/images/logo-light.svg#gh-light-mode-only
   :alt: MomentRT logo
   :width: 100%

.. image:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/HEAD/docs/images/logo-dark.svg#gh-dark-mode-only
   :alt: MomentRT logo
   :width: 100%

Python tools for deterministic light transport in scattering media using diffusion and spherical-harmonic finite-element models.

|mps-pypi| |mps-downloads| |mps-pypi-release|

|mps-conda| |mps-conda-downloads| |mps-conda-release|

Model diffuse fluence in scattering materials and the power collected by a contact
sensor. The layered-skin example uses coefficients from one ex vivo dataset near 850
nm. Its P1 and detector approximations need independent validation for each intended
sensor.

See the `usage guide <https://github.com/MartinPdeS/MomentRT/blob/HEAD/USAGE.rst>`__ for further examples and implementation details.

|mps-docs| |mps-python|

Installation
------------

Requires Python ``>=3.11``.

**PyPI**

.. code-block:: bash

   python -m pip install MomentRT

**Conda · martinpdes channel**

.. code-block:: bash

   conda install -c martinpdes momentrt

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

`View the example source <https://github.com/MartinPdeS/MomentRT/blob/HEAD/docs/quickstart.py>`__.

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

|mps-ci| |mps-coverage|

For an editable source installation:

.. code-block:: bash

   git clone https://github.com/MartinPdeS/MomentRT.git
   cd MomentRT
   python -m pip install -e .

For development setup, tests, and pull requests, see the `contributing guide <https://github.com/MartinPdeS/MomentRT/blob/HEAD/CONTRIBUTING.rst>`__.

Contact
-------

For questions, contact `Martin Poinsinet de Sivry-Houle <mailto:martin.poinsinet.de.sivry@gmail.com?subject=MomentRT>`__.

License
-------

MomentRT is licensed under `MIT <https://github.com/MartinPdeS/MomentRT/blob/HEAD/LICENSE>`__.

.. |mps-python| image:: https://img.shields.io/pypi/pyversions/momentrt.svg?style=flat&labelColor=282D35&logoColor=white&label=Python&logo=python&color=505E70
   :height: 22px
   :alt: Supported Python versions
   :target: https://pypi.org/project/momentrt/

.. |mps-pypi| image:: https://img.shields.io/pypi/v/momentrt.svg?style=flat&labelColor=282D35&logoColor=white&label=PyPI&logo=pypi&color=23679C
   :width: 110px
   :height: 22px
   :alt: PyPI version
   :target: https://pypi.org/project/momentrt/

.. |mps-downloads| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpepy.tech%2Fbadge%2Fmomentrt&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=23679C
   :width: 165px
   :height: 22px
   :alt: Total PyPI downloads
   :target: https://pepy.tech/projects/momentrt

.. |mps-pypi-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fpypi.org%2Frss%2Fproject%2Fmomentrt%2Freleases.xml&query=substring%28%2Frss%2Fchannel%2Fitem%5B1%5D%2FpubDate%2C+6%2C+11%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=pypi&color=23679C
   :width: 167px
   :height: 22px
   :alt: Latest PyPI release date
   :target: https://pypi.org/project/momentrt/#history

.. |mps-docs| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/MomentRT/deploy_documentation.yml?style=flat&labelColor=282D35&logoColor=white&label=Docs&logo=readthedocs
   :height: 22px
   :alt: Documentation
   :target: https://martinpdes.github.io/MomentRT/docs/latest/

.. |mps-ci| image:: https://img.shields.io/github/actions/workflow/status/MartinPdeS/MomentRT/tests.yml?style=flat&labelColor=282D35&logoColor=white&label=Tests&logo=githubactions
   :height: 22px
   :alt: Tests
   :target: https://github.com/MartinPdeS/MomentRT/actions/workflows/tests.yml

.. |mps-coverage| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fraw.githubusercontent.com%2FMartinPdeS%2FMomentRT%2Fpython-coverage-comment-action-data%2Fbadge.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Coverage&logo=codecov&color=505E70
   :height: 22px
   :alt: Test coverage
   :target: https://htmlpreview.github.io/?https://github.com/MartinPdeS/MomentRT/blob/python-coverage-comment-action-data/htmlcov/index.html

.. |mps-conda| image:: https://img.shields.io/conda/vn/martinpdes/momentrt?style=flat&labelColor=282D35&logoColor=white&label=Conda&logo=anaconda&color=286A50
   :width: 110px
   :height: 22px
   :alt: Conda version
   :target: https://anaconda.org/martinpdes/momentrt

.. |mps-conda-downloads| image:: https://img.shields.io/conda/dn/martinpdes/momentrt?style=flat&labelColor=282D35&logoColor=white&label=Total+downloads&logo=simpleanalytics&color=286A50
   :width: 165px
   :height: 22px
   :alt: Total Conda downloads
   :target: https://anaconda.org/martinpdes/momentrt

.. |mps-conda-release| image:: https://img.shields.io/badge/dynamic/xml?url=https%3A%2F%2Fanaconda.org%2Fmartinpdes%2Fmomentrt%2Fbadges%2Flatest_release_date.svg&query=%28%2F%2F%2A%5Blocal-name%28%29%3D%27text%27%5D%29%5Blast%28%29%5D%2Ftext%28%29&style=flat&labelColor=282D35&logoColor=white&label=Released&logo=anaconda&color=286A50
   :width: 167px
   :height: 22px
   :alt: Latest Conda release date
   :target: https://anaconda.org/martinpdes/momentrt
