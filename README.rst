MomentRT
========

.. image:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/HEAD/docs/images/logo-light.svg#gh-light-mode-only
   :alt: MomentRT logo
   :width: 360px

.. image:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/HEAD/docs/images/logo-dark.svg#gh-dark-mode-only
   :alt: MomentRT logo
   :width: 360px

|mps-pypi| |mps-downloads| |mps-pypi-release|

|mps-conda| |mps-conda-downloads| |mps-conda-release|

**How much light reaches a detector, and which part of the sample changes the signal?**

MomentRT solves light transport in scattering media with finite elements in Python.
Define the sample, source and detector in physical units. Choose P1 diffusion,
simplified P3 (SP3) or full P3, then inspect the field and the power collected
at each aperture.

.. image:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/HEAD/docs/images/readme-contact.png
   :alt: Three-layer skin with two surface contacts, a locally refined tetrahedral mesh and the resulting fluence rate
   :width: 100%

*One 850 nm simulation from geometry to fluence. The mesh view shows a subset
of edges. The asinh color scale brings out the weak tail of the field.*

`Documentation <https://martinpdes.github.io/MomentRT/docs/latest/>`__ · `Usage guide <https://github.com/MartinPdeS/MomentRT/blob/HEAD/USAGE.rst>`__ · `Python examples <https://github.com/MartinPdeS/MomentRT/tree/HEAD/docs/examples>`__ · `Interactive Studio <https://github.com/MartinPdeS/MomentRT-Studio>`__

|mps-docs| |mps-python|

Installation
------------

Requires Python ``>=3.12``.

**PyPI**

.. code-block:: bash

   python -m pip install MomentRT

**Conda · martinpdes channel**

.. code-block:: bash

   conda install -c martinpdes momentrt

How much of 1 mW comes back?
----------------------------

Place a source and a detector 2 mm apart on the same surface of a three-layer
skin model. Both have a radius of 0.8 mm. Positive z points into the sample.
Refine the mesh near both disks to resolve their footprints.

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

`View the example source <https://github.com/MartinPdeS/MomentRT/blob/HEAD/docs/quickstart.py>`__.

Read the power balance
----------------------

The example run collected **12.67 µW**, about **1.27%** of the injected power.
Of the original 1 mW, about 306 µW was absorbed and 694 µW escaped.
The detector collects part of that escaping light. Adding its reading again
would double-count it.

.. code-block:: python

   print(simulation.validate().summary())
   print(result.summary())

The sampled disk areas in this run were about 2.1% larger than their geometric
areas. A few nodes in the weak tail had negative fluence. Refine the mesh and
compare detector readings before interpreting small changes. Energy balance
alone cannot establish convergence or validate P1. The skin coefficients
come from one ex vivo dataset.

Where does absorption matter most?
----------------------------------

Move the contacts to **6 mm separation** and solve the P1 adjoint for the
detector. The map shows where a small increase in absorption would most
reduce its signal. Halfway between these contacts, the peak in the central
strip lies **1.25 mm below the surface**.

.. image:: https://raw.githubusercontent.com/MartinPdeS/MomentRT/HEAD/docs/images/readme-sensitivity.png
   :alt: Absorption sensitivity at 850 nm with a curved ridge reaching 1.25 mm into the dermis midway between the contacts
   :width: 100%

The dots follow the local peak of sensitivity. They do not trace photon paths.
`Run the adjoint example <https://github.com/MartinPdeS/MomentRT/blob/HEAD/docs/examples/inverse_problems/adjoint_banana.py>`__
to see how the element derivatives become a depth map.

Choose an experiment
--------------------

.. list-table::
   :header-rows: 1

   * - Question
     - Executable example
   * - How does the angular approximation affect a probe?
     - `Compare P1, SP3 and P3 <https://github.com/MartinPdeS/MomentRT/blob/HEAD/docs/examples/transport_models/compare_p3.py>`__
   * - What reaches the detector after a pulse?
     - `Time-dependent P1 <https://github.com/MartinPdeS/MomentRT/blob/HEAD/docs/examples/transport_models/transient_p1.py>`__
   * - How does detector responsivity weight a spectrum?
     - `Broadband detection <https://github.com/MartinPdeS/MomentRT/blob/HEAD/docs/examples/spectral/broadband_detector.py>`__
   * - Can four illuminations locate a buried absorber?
     - `Recover absorption from 16 readings <https://github.com/MartinPdeS/MomentRT/blob/HEAD/docs/examples/inverse_problems/hidden_absorber.py>`__

       `Choose robust detector channels and fit a measured change <https://github.com/MartinPdeS/MomentRT/blob/HEAD/docs/examples/inverse_problems/robust_detector_design.py>`__

Explore the model in a browser
------------------------------

`MomentRT Studio <https://github.com/MartinPdeS/MomentRT-Studio>`__ is the local
graphical editor. Move contacts in 3D, inspect cross-sections and export a
Python script to continue your experiment here.

.. code-block:: bash

   python -m pip install MomentRT-Studio
   MomentRT-Studio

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
