Theory and finite element method
================================

Start with P1 and its finite-element formulation. The later chapters
follow a measured signal from the forward equations through detector
sensitivity, sensor selection and absorption reconstruction.

.. grid:: 1 2 2 2
   :gutter: 3

   .. grid-item-card:: P1 transport model
      :link: ../theory
      :link-type: doc

      Radiance and units, angular moments, the P1 closure, conservation,
      infinite-medium Green function, and approximation limits.

   .. grid-item-card:: Finite-sample FEM
      :link: ../finite_element
      :link-type: doc

      Robin boundaries, weak form, tetrahedral assembly, and source loading.

   .. grid-item-card:: P1 and the telegrapher equation
      :link: ../time_dependent
      :link-type: doc

      Current relaxation, transient diffusion, finite propagation speed,
      initial conditions, and the steady-state limit.

   .. grid-item-card:: Modulation, angular order and interfaces
      :link: transport_extensions
      :link-type: doc

      Derive harmonic P1, count angular unknowns and match current across an index jump.

   .. grid-item-card:: Detector sensitivity and refinement
      :link: detector_math
      :link-type: doc

      Follow the transpose solve into signed banana maps and adaptive cell selection.

   .. grid-item-card:: Sensor design and reconstruction
      :link: inference
      :link-type: doc

      Connect tissue spectra, noise, identifiability and the four-site inverse problem.

.. toctree::
   :maxdepth: 1
   :hidden:

   P1 transport model <../theory>
   Finite-sample FEM <../finite_element>
   Time-dependent P1 and telegrapher equation <../time_dependent>
   transport_extensions
   detector_math
   inference
