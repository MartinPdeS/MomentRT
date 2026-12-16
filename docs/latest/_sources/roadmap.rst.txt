Development roadmap
===================

The :doc:`advanced guide <advanced>` covers detector-guided refinement,
modulation, experimental angular and interface models, tissue spectra,
sensor selection and grouped inversion. See :doc:`sensor_validation` for
the scope of existing independent reference cases.

Next validation priorities
--------------------------

* Compare full and simplified high orders with independent transport
  references over a range of scattering strengths and contact spacings.
* Quantify interface error for curved boundaries, strong index changes
  and finite coupling layers.
* Measure memory use in native solvers on large meshes and test the
  adaptive stopping rule against uniformly refined detector powers.
* Check spectral mixtures against measured samples, propagate calibrated
  channel covariance and test reconstructions on independently meshed data.

Keep public quantities explicit, preserve mesh associations and document
the physical assumptions behind each result.
