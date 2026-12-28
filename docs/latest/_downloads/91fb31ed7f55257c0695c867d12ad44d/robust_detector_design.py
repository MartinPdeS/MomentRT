"""
Select a detector pair under alignment uncertainty
==================================================

Compare three synthetic receiver channels. Each column gives the change in
power for one unit of a chosen parameter increment. The first detector
loses sensitivity when displaced. Independent detector noise has 1 pW RMS.
"""

from __future__ import annotations
import numpy as np
import MomentRT as rt

names = ("Near", "Center", "Far")
noise = np.ones(3) * rt.ureg.pW
aligned = rt.SensorOptimization(
    names=names,
    jacobian=np.array([[8, 0], [0, 4], [3, 1]]) * rt.ureg.pW,
    noise=noise,
)
shifted = rt.SensorOptimization(
    names=names,
    jacobian=np.array([[1, 0], [0, 4], [3, 1]]) * rt.ureg.pW,
    noise=noise,
)

nominal, _ = aligned.optimize(count=2)
robust, _ = aligned.optimize(count=2, scenarios=[shifted])
print("Nominal channels", nominal)
print("Worst-case design", robust)

# Recover two synthetic increments with all three aligned channels.
observations = np.array([4.0, -1.0, 1.25]) * rt.ureg.pW
estimate, covariance, residual = aligned.fit(changes=observations)
print("Estimated increments", estimate)
print("Standard errors", np.sqrt(np.diag(covariance)))
print("Weighted sum of squared residuals", residual)
