import unittest

import numpy as np

from experiments.closure_ledger.gravity.cold_transmitted_flux import null_observables


class TransmittedFluxTests(unittest.TestCase):
    def test_flux_and_derivative_are_invariant_under_cone_relabeling(self):
        radius = np.array([.62, .63, .64])
        theta = np.array([1e-5, -2e-5, 0.])
        k = np.array([.4, .45, .49])
        dv_dp = np.array([1., .98, .97])
        derivative, flux = null_observables(theta, radius, k, dv_dp)
        # theta=r^(3/2) psi_p and k=r_p/F both scale by dp/dq.
        dp_dq = np.array([.7, 2., 3.1])
        relabeled = null_observables(theta*dp_dq, radius, k*dp_dq, dv_dp*dp_dq)
        np.testing.assert_allclose(relabeled[0], derivative, atol=0)
        np.testing.assert_allclose(relabeled[1], flux, atol=0)
        np.testing.assert_allclose(flux, radius**3*derivative**2/(3*k/dv_dp), atol=0)

    def test_rejects_singular_clock(self):
        with self.assertRaises(ArithmeticError):
            null_observables(1., 1., 1., np.array([0.]))
