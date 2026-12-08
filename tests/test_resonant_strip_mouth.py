import unittest

import numpy as np
from scipy.integrate import solve_ivp

from experiments.closure_ledger.antipodal_network import resonant_strip_mouth as rs


class ResonantStripTest(unittest.TestCase):
    def test_port_force_and_bright_rotation_against_canonical_ode(self):
        rng = np.random.default_rng(4)
        j, _, w = rs.spectrum(radius=2,highest_n=1)
        w = w[1]
        f = rng.normal(size=w.shape)+1j*rng.normal(size=w.shape)
        b = .3-.1j
        ph = np.exp(.381j*j)
        port = w*ph
        g, dt = 2., .07
        def rhs(t,y):
            field = y[1:-1].reshape(w.shape)
            bright = (port*field).sum()
            force = 2*g*((y[0].conjugate()*(port*j*field).sum()).imag)
            return np.r_[-1j*g*bright,(-1j*g*port.conj()*y[0]).ravel(),force]
        sol = solve_ivp(rhs,(0,dt),np.r_[b,f.ravel(),0j],rtol=1e-12,atol=1e-14,method="DOP853")
        b, kick = rs.port_step(b,f,ph,w,w*j,[np.sin(g*dt),-2*np.sin(g*dt/2)**2])
        np.testing.assert_allclose(np.r_[b,f.ravel(),kick],sol.y[:,-1],rtol=1e-11,atol=1e-11)

    def test_mirror_invariance_and_retained_action(self):
        forward = rs.run_case(8192)[0]
        reverse = rs.run_case(8192,mirror=True)[0]
        self.assertGreater(forward["peak_depletion"], .1)
        self.assertAlmostEqual(forward["kick_B_final"],-reverse["kick_B_final"],places=10)
        self.assertAlmostEqual(forward["peak_depletion"],reverse["peak_depletion"],places=10)
        np.testing.assert_allclose(forward["final_plus_minus"], reverse["final_plus_minus"][::-1],
                                   rtol=1e-9,atol=1e-11)
        self.assertLess(forward["max_momentum_error"],1e-10)
        self.assertLess(forward["max_relative_action_error"],1e-9)
        self.assertLess(forward["max_energy_error"],1e-5)
        self.assertIsNotNone(forward["at_evolved_reunion"])
