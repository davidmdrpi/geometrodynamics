import unittest

import numpy as np
from scipy.integrate import solve_ivp

from experiments.closure_ledger.antipodal_network import two_mouth_stress as stress


def spatial_endpoints(t, force, cells):
    """Unit impedance. Vary the lumped-mass spatial line independently."""
    dx = stress.LENGTH/cells
    nodes = cells+1
    def rhs(time, y):
        q, v = y[:nodes], y[nodes:]
        strain = np.diff(q)/dx
        acceleration = np.empty_like(v)
        acceleration[1:-1] = np.diff(strain)/dx
        eta = stress.EPOCH+time
        edge_v = v[[0, -1]]
        gamma = 1/np.sqrt(1-edge_v**2)
        load = np.array([np.interp(time, t, force)+strain[0], -strain[-1]])
        # Each boundary node also carries half a cell of line inertia.
        acceleration[[0, -1]] = ((load-np.sin(eta)*gamma*edge_v)
                                  / ((1-np.cos(eta))*gamma**3+dx/2))
        return np.concatenate((v, acceleration))
    sol = solve_ivp(rhs, (t[0], t[-1]), np.zeros(2*nodes), t_eval=t, method="DOP853",
                    rtol=1e-9, atol=1e-13, max_step=dx*.65)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[[0, cells]].T


class ThroatStressTest(unittest.TestCase):
    def test_spatial_strain_agrees_with_characteristic_endpoints(self):
        t = np.arange(3061)*.001
        f = stress.matched_force(t, 40)
        reference = stress.propagate(t, f, 1.)["q"]
        coarse = np.abs(spatial_endpoints(t, f, 32)-reference).max()
        fine = np.abs(spatial_endpoints(t, f, 64)-reference).max()
        self.assertLess(fine, coarse)
        self.assertLess(fine, 1e-7)

    def test_finite_speed_and_charge_ledgers(self):
        t = np.arange(3101)*.001
        drive = stress.matched_force(t, 40)
        for z in (0., .25, 1., 4.):
            data = stress.propagate(t, drive, z)
            self.assertEqual(abs(data["p"][t < 1.17, 1]).max(), 0.)
            self.assertLess(abs(data["momentum_error"]).max(), 1e-7)
            self.assertLess(abs(data["energy_error"]).max(), 1e-9)
            if z:
                self.assertGreater(abs(data["p"][:, 1]).max(), 1e-6)
        idle = stress.propagate(t, 0*drive, 1.)
        self.assertEqual(abs(idle["q"]).max(), 0.)
