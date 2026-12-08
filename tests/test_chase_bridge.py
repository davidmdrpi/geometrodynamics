import unittest

import numpy as np
from scipy.integrate import quad

from experiments.closure_ledger.antipodal_network.chase_bridge import (
    B, ENERGY, WIDTH, Port, free, pulse, shell_drive)


class ChaseBridgeTests(unittest.TestCase):
    def test_free_pulse_energy(self):
        direct=4*np.pi*quad(lambda s:pulse(s)[1]**2,0,WIDTH)[0]
        self.assertAlmostEqual(direct/ENERGY,1.)

    def test_angular_average_drive(self):
        t=1.05
        def derivative(mu):
            r=np.arccos(np.cos(1.)*np.cos(B)+np.sin(1.)*np.sin(B)*mu)
            return free(t,r,0.)[1]/2
        self.assertAlmostEqual(quad(derivative,-1,1)[0],shell_drive(t,1.,0.),places=7)

    def test_matched_and_reflecting_boundary_conditions(self):
        t=np.linspace(0,2,2001)
        inc=shell_drive(t,1.,0.)
        for mode in ('matched','reflecting'):
            port=Port(t,0.,[(1.,0.)],mode)
            total=inc+port.field(t,B)[1]
            if mode=='matched':
                np.testing.assert_allclose(port.j,2*total,atol=1e-10)
                self.assertGreater(port.power.max(),0.)
            else:
                np.testing.assert_allclose(total,0.,atol=1e-10)
                self.assertEqual(port.power.max(),0.)
