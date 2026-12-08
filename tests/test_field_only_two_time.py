import unittest
from types import SimpleNamespace

import numpy as np

from experiments.closure_ledger.antipodal_network.field_only_two_time import Line, solve_boundary
from experiments.closure_ledger.antipodal_network.field_cut_characteristics import CharacteristicLine


COVER = SimpleNamespace(START=np.pi/6, STOP=11*np.pi/6, scale=lambda eta: 1-np.cos(eta))


class FieldCutTest(unittest.TestCase):
    def test_boundary_observes_only_interior_and_selects_precursor(self):
        line = Line(COVER, 64)
        x = np.linspace(0, 1, 65)
        self.assertTrue((line.modes[:, (x<=1/8)|(x>=7/8)] == 0).all())
        c, _, _, _ = solve_boundary(line, 2, True, True)
        final, trace, diag = line.integrate(c, 2, 1., False, record=True)
        np.testing.assert_allclose(final, c*[1, -1, -1, 1], atol=1e-10, rtol=0)
        self.assertTrue((trace[0] == 0).all())
        self.assertGreater(abs(trace[line.time<np.pi, 3]).max(), 1e-8)
        self.assertGreater(abs(trace[-1, 0]), 1e-5)
        self.assertLess(diag["momentum_error"], 1e-8)

    def test_characteristic_retarded_control_and_mirrored_waveform(self):
        line = CharacteristicLine(COVER, 128)
        _, free, _ = line.integrate(np.empty(0), 0, 1., False, record=True)
        self.assertEqual(abs(free[line.time<np.pi, 3]).max(), 0.)
        c, _, _, _ = solve_boundary(line, 2, True, True)
        final, trace, mismatch = line.integrate(c, 2, 1., False, record=True)
        self.assertLess(mismatch, 1e-8)
        np.testing.assert_allclose(final, c*[1, -1, -1, 1], atol=1e-10, rtol=0)
        use = (line.time>=3.62) & (line.time<=3.92)
        partner = np.interp(2*np.pi-line.time[use], line.time, trace[:, 3])
        self.assertLess(partner @ (-trace[use, 2]), 0.)
