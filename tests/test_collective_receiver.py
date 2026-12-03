import unittest
from math import pi

from experiments.closure_ledger.antipodal_network.collective_receiver import measure, pointer


class CollectiveReceiverTests(unittest.TestCase):
    def test_antipodal_matching_and_work_on_background(self):
        for n in (1, 16):
            match = measure(n, 2*pi/3, 'collective', 3, 1., 'antipodal')
            self.assertAlmostEqual(match['omega'], 2.)
            self.assertAlmostEqual(match['work'], 2.)
            self.assertAlmostEqual(match['escaped_action'], 0.)
            self.assertAlmostEqual(match['background_work'], -6.)
            control = measure(n, 2*pi/3, 'collective', 3, 1., 'identity')
            self.assertAlmostEqual(control['eta'], .36)

    def test_fixed_individual_coupling_can_reverse_transfer(self):
        for n, expected in ((1, 1.), (4, 0.)):
            r = measure(n, pi/2, 'individual', 1, .375, 'open')
            self.assertAlmostEqual(r['eta'], expected)
            self.assertAlmostEqual(r['escaped_action'], .375*(1-expected))

    def test_partial_capture_balances_and_barrier_separatrix(self):
        r = measure(4, pi/3, 'collective', 9, 2.5, 'antipodal')
        self.assertAlmostEqual(r['work'], .72)
        self.assertAlmostEqual(r['escaped_action'], 1.6)
        self.assertLess(r['energy_error'], 1e-9)
        self.assertEqual(pointer(2., 2.), (False, True))
        self.assertEqual(pointer(4., 2.), (True, False))
