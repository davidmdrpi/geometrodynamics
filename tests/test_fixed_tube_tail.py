import unittest

import numpy as np

from experiments.closure_ledger.gravity.fixed_tube import FixedTube
from experiments.closure_ledger.gravity.fixed_tube_tail import sphere_sample
from experiments.closure_ledger.gravity.fixed_tube_tail_analysis import fit


class FixedSphereTailTests(unittest.TestCase):
    def test_fixed_sphere_uses_coordinate_time_derivative(self):
        tube = FixedTube(.05, .005, 96)
        phi, momentum, mass = tube.initial.copy()
        phi[:] = 2.
        momentum[:] = 3.e-5 * tube.r**3
        state = (phi, momentum, mass)
        # Use prescribed lapse and normal gradient to isolate the observer.
        lapse = 1. + tube.r
        normal = momentum / tube.r**3
        geometry = (None, lapse, normal, None, None)
        time, observed, gain = sphere_sample(tube, 1.2, state, geometry)
        self.assertEqual(time, 1.2)
        self.assertAlmostEqual(observed, np.interp(tube.R, tube.r, lapse * (normal + 2. * tube.w)))
        self.assertEqual(gain, np.interp(tube.R, tube.r, mass))

    def test_constant_radius_vacuum_observer_preserves_ray(self):
        tube = FixedTube(.05, 0., 96)
        data = []
        def observe(t, y, geom):
            data.append(sphere_sample(tube, t, y, geom))
        ray, _, _ = tube.evolve(.2, observer=observe)
        baseline, _, _ = tube.evolve(.2)
        np.testing.assert_array_equal(ray, baseline)
        np.testing.assert_array_equal(np.asarray(data)[:, 0], ray[:, 0])
        np.testing.assert_array_equal(np.asarray(data)[:, 1:], 0.)

    def test_known_signed_decay_and_window(self):
        v = np.linspace(0., 100., 401)
        values = -np.exp(-.04 * v)
        values[v < 20.] *= -1
        trace = np.column_stack((v, values))
        late = fit(trace, 30., 90., .05)
        self.assertAlmostEqual(late['alpha'], .04)
        self.assertAlmostEqual(late['beta'], .8)
        self.assertAlmostEqual(late['r2'], 1.)
        self.assertEqual(late['zero_crossings'], 0)
        crossed = fit(trace, 0., 100., .05)
        self.assertEqual(crossed['zero_crossings'], 1)
        self.assertIsNone(crossed['beta'])
        for value in (0., np.nan):
            trace[-2, 1] = value
            self.assertIsNone(fit(trace, 90., 100., .05)['alpha'])
