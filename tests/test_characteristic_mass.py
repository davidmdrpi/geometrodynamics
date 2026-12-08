import json
import unittest

import numpy as np

from experiments.closure_ledger.gravity.characteristic_mass import Neck, integral, run
from experiments.closure_ledger.gravity.characteristic_mass_probe import OUT
from experiments.closure_ledger.gravity.subgap_neck import exact_clock


class CharacteristicMassTests(unittest.TestCase):
    def test_cone_mass_quadrature_in_both_directions(self):
        x = np.linspace(0., 1., 65)
        np.testing.assert_allclose(integral(x*x, 1/64), (1-x**3)/3, atol=2e-15)
        np.testing.assert_allclose(integral(x*x, 1/64, False), x**3/3, atol=2e-15)

    def test_vacuum_orbit_at_fixed_proper_clock(self):
        result = run(.05, 0., 96, 5., 18., 2, [.65])
        self.assertEqual(len(result['clocks']), 1)
        s = result['clocks'][0]
        radius, velocity = exact_clock(result['reference'], [.65])[0]
        self.assertAlmostEqual(s['tau'], .65, places=12)
        self.assertAlmostEqual(s['r'], radius, places=10)
        self.assertAlmostEqual(s['U'], velocity, places=10)
        self.assertEqual(s['delta_mu'], 0.)
        self.assertLess(s['sigma_residual_max'], 1e-12)

    def test_live_loaded_center_and_foot_flux(self):
        result = run(.05, .005, 128, 5., 22., 2, [.75])
        s = result['clocks'][0]
        self.assertGreater(s['delta_mu'], 0.)
        self.assertLess(abs(s['delta_mu_inward']/s['delta_mu']-1), .001)
        self.assertLess(s['U'], 0.)
        self.assertLess(abs(s['U']-s['U_acc']), 1e-9)

    def test_constraint_and_shell_normalization(self):
        model = Neck(.05,.005,96,5.)
        self.assertAlmostEqual(model.load/model.ref['mass_gap'], .005)
        cone = model.fields(model.initial)
        np.testing.assert_allclose(cone.k, .5)
        np.testing.assert_allclose(cone.mass, 0., atol=1e-16)
        self.assertLess(cone.F[0], 0.)
        self.assertGreater(cone.F[-1], 0.)

    def test_archive_preserves_inconsistent_terminal_mass_paths(self):
        data = json.loads(OUT.read_text())
        for gap in (.05,.01):
            cases = [r for r in data['cases'] if r['gap']==gap and r['epsilon']]
            self.assertEqual({r['cells'] for r in cases}, {768,1536,3072})
            fine = max(cases,key=lambda r:r['cells'])
            self.assertTrue(all(s['U'] < 0 for s in fine['clocks']))
            early = fine['clocks'][0]
            self.assertLess(abs(early['delta_mu_inward']/early['delta_mu']-1),.002)
            late = fine['samples'][-1]
            self.assertGreater(abs(late['delta_mu_inward']/late['delta_mu']-1),.01)
        for row in data['stencil_audit']:
            bad = row['rejections']['first']
            self.assertTrue(bad['finite'])
            self.assertGreater(bad['derivative_step'], .08)
            self.assertGreater(abs(bad['x']), 9.)
