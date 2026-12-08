import unittest

import numpy as np

from experiments.closure_ledger.antipodal_network import swept_mode_recoil as model


class SweptModeTest(unittest.TestCase):
    def test_force_matches_field_momentum_loss(self):
        j, _, _, weights = model.setup("excited")
        weights /= np.linalg.norm(weights)
        rng = np.random.default_rng(391)
        field = rng.normal(size=len(j)) + 1j*rng.normal(size=len(j))
        before = abs(field)**2
        kick = model.scatter(field, weights*np.exp(.31j*j), j, .8)
        self.assertAlmostEqual(kick, (before-abs(field)**2) @ j, places=8)
        self.assertAlmostEqual(np.sum(before), np.sum(abs(field)**2), places=10)

    def test_both_outcomes_conserve_energy_at_the_vertex(self):
        old, _, p = model.strip.primary_inputs()
        mass = model.strip.cycle.scale(old["times"][4])
        action = old["K"]/model.strip.J0
        for row in model.event_kinematics():
            mu = row["n"]*np.pi/model.strip.L
            energy = np.hypot(p[0],mass) + action*np.hypot(model.strip.J0,mu)
            for channel, out_mu in (("specular",mu),("converted",0)):
                j = row[channel+"_j"]
                kick = row[channel+"_kick"]
                self.assertAlmostEqual(energy, np.hypot(p[0]+kick,mass)
                                       + action*np.hypot(j,out_mu), places=12)
                self.assertAlmostEqual(kick, action*(model.strip.J0-j), places=12)
