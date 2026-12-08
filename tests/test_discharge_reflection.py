import unittest

from experiments.closure_ledger.antipodal_network import discharge_reflection as probe


class IndependentPortTest(unittest.TestCase):
    def test_source_can_pass_transiently_then_reabsorb(self):
        d = probe.source(16384,96)
        emission, reflection = (d["deadlines"][key] for key in ("emission","reflection"))
        self.assertGreater(emission["released"],.95)
        self.assertGreater(reflection["peak_released"],.95)
        self.assertLess(reflection["released"],.9)
        self.assertTrue(reflection["joint_hit"])
        self.assertLess(d["p_error"],1e-9)
        self.assertAlmostEqual(d["directed_fraction_at_90"],1.,places=3)

    def test_full_incident_pulse_and_receiver_controls(self):
        free = probe.receiver(8192,g=0.)[0]
        original = probe.receiver(8192)[0]
        changed = probe.receiver(8192,True,True)[0]
        self.assertEqual(free["peak"]["R"],0.)
        self.assertEqual(free["reunion"]["A_impulse"],0.)
        self.assertLess(original["peak"]["R"],1e-6)
        self.assertTrue(55 < changed["ideal_index"] < 57)
        self.assertGreater(changed["reunion"]["soft_n0"],.1)
        for row in (free, original, changed):
            self.assertLess(row["action_error"],1e-9)
            self.assertLess(row["p_error"],1e-9)
            self.assertLessEqual(row["separated_backward_at_reunion"],row["reunion"]["R"]+1e-12)
            self.assertGreaterEqual(row["separated_backward_at_reunion"],0.)
            self.assertIsNone(row["first_joint"])
