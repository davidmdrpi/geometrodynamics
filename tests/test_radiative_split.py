import json
from math import pi
import unittest

from experiments.closure_ledger.antipodal_network.radiative_split import (
    OUT, counter_rotating, partition)


class RadiativeSplitTests(unittest.TestCase):
    def test_counter_rotating_work_and_phase_extrema(self):
        single, sewn = counter_rotating(2*pi/3,2)
        self.assertLess(single['capture_min'], .61)
        self.assertGreater(sewn['capture_max'],1.07)
        self.assertLess(sewn['switch_work_error'],1e-9)

    def test_pure_reradiation_and_asymmetric_orthogonal_port(self):
        control = partition((4,36), .25, 'antipodal', 128, load=0.)
        self.assertEqual(control['left']+control['right'], 0.)
        self.assertAlmostEqual(control['escape']+control['orthogonal'],1.)
        loaded = partition((4,36), .25, 'antipodal', 2048)
        self.assertGreater(loaded['orthogonal'],.18)
        self.assertAlmostEqual(sum(loaded.values()),1.)

    def test_matched_equal_arms_can_double_or_miss(self):
        r=partition((36,36), .25, 'antipodal', 2048)
        for arm in ('left','right'):
            self.assertTrue(4*r[arm]<2<8*r[arm])
        self.assertAlmostEqual(r['left'],r['right'])

    def test_archived_numerical_gates_and_record_counts(self):
        saved=json.loads((OUT/'summary.json').read_text())
        self.assertTrue(all(saved['registered_numerical_checks'].values()))
        self.assertEqual(saved['record_counts'],dict(miss=267,single=444,double=189))
        self.assertFalse(saved['all_rows_exclusive'])
