import json
import unittest
from unittest.mock import patch

import numpy as np

from experiments.closure_ledger.antipodal_network import certify_itineraries as cert
from experiments.closure_ledger.antipodal_network import distributed_return as wave
from experiments.closure_ledger.antipodal_network import itinerary_exits as model


class ItineraryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = json.loads((model.OUT/"geometry.json").read_text())["cases"]

    def test_certificates_and_direct_window(self):
        archive = json.loads((model.OUT/"certificate.json").read_text())
        for key in cert.CASES:
            proof = cert.verify(key)
            self.assertEqual(proof, archive[key])
            self.assertLess(proof["image_radius_upper"], proof["radius"])
            self.assertGreater(proof["alignment_margin"][0], 0)
            self.assertLess(proof["exchange_constant"][1]*10000, 9273*cert.S)
            row = self.rows[key]
            for box, value in zip(proof["center"], row["closure"]["times"][1:3]):
                self.assertLess(abs(box[0]/cert.S-value), 1e-12)
            self.assertLess(proof["offset"][0]/cert.S, row["d"])
            self.assertGreater(proof["offset"][1]/cert.S, row["d"])

    def test_underresolved_simpson_rejected(self):
        with patch.object(cert, "N", 256):
            with self.assertRaisesRegex(ValueError, "contraction failed"):
                cert.verify("0.5")

    def test_shoot_and_follow_both_null_legs(self):
        for key in ("0.4", "0.5", "0.6", "shifted", "0.802"):
            row = self.rows[key]
            birth = row["birth"]
            args = (dict(catch=self.rows["original"]["closure"]["times"][2]+.025)
                    if key == "shifted" else dict(speed=float(key)))
            launch, d = model.solve(birth, **args)
            np.testing.assert_allclose(launch, row["launch"], atol=1e-9, rtol=0)
            self.assertAlmostEqual(d, row["d"], places=9)
            history = model.cycle.expansion(launch, d, birth)
            history += model.cycle.contracting(history[-1], launch[2], d, model.K)
            diag, _ = model.cycle.assess(history)
            self.assertIsNotNone(diag["fused_parent"])
            self.assertLess(diag["max_mouth_speed"], 1)
            self.assertTrue(np.all(np.diff(diag["times"]) > 0))
            for name in ("reflected_event_error", "reflected_impulse_error", "max_pair_angle",
                         "fusion_error", "vertex_error", "max_total_p", "catch_separation_error"):
                self.assertLess(abs(diag[name]), 1e-8)
            for e, r, c, offset in ((history[1].a, history[2].b, history[3].a, d),
                                    (history[4].b, history[5].a, history[6].b, d-2*np.pi)):
                self.assertAlmostEqual(r.x+offset-e.x, r.t-e.t, places=10)
                self.assertAlmostEqual(r.x+offset-c.x, c.t-r.t, places=10)

    def test_static_filter_independent_edge_integration(self):
        row = self.rows["0.802"]
        u = row["launch"][0]-model.K-row["launch"][1]
        high = (1-row["launch"][2])*1024/model.K
        low = 1144/(model.cycle.H(row["closure"]["times"][4], u, 1.)+u)
        r, _ = model.barrier.jost(.00049328*low)
        _, t = model.barrier.jost(.00049328*.95*high)
        self.assertGreater(abs(r)**2, .95)
        self.assertGreater(abs(t)**2, .90)
        self.assertAlmostEqual(abs(r)**2, row["min_R"], delta=3e-5)
        self.assertAlmostEqual(abs(t)**2, row["min_T"], delta=3e-5)

    def test_angular_average_by_quadrature(self):
        j = np.array([-1024, -111, 111, 1024])
        weights = np.ones(4)/2
        values, modes = wave.reflector(j, weights, .08)
        x, w = np.polynomial.legendre.leggauss(160)
        ports = weights*np.exp(1j*.08*np.outer(x, j))
        expected = ports.conj().T @ (w[:, None]*ports)/2
        np.testing.assert_allclose(modes.T @ (values[:, None]*modes), expected, atol=1e-12)

    def test_controls_and_time_refinement(self):
        results = json.loads((model.OUT/"return.json").read_text())
        for case in results.values():
            self.assertFalse(case["joint"])
            self.assertLess(case["errors"][0], 1e-10)
            self.assertLess(case["errors"][1], 1e-10)
            self.assertAlmostEqual(case["reunion"]["separation"], 2*np.pi)
        self.assertEqual(results["no_reflector"]["peak_backward"], 0)
        self.assertEqual(results["no_catcher"]["peak_catch"], 0)
        for key, fine in (("0.5", "fine"), ("0.802", "fine_802")):
            a, b = results[key], results[fine]
            self.assertLess(b["errors"][2], .3*a["errors"][2])
            for name in ("stored", "A_kick", "catch_kick"):
                self.assertAlmostEqual(a["reunion"][name]/b["reunion"][name], 1, delta=.005)
