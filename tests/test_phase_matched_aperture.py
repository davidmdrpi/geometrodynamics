import json
import unittest

import numpy as np
from scipy.special import roots_legendre

from experiments.closure_ledger.antipodal_network import phase_matched_aperture as pm


class ApertureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = json.loads((pm.OUT/"result.json").read_text())
        cls.duty = json.loads((pm.OUT/"duty.json").read_text())
        cls.geometry = json.loads((pm.wave.geometry.OUT/"geometry.json").read_text())["cases"]

    def test_physical_weights_by_quadrature(self):
        j = np.array([-1144, -1024, -904, -111, 111, 904, 1024, 1144])
        amp = np.ones(len(j))/np.sqrt(len(j))
        for name, profile in pm.profiles(111).items():
            x, w = roots_legendre(256)
            if name == "point":
                x, w = np.zeros(1), np.ones(1)
            elif name == "array":
                centers, half = profile.teeth(pm.WIDTH)
                self.assertEqual(len(centers), 29)
                self.assertLessEqual(max(centers)+half, pm.WIDTH)
                x = (centers[:, None]+half*x).ravel()
                w = np.tile(w, len(centers))
            else:
                x *= pm.WIDTH
                if profile.shape == "cosine":
                    w *= 1+np.cos(profile.q*x+profile.phase)
            ports = amp*np.exp(1j*np.outer(x, j))
            expected = ports.conj().T @ (w[:, None]*ports)/w.sum()
            values, modes = profile(j, amp, pm.WIDTH)
            np.testing.assert_allclose(modes.conj().T @ (values[:, None]*modes),
                                       expected, atol=1e-12, rtol=0, err_msg=name)
            self.assertAlmostEqual(values.sum(), 1., places=12)

    def test_carrier_and_detuning(self):
        p = pm.profiles(111)
        self.assertAlmostEqual(p["array"].fourier(1135), np.sinc(.25))
        self.assertGreater(abs(p["matched"].fourier(1135)), .49)
        for name in ("below", "above", "uniform"):
            self.assertLess(abs(p[name].fourier(1135)), .005)
        self.assertGreater(abs(p["forward"].fourier(913)), .49)

    def test_uniform_replay_and_legacy_default(self):
        old = json.loads((pm.wave.geometry.OUT/"return.json").read_text())
        for row in self.rows:
            if row["profile"] == "uniform" and row["mode"] == "on":
                for snap in ("reflection", "reunion"):
                    for key, value in old[row["orbit"]][snap].items():
                        self.assertAlmostEqual(row[snap][key], value, delta=1e-10)
        orbit = self.geometry["0.802"]
        a = pm.wave.evolve(orbit, steps=4096)
        b = pm.wave.evolve(orbit, steps=4096, aperture=pm.Profile("uniform"))
        for key, value in a["reunion"].items():
            self.assertAlmostEqual(b["reunion"][key], value, delta=1e-10)

    def test_complex_aperture_live(self):
        row = pm.run_case(("0.802", "quarter", "on", 16384))
        self.assertLess(row["errors"][0], 1e-9)
        self.assertLess(row["errors"][1], 1e-10)
        ref = next(r for r in self.rows if r["profile"] == "quarter")
        for key, value in ref["reunion"].items():
            self.assertAlmostEqual(row["reunion"][key], value, delta=1e-8)

    def test_ledger_and_gate(self):
        self.assertEqual(len(self.rows), 20)
        self.assertEqual(len(self.duty), 10)
        for row in self.rows+self.duty:
            k = self.geometry[row.get("orbit", "0.802")]["launch"][1]
            r = row["reunion"]
            self.assertAlmostEqual(r["separation"], 2*np.pi)
            self.assertLess(row["errors"][0], 1e-9)
            self.assertLess(row["errors"][1], 1e-10)
            self.assertLess(row["errors"][2], 2e-5)
            for snap in ("exit", "reflection", "reunion"):
                a = row[snap]
                self.assertAlmostEqual(a["B_net_backward"]+a["B_net_forward"]+a["stored"],
                                       0., delta=1e-10)
                self.assertAlmostEqual(a["A_net_backward"]+a["B_net_backward"],
                                       a["backward"], delta=1e-10)
            success = (r["stored"] >= .9 and abs(r["catch_kick"]/k+1) <= .05
                       and abs(r["A_kick"]/(pm.wave.K+k)-1) <= .05)
            self.assertEqual(success, row["joint"])
            self.assertFalse(success)
            if row.get("mode") == "no_catch":
                self.assertEqual(row["peak_catch"], 0.)
                self.assertAlmostEqual(r["B_net_backward"], 0., delta=1e-10)
            if row.get("mode") == "no_A":
                self.assertEqual(row["peak_backward"], 0.)

    def test_refinements_and_array_balance(self):
        for name in ("matched", "point", "array"):
            coarse, fine = sorted((r for r in self.rows if r["profile"] == name
                                   and r["orbit"] == "0.802" and r["mode"] == "on"),
                                  key=lambda r: r["steps"])
            self.assertEqual(fine["steps"], 2*coarse["steps"])
            self.assertLess(fine["errors"][2], .3*coarse["errors"][2])
            for key in ("A_net_backward", "A_kick", "catch_kick", "stored"):
                self.assertAlmostEqual(coarse["reunion"][key]/fine["reunion"][key],
                                       1., delta=.005)
            if name == "array":
                r = fine["reunion"]
                self.assertGreater(r["A_net_backward"], .90)
                self.assertGreater(r["B_net_forward"], .22)
                self.assertLess(r["stored"], .025)
                self.assertGreater(r["B_net_backward"], fine["exit"]["B_net_backward"])
                self.assertGreater(r["B_net_forward"], fine["exit"]["B_net_forward"])
