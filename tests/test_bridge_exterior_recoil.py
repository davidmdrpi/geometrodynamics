import unittest

from experiments.closure_ledger.antipodal_network.bridge_exterior_recoil import measure


class ExteriorImpulseTest(unittest.TestCase):
    def test_off_and_active_ports(self):
        final = {}
        for mode in ("off", "matched", "reflecting"):
            t, impulse, rows = measure(mode, .001, 40)
            self.assertTrue((impulse[t < .92] == 0).all())
            self.assertLess(max(abs(r["balance_error"]) for r in rows), 3e-7)
            final[mode] = rows[-1]["exterior_impulse"]
            if mode == "matched":
                # The observation sphere has not seen the response at this time.
                self.assertEqual(rows[0]["inward"], 0.)
                self.assertLess(rows[0]["field_change"], -1e-4)
        self.assertEqual(final["off"], 0.)
        self.assertGreater(final["matched"], 4e-4)
        self.assertGreater(final["reflecting"], final["matched"])
