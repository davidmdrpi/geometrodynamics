import itertools
import json
import math
import re
import unittest

from experiments.closure_ledger.antipodal_network import animate_boomerang as ab


class AnimateBoomerangTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = ab.data()

    def test_events_follow_archive(self):
        names = [e["name"] for e in self.data["events"]]
        self.assertEqual(names, list(ab.STATUS))
        etas = [e["eta"] for e in self.data["events"]]
        self.assertEqual(etas, sorted(etas))
        self.assertAlmostEqual(etas[0], math.pi / 3, places=12)
        self.assertAlmostEqual(etas[-1], 5 * math.pi / 3, places=10)

    def test_packet_meets_each_port(self):
        self.assertLess(self.data["portError"], 1e-9)

    def test_reunion_at_antipode(self):
        last = self.data["path"][-1]
        self.assertAlmostEqual(abs(last[1]), math.pi, places=6)
        self.assertAlmostEqual(abs(last[2]), math.pi, places=6)

    def test_reflections_amplify_then_reverse(self):
        b, a = self.data["reflections"]
        self.assertEqual((b["event"], a["event"]), ("B reflects", "A reflects"))
        # B's port runs into the packet; A's port moves with it.
        self.assertTrue(b["approaching"])
        self.assertFalse(a["approaching"])
        self.assertAlmostEqual(b["velocity"], -0.8971, places=4)
        self.assertAlmostEqual(b["gain"], 18.1601, places=4)
        self.assertAlmostEqual(a["gain"] * b["gain"], 1.0, places=12)

    def test_axisymmetric_waist(self):
        for key, drop in (("N", 0.0478), ("D", 0.0390)):
            series = self.data["axisym"][key]
            low = min(w for _, w in series)
            self.assertAlmostEqual(1 - low / self.data["rest"], drop, places=4)

    def test_replay_reproduces_temporal_archive(self):
        rest = self.data["rest"]
        for key, drop in (("N", 0.0880), ("D", 0.0787)):
            throat = self.data["throat"][key]
            self.assertAlmostEqual(throat["min"], throat["archived"], places=9)
            self.assertAlmostEqual(1 - throat["min"] / rest, drop, places=4)
            self.assertGreater(throat["maxAfter"], rest)
            self.assertEqual(throat["rows"][-1][0], 25.0)

    def test_plotted_series_reach_reported_minima(self):
        for key in ("N", "D"):
            throat = self.data["throat"][key]
            rows = throat["rows"]
            low = min(rows, key=lambda r: r[1])
            self.assertAlmostEqual(low[1], throat["min"], places=7)
            self.assertAlmostEqual(low[0], throat["minTime"], places=9)
            # One row per 0.01 output, so every archived time is selectable.
            self.assertEqual(len(rows), 2501)
            self.assertTrue(
                all(abs(b[0] - a[0] - 0.01) < 1e-9 for a, b in itertools.pairwise(rows))
            )

    def test_page_embeds_data(self):
        html = ab.build()
        self.assertNotIn("__DATA__", html)
        blob = re.search(r"const DATA=(\{.*?\});\n", html, re.DOTALL).group(1)
        self.assertEqual(json.loads(blob)["d"], self.data["d"])
        self.assertIn("<title>Boomerang cycle status</title>", html)


if __name__ == "__main__":
    unittest.main()
