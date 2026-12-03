import tempfile
import unittest
from pathlib import Path

import numpy as np

from experiments.closure_ledger.antipodal_network import finite_optical_handle as handle


class FiniteHandleTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with tempfile.TemporaryDirectory() as tmp:
            cls.rows = handle.run(Path(tmp))

    def test_archived_and_retimed_flights(self):
        for case in self.rows.values():
            for leg in case.values():
                width_limit = leg["max_length_99"]
                self.assertAlmostEqual(abs(handle.optical(width_limit,leg["delta"])[1]),.99)
                for length, row in zip(handle.LENGTHS, leg["widths"]):
                    self.assertLess(row["reciprocity_error"],1e-12)
                    self.assertLess(row["gradient_error"],1e-8)
                    self.assertLess(row["moving_null_error"],1e-10)
                    self.assertLess(max(row["moving_flight"],row["fixed_time"]),np.pi)
                    self.assertAlmostEqual(row["axial"]**2+row["normal_fraction"]**2,1.)
                    if length:
                        self.assertGreater(row["delay"],0.)
                        self.assertGreater(row["moving_delay"],0.)
                        self.assertLess(abs(row["axial"]),1.)
                    else:
                        self.assertLess(abs(row["moving_delay"]),1e-8)

    def test_single_twist_and_grazing_exceptions(self):
        primary = self.rows["primary"]
        out = primary["exp_out"]["widths"][2]
        ret = primary["exp_return"]["widths"][2]
        self.assertGreater(abs(out["required_twist_change"]-ret["required_twist_change"]),.001)
        self.assertIsNone(primary["exp_return"]["widths"][-1]["required_twist_change"])
        example = handle.warped_example()
        self.assertTrue(0 < example["delta"] < example["time"] < np.pi)
        self.assertLess(max(example[k] for k in ("terminal_z_error","terminal_y_error",
                                                "terminal_normal")),1e-10)
