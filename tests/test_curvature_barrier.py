import tempfile
import unittest
from pathlib import Path

from experiments.closure_ledger.antipodal_network import curvature_barrier as barrier


class CurvatureBarrierTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with tempfile.TemporaryDirectory() as tmp:
            cls.result = barrier.run(Path(tmp))

    def test_flux_frequency_and_independent_integration(self):
        d = self.result
        self.assertAlmostEqual(d["proper_low"],306.72913,places=4)
        self.assertLess(d["free_error"],1e-9)
        self.assertLess(d["independent_amplitude_error"],2e-5)
        self.assertAlmostEqual(d["low_energy_ratio"],1.,delta=.004)
        for row in d["scan"]:
            self.assertLess(max(row["bare_flux_error"],row["loaded_flux_error"]),1e-10)
            self.assertLess(row["grid_change"],3e-5)

    def test_joint_filter_and_timing(self):
        d = self.result
        self.assertEqual([r["joint"] for r in d["scan"]],[False,False,False,True,True,False])
        row = d["scan"][3]
        self.assertLess(abs(row["conditional_kick"]-.02637664),.05*.02637664)
        self.assertGreater(row["high_storage"],.95)
        self.assertLess(row["low_storage"],1e-4)
        self.assertAlmostEqual(d["focus_incident"]["fraction"],.5,delta=.001)
        self.assertAlmostEqual(d["reunion_incident"]["fraction"],.60302,places=4)
        self.assertLess(d["reunion_incident"]["error"],1e-10)
