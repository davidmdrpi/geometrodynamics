import json
import unittest

import numpy as np
from scipy.optimize import brentq

from experiments.closure_ledger.antipodal_network import reflection_deadline as probe


class DeadlineTest(unittest.TestCase):
    def test_ray_stretch_from_two_neighboring_arrivals(self):
        for case in ("short","primary","long"):
            g = probe.geometry(case)
            _,q,p = probe.strip.primary_inputs(case)
            a,b = [probe.strip.cycle.Mouth(np.pi,x,k,1.) for x,k in zip(q,p)]
            def arrival(e):
                return brentq(lambda t:b.at(e).x+2*np.pi+t-e-a.at(t).x,e,5.4)
            e=g["emission"]
            derivative=(arrival(e+1e-6)-arrival(e-1e-6))/2e-6
            self.assertAlmostEqual(derivative,g["stretch"],places=5)
            self.assertLess(g["first_ray"],e)
            self.assertAlmostEqual(g["last_ray"],e,places=10)

    def test_independent_originating_solver(self):
        data=json.loads((probe.ground.OUT/"strength.json").read_text())
        expected=data["g192_k0"]["reflection"]
        row=probe.run_case("primary","native",40,192,16384)
        self.assertLess(abs(row["point"]-expected["integrated_current"]),2e-5)
        self.assertLess(abs(row["kick"]-expected["kick_B"]),2e-5)
        self.assertLess(row["norm_error"],1e-9)
