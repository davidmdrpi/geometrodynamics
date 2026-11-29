import json
import unittest

import numpy as np

from experiments.closure_ledger.gravity.hyperboloidal_feed import boundary, collar_chart, exterior, height
from experiments.closure_ledger.gravity.hyperboloidal_probe import OUT
from experiments.closure_ledger.gravity.kruskal_shell import Patch


class HyperboloidalHandoffTests(unittest.TestCase):
    def test_horizon_penetration_and_matching(self):
        for gap in (.01,.05):
            model = Patch(.005,gap)
            u = np.linspace(-model.edge,model.cut,50)
            h,hp = height(model,u)
            self.assertAlmostEqual(h[0],model.edge)
            self.assertLess(max(hp),0)
            for T in (0.,2.,8.):
                out,V,det = collar_chart(model,T,np.array([0.,1.,1.001]))
                self.assertTrue(np.all(det>0))
                self.assertEqual(V[1],0.)
                self.assertGreater(V[2],0.)
                r,ln = boundary(model,9.)(T)
                expected = model.kruskal_edge(T+model.edge)
                np.testing.assert_allclose([r,ln],expected[:2],atol=8e-11,rtol=2e-12)

    def test_live_vacuum_feed(self):
        model=Patch(0.,.05)
        trace=exterior(model,24,2.)
        np.testing.assert_array_equal(trace[:,[3,4,6]],0.)
        self.assertTrue(np.all(np.diff(trace[:,0])>0))

    def test_archive_at_matched_clocks(self):
        for name,target in [('warm',1.4),('cold',1.12)]:
            rows=json.loads((OUT/(name+'.json')).read_text())
            errors=[r['lapse']['undivided_max'] for r in rows[:4]]
            self.assertTrue(all(a>b for a,b in zip(errors,errors[1:])))
            fine=rows[3]
            self.assertEqual(fine['samples'][-1]['tau'],target)
            self.assertLess(abs(fine['transmitted']/fine['characteristic_gain']-1),1e-5)
            self.assertLess(abs(fine['transmitted']/fine['endpoint_gain']-1),1e-8)
            self.assertLess(abs(rows[2]['samples'][-1]['U']-rows[4]['samples'][-1]['U']),1e-7)
            self.assertLess(rows[5]['vacuum_max_velocity_error'],4e-7)
