import json
import unittest

import numpy as np

from experiments.closure_ledger.gravity.kruskal_shell import Patch, exterior, interior
from experiments.closure_ledger.gravity.kruskal_shell_probe import OUT, interpolate
from experiments.closure_ledger.gravity.subgap_neck import exact_clock


class KruskalShellTests(unittest.TestCase):
    def test_vacuum_matching_and_logarithmic_foot(self):
        model=Patch()
        start=model.kruskal_edge(model.edge)
        np.testing.assert_allclose(start,model.initial(model.edge)[0],atol=1e-14)
        end=model.kruskal_edge(8.)
        self.assertLess(end[0],model.roots[-1])
        self.assertGreater(end[0],model.re)
        self.assertLess(end[1],start[1])
        self.assertEqual(end[3],model.load)

    def test_live_reflected_rectangle(self):
        model=Patch(0.)
        seg=exterior(model,32,4.)
        hist=interior(model,seg)
        rr,uu=exact_clock(model.ref,[hist[-1,0]])[0]
        self.assertAlmostEqual(hist[-1,4],rr,places=6)
        self.assertAlmostEqual(hist[-1,5],uu,places=6)
        self.assertEqual(hist[-1,7],0.)

    def test_archived_flux_and_unused_equation(self):
        data=json.loads((OUT/'probe.json').read_text())
        samples=[next(s for s in r['samples'] if s['tau']==1.12) for r in data[:5]]
        errors=[s['exterior_lapse_max'] for s in samples]
        self.assertTrue(all(b<a/8 for a,b in zip(errors,errors[1:])))
        self.assertLess(errors[-1],.01)
        self.assertLess(abs(samples[-1]['segment_mass_rate']/samples[-2]['segment_mass_rate']-1),2e-5)
        self.assertLess(abs(samples[-1]['U']-samples[-1]['U_integral']),1e-9)
        self.assertLess(samples[-1]['U'],0)
        trace=np.loadtxt(OUT/'null_segments.csv.gz',delimiter=',')
        np.testing.assert_array_equal(trace[:,10],trace[:,8])
        np.testing.assert_array_equal(trace[:,12],-trace[:,6])
        self.assertEqual(len(trace),data[4]['segment_nodes'])
        self.assertEqual(interpolate(trace[:,0],trace,trace[0,0])[0],trace[0,0])
