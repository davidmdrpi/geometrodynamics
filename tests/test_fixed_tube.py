import json
import unittest

import numpy as np
from scipy.integrate import quad

from experiments.closure_ledger.gravity.fixed_tube import FixedTube, tube_reading
from experiments.closure_ledger.gravity.fixed_tube_probe import OUT
from experiments.closure_ledger.gravity.kruskal_shell import interior
from experiments.closure_ledger.gravity.subgap_neck import exact_clock


class FixedTubeTests(unittest.TestCase):
    def test_characteristic_clock_on_fixed_tube(self):
        grid=np.linspace(1.,2.,21)
        times=np.linspace(0.,5.,51)
        travel=grid,times,np.full((len(times),len(grid)),.5)
        self.assertAlmostEqual(tube_reading(4.15,1.25,2.,travel),2.65)
        self.assertIsNone(tube_reading(.1,1.25,2.,travel))

    def test_vacuum_and_outflow(self):
        tube=FixedTube(.05,0.,192)
        trace,diagnostics,_=tube.evolve(3.)
        history=interior(tube.model,trace)
        r,u=exact_clock(tube.model.ref,[history[-1,0]])[0]
        self.assertLess(abs(history[-1,4]-r),2e-6)
        self.assertLess(abs(history[-1,5]-u),2e-6)
        self.assertEqual(diagnostics['max_mass_error'],0.)
        G=tube.base_geom[0]
        self.assertGreater(tube.w[0],G[0])
        self.assertLess(tube.w[-1],-G[-1])

    def test_outer_cut_lies_in_global_vacuum_collar(self):
        for gap in (.05,.01):
            tube=FixedTube(gap,.005,192)
            model=tube.model
            def tort(r):
                return np.dot(model.coeff,np.log(abs((r-model.roots)/(r+model.roots))))
            def outgoing_height_derivative(r):
                w=tube.shift(r)
                g=np.sqrt(w*w+model.F(r,model.load))
                return -1/(g*(g-w))
            start,end=model.re+.01,tube.r[-1]
            outgoing=-tort(start)+quad(outgoing_height_derivative,start,end)[0]
            # Real advanced label of the opposite initial foot in the
            # other static exterior. r* increases toward the cosmological root.
            self.assertGreater(outgoing+2*tort(end),tort(model.re))

    def test_target_is_a_proper_clock_sample(self):
        for name in ['warm','cold']:
            rows=json.loads((OUT/(name+'.json')).read_text())
            for row in rows:
                self.assertTrue(row['target_reached'])
                last=row['events'][-1]
                self.assertEqual(last['tau'],row['target'])
                self.assertLess(last['U'],0.)
                self.assertGreater(last['v_at_fixed_tube'],0.)
                self.assertLess(last['v_at_fixed_tube'],last['T_at_ray'])
            self.assertLess(rows[2]['checks']['max_mass_error'],rows[0]['checks']['max_mass_error'])

    def test_old_label_is_linear(self):
        runs=json.loads((OUT/'audit.json').read_text())
        for run in runs:
            for row in run['events']:
                self.assertAlmostEqual(row['edge_delta_v'],run['A']*(row['p']-np.sqrt(3)))
