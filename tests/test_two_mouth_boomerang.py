import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from experiments.closure_ledger.antipodal_network import two_mouth_boomerang as model


class BoomerangTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with tempfile.TemporaryDirectory() as folder:
            cls.results = model.run(Path(folder))

    def test_all_matched_cycles(self):
        for name in ("primary","short","long"):
            d = self.results[name]
            self.assertIsNotNone(d["fused_parent"])
            self.assertLess(d["max_mouth_speed"], 1.)
            self.assertGreater(d["min_outward_a_p"], 0.)
            self.assertLess(d["max_inward_b_p"], 0.)
            self.assertTrue(np.all(np.diff(d["times"])>0))
            kicks = np.array(d["impulses"])
            self.assertTrue((np.abs(kicks).max(axis=1)>1e-5).all())
            self.assertLess(abs(kicks-kicks[::-1,::-1]).max(),1e-8)
            self.assertAlmostEqual(d["impulse_gain"], 1., places=6)
            for k in ("max_pair_angle","reflected_event_error","velocity_mismatch",
                      "max_total_p","vertex_error","fusion_error","catch_separation_error",
                      "reunion_antipode_error","alternate_guess_difference"):
                self.assertLess(abs(d[k]),1e-8,k)

    def test_detuned_paths_remain_open(self):
        for name in ("detuned","shifted_arm","no_release"):
            d = self.results[name]
            self.assertIsNone(d["fused_parent"])
            self.assertLess(d["completed_vertices"],6)
            self.assertGreater(d["max_pair_angle"], 1e-5)
            self.assertLess(d["vertex_error"],1e-8)
        self.assertGreater(self.results["detuned"]["unresolved_ray_at_reunion"],0.)

    def test_flights_and_recoil_in_local_center_of_momentum(self):
        d = self.results["primary"]
        P,k,m = d["launch"]
        hist = model.expansion([P,k,m],d["d"])
        hist += model.contracting(hist[-1],m,d["d"],d["K"])
        x = np.zeros(2)
        for s,nxt in zip(hist[1:],hist[2:]):
            def rhs(t, position):
                return [mouth.p/np.hypot(model.scale(t)*mouth.m,mouth.p)
                        for mouth in (s.a,s.b)]
            sol = solve_ivp(rhs,(s.a.t,nxt.a.t),x,rtol=1e-12,atol=1e-14,method="DOP853")
            self.assertTrue(sol.success)
            x = sol.y[:,-1]
            np.testing.assert_allclose(x,[nxt.a.x,nxt.b.x],atol=1e-10,rtol=0)
        for emit,reflect,catch,src in ((hist[1],hist[2],hist[3],0),
                                       (hist[4],hist[5],hist[6],1)):
            dx = d["d"] if src==0 else d["d"]-2*np.pi
            turn = (reflect.b if src==0 else reflect.a).x+dx
            start = (emit.a if src==0 else emit.b).x
            finish = (catch.a if src==0 else catch.b).x
            self.assertAlmostEqual(turn-start,reflect.a.t-emit.a.t,places=10)
            self.assertAlmostEqual(turn-finish,catch.a.t-reflect.a.t,places=10)
            before = emit.at(reflect.a.t)
            mirror = before.b if src==0 else before.a
            energy = model.H(mirror.t,mirror.p,mirror.m)
            beta_cm = (mirror.p+emit.k)/(energy+emit.k)
            self.assertAlmostEqual(-reflect.k,emit.k*(1-beta_cm)/(1+beta_cm),places=12)
