import unittest

import numpy as np

from experiments.closure_ledger.antipodal_network.two_pair_identity import (
    PI, SLICES, distance, evolve, flash_rows, initial_frames, match, scale)


class TwoPairTests(unittest.TestCase):
    def test_rotated_and_permuted_orbits(self):
        frames=initial_frames("rotated")
        result=match(frames,[evolve(m,1e-11) for m in frames])
        self.assertEqual(result["correct_assignments"], len(SLICES))
        self.assertLess(result["mirror_position"],1e-8)
        self.assertGreater(result["same_slice"],1.)

    def test_partner_identity_and_reciprocal_flash(self):
        frames=initial_frames("crossed")
        paths=[evolve(m,1e-11) for m in frames]
        rows=flash_rows("crossed",frames,paths)
        for src,phase,receiver in (("A+",1/3,"B-"),("B+",2/3,"A-")):
            r=next(r for r in rows if r["source"]==src and r["emit_pi"]==phase)
            self.assertEqual(r["hits_001"],receiver)
            self.assertNotAlmostEqual(r["receive_pi"],r["mirror_pi"])
            self.assertGreater(r["distance_"+src[0]],.02)
        np.testing.assert_allclose(scale(SLICES),scale(2*PI-SLICES),rtol=0,atol=2e-15)

    def test_broken_tangent_at_turnaround(self):
        pos,neg=initial_frames("broken")[2:]
        xp,xm=evolve(pos,1e-11),evolve(neg,1e-11)
        self.assertLess(distance(-xp(PI)[:4],xm(PI)[:4]),1e-8)
        self.assertGreater(distance(-xp(PI/3)[:4],xm(5*PI/3)[:4]),.1)
