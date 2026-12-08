import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss

from experiments.closure_ledger.antipodal_network import ground_port as probe


class GroundPortTest(unittest.TestCase):
    def test_modal_amplitudes_from_real_profile(self):
        nodes, w = leggauss(48)
        x = (nodes+1)/2
        basis = np.cos(np.pi*np.outer(np.arange(4),x))
        basis[1:] *= np.sqrt(2)
        for modulation in (0., .2):
            j, _, ports = probe.spectrum(40,modulation,3)
            coeff = basis @ ((1+modulation*np.cos(np.pi*x))*w/2)
            carrier = ports[1][:,j==1024].ravel()
            np.testing.assert_allclose(carrier/carrier[0],coeff/coeff[0],atol=2e-14)
            self.assertAlmostEqual(np.linalg.norm(ports[1]),1.)

    def test_focused_packet_two_integrals_agree(self):
        old,q,p = probe.strip.primary_inputs()
        mouth = probe.strip.cycle.Mouth(np.pi,q[0],p[0],1.)
        for width in (8,40):
            j,_,w = probe.spectrum(width,0,3)
            amp = w[1][0,j>0]
            res = probe.barrier.intercepted(mouth,old["reunion"],old["times"][4],
                                            j[j>0],amp/np.linalg.norm(amp))
            self.assertLess(res["error"],1e-10)
