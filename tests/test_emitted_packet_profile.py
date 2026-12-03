import json
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss

from experiments.closure_ledger.antipodal_network import emitted_packet_profile as model


class EmittedPacketTest(unittest.TestCase):
    def test_aperture_against_spatial_quadrature(self):
        nodes, weights = leggauss(80)
        j = np.array([-8, 3, 4, 7])
        n = np.arange(4)
        width, lower = .16, .75
        z = lower + (nodes + 1)*(1-lower)/2
        vertical = np.cos(np.outer(n*np.pi, z))*np.sqrt([1, 2, 2, 2])[:, None]
        horizontal = np.exp(1j*np.outer(j, width*nodes))/np.sqrt(2*np.pi)
        normal, angular = model.aperture(j, n, width, lower)
        np.testing.assert_allclose(normal, (vertical*weights)@vertical.T*(1-lower)/2, atol=2e-15)
        np.testing.assert_allclose(angular, (horizontal*weights)@horizontal.conj().T*width, atol=2e-15)

    def test_phase_resolved_density_matches_direct_sum(self):
        rng = np.random.default_rng(397)
        j = np.arange(1000, 1049)
        coeff = rng.normal(size=(4, len(j))) + 1j*rng.normal(size=(4, len(j)))
        phase = np.exp(1j*j*.71)
        angle = 2*np.pi*np.arange(-128,128)/256
        direct = np.sum(abs((coeff*phase)@np.exp(1j*np.outer(j,angle)))**2, axis=0)/(2*np.pi)
        fft = model.profile(coeff, phase, len(angle))
        np.testing.assert_allclose(fft, direct, atol=1e-10)
        self.assertAlmostEqual(fft.mean()*2*np.pi, np.linalg.norm(coeff)**2, places=11)

    def test_loss_selects_admitted_modes_and_accounts_for_action(self):
        j, n = np.arange(5,8), np.arange(2)
        normal, angular = model.aperture(j, n, np.pi, 0.)
        admit = np.array([[True, True, True], [False, False, True]])
        phase = np.exp(1j*j*.23)
        field = (np.arange(6).reshape(2,3) + 1j)/10
        original = field.copy()
        loss = model.apply_loss(field, phase, admit, normal, angular, .01)
        np.testing.assert_allclose(field, original*np.exp(-.005*admit), atol=1e-13, rtol=0)
        self.assertAlmostEqual(loss, np.vdot(original,original).real - np.vdot(field,field).real, places=11)

    def test_free_replay_matches_parent_archive(self):
        parent = model.OUT.parent/"20261203_discharge_reflection"/"result.json"
        archived = json.loads(parent.read_text())["source"]["g96_16384"]["deadlines"]
        diag = model.propagate(16384, 96, 0)[0]
        for actual, reference in (("emission","emission"),("reflection","reflection"),
                                  ("archive_reunion","reunion")):
            for field, ref in (("field","released"),("lab_plus","positive"),("B_kick","B_impulse")):
                self.assertAlmostEqual(diag[actual][field], archived[reference][ref], places=9)

    def test_loaded_run_balances_action_and_collection_is_monotone(self):
        diag, time, history, _, _ = model.propagate(8192, 96, 32)
        self.assertLess(diag["action_error"], 1e-8)
        self.assertTrue(np.all(np.diff(history[:,5]) >= -1e-12))
        self.assertGreater(diag["reunion"]["collected"], diag["reflection"]["collected"])
        self.assertLess(diag["peak_rate_eta"], time[-1])
