import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from experiments.closure_ledger.gravity.cold_transmission_plateau import evaluate
from experiments.closure_ledger.gravity.cold_transmitted_flux import WINDOWS


class PlateauTests(unittest.TestCase):
    def test_grid_agreement_and_e_folds_are_independent_requirements(self):
        times = np.arange(880., 1361.)
        passing = np.exp(-.007*(times-times[0]))
        shallow = np.exp(-.004*(times-times[0]))
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            np.savez(root/'feed_3072_0.005.npz', sphere=np.column_stack((times,passing)))
            np.savez(root/'cone_3072_0.005_1.npz', v_R=times, ray=passing, center=shallow)
            for n in (1536, 3072):
                rates = {}
                for field in ('sphere', 'ray', 'center'):
                    beta = .004/.007 if field=='center' else 1.
                    if field=='ray' and n==1536:
                        beta *= 1.03
                    rates[field] = [dict(beta=beta, status='ok') for _ in WINDOWS]
                (root/f'summary_{n}_0.005_1.json').write_text(json.dumps(dict(rates=rates)))
            checks = evaluate(root)
            for field, expected in (('sphere',True), ('ray',False), ('center',False)):
                self.assertEqual([t['passed'] for t in checks[field]], [expected]*2)
