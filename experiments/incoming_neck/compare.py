"""Registered circle test and exploratory time-even neck change at phase zero."""
import json
from pathlib import Path

import numpy as np


def compare(spaces, rims):
    def sample(s, n, sign, size):
        row, = (r for r in s['rows'] if (r['n'], r['sign'], r['size']) == (n, sign, size))
        if not row['passed']:
            raise ValueError("unresolved exchange")
        return row

    motion, tests = [], []
    for space in spaces:
        rim, = (r for r in rims if r['flux'] == space['flux'] and r['tol'] == 3e-9)
        for n in (48, 60):
            for size in (.0001, .001):
                a, b = [sample(space, n, sign, size) for sign in (1, -1)]
                motion.append(dict(flux=space["flux"], n=n, size=size,
                                   even_T=(a['T']['tip']+b['T']['tip'])/2,
                                   even_twice=(a['twice']['tip']+b['twice']['tip'])/2,
                                   even_mean=(a['mean_tip']+b['mean_tip'])/2,
                                   peak_over_rim=[x["peak_circle"]/rim["log_circle"] for x in (a, b)]))
    for sign in (1, -1):
        peaks = np.array([[sample(s, n, sign, .001)['peak_circle'] for n in (48, 60)]
                          for s in spaces])
        diff = peaks[1, 1]-peaks[0, 1]
        margin = 5*max(abs(peaks[:, 1]-peaks[:, 0]))
        tests.append(dict(sign=sign, difference=diff, margin=margin, predicted=bool(diff < -margin),
                          reversed=bool(diff > margin), ratio=peaks[1, 1]/peaks[0, 1]))
    return dict(circle_test=tests, exploratory=motion)


if __name__ == "__main__":
    def read(name):
        return json.loads(Path(__file__).with_name(name+".json").read_text())

    values = compare([read("exchange_70"), read("exchange_80")], read("rim"))
    Path(__file__).with_suffix(".json").write_text(json.dumps(values, indent=2, allow_nan=False)+'\n')
