"""Apply the prospective three-window plateau checks to the extended cold run."""
import json

import numpy as np

from .cold_transmitted_flux import OUT, WINDOWS
from .cold_transmission_traces import traces


def evaluate(out):
    summaries = [json.loads((out/f'summary_{n}_0.005_1.json').read_text()) for n in (1536, 3072)]
    result = {}
    for field, trace in traces(out, 3072).items():
        tests = []
        for first in range(len(WINDOWS)-2):
            start, end = WINDOWS[first][0], WINDOWS[first+2][1]
            groups = [row['rates'][field][first:first+3] for row in summaries]
            test = dict(start=start, end=end, passed=False)
            if all(fit['status']=='ok' for group in groups for fit in group):
                medium, fine = (np.array([fit['beta'] for fit in group]) for group in groups)
                amplitude = np.interp([start,end], trace[:,0], trace[:,1])
                samples = trace[(trace[:,0]>=start) & (trace[:,0]<=end), 1]
                if (np.min(fine)>0 and np.isfinite(samples).all() and np.all(samples!=0)
                        and not np.any(np.diff(np.signbit(samples))) and np.prod(amplitude)>0):
                    drift = np.max(fine)/np.min(fine)-1
                    grid = np.max(abs(medium/fine-1))
                    efolds = np.log(abs(amplitude[0]/amplitude[1]))
                    test.update(drift=drift, grid_difference=grid, efolds=efolds,
                                passed=bool(drift<=.02 and grid<=.01 and efolds>=2))
            tests.append(test)
        result[field] = tests
    return result


if __name__ == '__main__':
    path = OUT/'extended'
    (path/'plateau.json').write_text(json.dumps(evaluate(path), indent=2, allow_nan=False)+'\n')
