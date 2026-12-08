"""Exploratory source-strength controls after the registered width-40 test."""
import json

from . import ground_port as probe


def run():
    rows = {}
    for g in (48,144,192,288):
        for rate in (0,32):
            rows[f"g{g}_k{rate}"] = probe.run_case(16384,40,0.,rate,coupling=g)
    for name,steps,modulation,extent in (("fine",32768,0.,3),("extended",16384,0.,4),
                                         ("perturbed",16384,.2,3)):
        rows[f"g192_k32_{name}"] = probe.run_case(steps,40,modulation,32,extent,coupling=192)
    (probe.OUT/"strength.json").write_text(json.dumps(rows,indent=2)+"\n")


if __name__=="__main__":
    run()
