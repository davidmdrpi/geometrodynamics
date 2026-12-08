"""Independent high precision shooting check. Optional dependency mpmath."""
import json
from pathlib import Path

import mpmath as mp

OUT = Path(__file__).resolve().parents[1] / "runs/20261205_itinerary_exits"


def check(key, proof):
    with mp.workdps(55):
        v = mp.mpf(key)
        birth = mp.pi/3 if key == "0.802" else mp.mpf("0.8")
        K = mp.mpf(1)/40
        unit = mp.mpf(proof["units_per_one"])
        center = [mp.mpf(pair[0])/unit for pair in proof["center"]]

        def a(x):
            return 2*mp.sin(x/2)**2

        def energy(x, p, m):
            return mp.sqrt(p*p+(a(x)*m)**2)

        def travel(l, r, p, m):
            return mp.quad(lambda x: p/energy(x, p, m), [l, r])

        def f(s, t):
            u = v*a(s)/mp.sqrt(1-v*v)
            h = energy(s, u, 1)
            k = K*(h-u)/(h+u+2*K)
            p = u+K+k
            m = mp.sqrt((energy(t, u, 1)-K)**2-(u+K)**2)/a(t)
            x = travel(birth, t, u+K, m)
            y = travel(birth, s, -p, 1)
            return (x+t+birth-2*s,
                    x+travel(t, mp.pi, u, 1)-y-travel(s, mp.pi, -u, 1)-mp.pi)

        root = mp.findroot(f, center, tol=mp.mpf("1e-46"))
        residual = max(map(abs, f(*root)))
        distance = max(abs(z-c) for z, c in zip(root, center))
        if residual > mp.mpf("1e-45") or distance*unit > proof["image_radius_upper"]:
            raise ValueError("independent shooting disagrees")
        return dict(times=[mp.nstr(x, 45) for x in root], center_distance=mp.nstr(distance, 12),
                    residual=mp.nstr(residual, 8))


if __name__ == "__main__":
    proofs = json.loads((OUT/"certificate.json").read_text())
    results = {k: check(k, p) for k, p in proofs.items()}
    (OUT/"precision.json").write_text(json.dumps(results, indent=2)+"\n")
