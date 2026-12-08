"""Ground-mode selectivity and interception by a receding mouth."""
import json

import numpy as np
from scipy.integrate import cumulative_trapezoid

from . import curvature_barrier as barrier
from . import emitted_packet_profile as profile
from . import resonant_strip_mouth as strip

OUT = strip.OUT.parent / "20261205_ground_port"


def spectrum(width, modulation, extent):
    radius = round(extent * width)
    j, omega, _ = strip.spectrum(radius)
    angular = np.exp(-0.5 * ((abs(j)-strip.J0)/width)**2)
    # Integrals against 1 and sqrt(2) cos(n pi z/L), using dz/L.
    coefficients = np.array([1., modulation/np.sqrt(2), 0., 0.])
    source = coefficients[:, None]*angular
    source /= np.linalg.norm(source)
    return j, omega, np.array([source*(-1.)**np.arange(4)[:, None], source])


def fixed_barrier(j):
    old, _, p = strip.primary_inputs()
    t = old["times"][4]
    a = strip.cycle.scale(t)
    h = strip.cycle.H(t,p[0],1.)
    r, _ = barrier.scattering(.00049328*j*(h-p[0])/a**2)
    return abs(r)**2


def run_case(steps, width, modulation, rate, extent=3, coupling=96):
    modes = strip.spectrum() if modulation is None else spectrum(width,modulation,extent)
    jp = modes[0][modes[0]>0]
    reflectance = fixed_barrier(jp)
    samples = []
    def observe(t,v,ground):
        occ = abs(ground)**2
        samples.append(((1-v)*abs(ground.sum())**2/(2*np.pi), occ @ reflectance))
    d,t,h,_,_ = profile.propagate(steps,coupling,rate,spectrum=modes,ground_observer=observe)
    flux, weighted = np.asarray(samples).T
    integral = cumulative_trapezoid(flux,t,initial=0.)
    result = dict(steps=steps,width=width,modulation=modulation,rate=rate,extent=extent,
                  balance_error=d["action_error"],min_R=float(reflectance.min()))
    for event in ("emission","reflection","reunion"):
        row = d[event]
        eta = row["eta"]
        ground = row["positive_by_n"][0]
        result[event] = dict(eta=eta,release=1-row["B"],ground=ground,
                             excited_positive=sum(row["positive_by_n"][1:]),
                             kick_B=row["B_kick"], collected=row["collected"],
                             integrated_current=np.interp(eta,t,integral),
                             conditional_R=np.interp(eta,t,weighted)/ground if ground else None)
    return result


def run():
    old,q,p = strip.primary_inputs()
    mouth = strip.cycle.Mouth(np.pi,q[0],p[0],1.)
    prepared = {}
    for width in (8,40):
        j = np.arange(strip.J0-3*width, strip.J0+3*width+1)
        amp = np.exp(-.5*((j-strip.J0)/width)**2)
        prepared[width] = barrier.intercepted(mouth,old["reunion"],old["times"][4],
                                              j,amp/np.linalg.norm(amp))
    data = dict(prepared=prepared, runs={})
    cases = [("original",8,None),("uniform8",8,0.),("uniform40",40,0.),
             ("perturbed8",8,.2),("perturbed40",40,.2)]
    for name,width,modulation in cases:
        for rate in (0,32):
            data["runs"][f"{name}_k{rate}"] = run_case(16384,width,modulation,rate)
    for rate in (0,32):
        data["runs"][f"fine_k{rate}"] = run_case(32768,40,0.,rate)
        data["runs"][f"extended_k{rate}"] = run_case(16384,40,0.,rate,extent=4)
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/"result.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run()
