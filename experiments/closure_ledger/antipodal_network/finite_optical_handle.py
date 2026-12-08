"""Null flight and axial momentum in a finite reciprocal optical strip."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from scipy.special import ellipe, ellipk

from . import two_mouth_boomerang as cycle

OUT = cycle.OUT.parent/"20261203_finite_optical_handle"
LENGTHS = (0., .001, .005, .010)


def optical(length, delta):
    """Time, angular momentum/E, and unsigned normal momentum/E, on a fixed lift."""
    time = np.hypot(length, delta)
    return time, delta/time, length/time


def encounters(history, d):
    for phase, start, end_a, offset in (("exp",1,0,d), ("con",4,1,d-2*np.pi)):
        # On each arm z=0 at the emitting mouth and z=L at the mirror.
        for leg in range(2):
            launch, arrival = history[start+leg:start+leg+2]
            emitter = end_a if leg==0 else 1-end_a
            mouths = (launch.a,launch.b)
            source, receiver = mouths[emitter], mouths[1-emitter]
            shift = offset if leg==0 else -offset
            delta = (arrival.a,arrival.b)[1-emitter].x-source.x+shift
            yield phase+("_out" if leg==0 else "_return"), source, receiver, shift, arrival.a.t, delta


def flight(length, source, receiver, shift, archived_stop, delta):
    time, axial, normal = optical(length, delta)
    target = archived_stop-source.t
    step = 1e-5*abs(delta)
    gradient = (optical(length,delta+step)[0]-optical(length,delta-step)[0])/(2*step)
    # Re-aim a single ray at the incoming receiver trajectory. No new mirror
    # collision is applied, and each subsequent leg starts from its archived time.
    def gap(t):
        dy = receiver.at(t).x - source.x + shift
        return t-source.t - np.hypot(length, dy)
    stop = brentq(gap,source.t,2*np.pi-1e-6,xtol=5e-15)
    moved_delta = receiver.at(stop).x-source.x+shift
    moved_time, moved_axial, _ = optical(length,moved_delta)
    # At these archived events the nominal gap magnitude increases with d
    # on both legs. Select the root preserving the registered direction.
    shift_change = None
    if target >= length:
        shift_change = np.sqrt((target-length)*(target+length))-abs(delta)
    reverse_time, reverse_axial, _ = optical(length,-delta)
    return dict(fixed_time=time, archive_time=target, delay=time-target,
                axial=axial, normal_fraction=normal, gradient_error=abs(gradient-axial),
                reciprocity_error=max(abs(reverse_time-time),abs(reverse_axial+axial)),
                required_twist_change=shift_change, moving_flight=stop-source.t,
                moving_delay=stop-archived_stop, moving_axial=moved_axial,
                moving_null_error=abs(moved_time-(stop-source.t)))


def warped_example(length=.005, flare=1.):
    """A grazing ray with |p_y|/E=1 at both unit-radius mouths."""
    time = length/np.sqrt(flare)*ellipe(-flare)
    delta = length/np.sqrt(flare)*ellipk(-flare)
    def hamilton(t, state):
        z, _, pz = state
        u = z/length
        radius2 = 1+4*flare*u*(1-u)
        derivative = 4*flare*(1-2*u)/length
        return [pz, 1/radius2, derivative/(2*radius2**2)]
    sol = solve_ivp(hamilton,(0.,time),[0.,0.,0.],method="DOP853",
                    rtol=1e-12,atol=1e-14,max_step=time/50)
    if not sol.success:
        raise RuntimeError(sol.message)
    z,y,pz = sol.y[:,-1]
    return dict(length=length,flare=flare,time=time,delta=delta,axial=1.,
                terminal_z_error=abs(z-length),terminal_y_error=abs(y-delta),
                terminal_normal=abs(pz))


def run(out=OUT):
    archive = json.loads((cycle.OUT/"result.json").read_text())
    results = {}
    for case in ("primary","short","long"):
        old = archive[case]
        history = cycle.expansion(old["launch"],old["d"])
        history += cycle.contracting(history[-1],old["launch"][2],old["d"],old["K"])
        if not np.allclose([s.a.t for s in history[1:]],old["times"],rtol=0.,atol=1e-9):
            raise ValueError("Boomerang replay disagrees with the archived events")
        legs = {}
        for tag,source,receiver,shift,stop,delta in encounters(history,old["d"]):
            legs[tag] = dict(delta=delta, max_length_99=abs(delta)*np.sqrt(.99**-2-1),
                             widths=[flight(w,source,receiver,shift,stop,delta) for w in LENGTHS])
        results[case] = legs
    out.mkdir(parents=True,exist_ok=True)
    (out/"result.json").write_text(json.dumps(dict(lengths=LENGTHS,cases=results,
                                              warped=warped_example()),
                                              indent=2,allow_nan=False)+"\n")
    return results


if __name__=="__main__":
    run()
