"""Event-driven reciprocal short-path witness on a closed dust great circle."""
import csv
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, least_squares

PI = np.pi
START = PI/3
END = 2*PI-START
OUT = Path(__file__).resolve().parents[1]/"runs/20261202_two_mouth_boomerang"


def scale(t):
    return 1-np.cos(t)


def H(t, p, m):
    return np.hypot(p, scale(t)*m)


@dataclass(frozen=True)
class Mouth:
    t: float
    x: float
    p: float
    m: float

    def at(self, t):
        travel = quad(lambda s: self.p/H(s, self.p, self.m), self.t, t,
                      epsabs=2e-13, epsrel=2e-13)[0]
        return Mouth(t, self.x+travel, self.p, self.m)


@dataclass(frozen=True)
class State:
    a: Mouth
    b: Mouth
    k: float  # signed conformal momentum of the single active ray, zero in storage

    def at(self, t):
        return State(self.a.at(t), self.b.at(t), self.k)

    def four(self):
        t = self.a.t
        return np.array([H(t,self.a.p,self.a.m)+H(t,self.b.p,self.b.m)+abs(self.k),
                         self.a.p+self.b.p+self.k])


def vertex(state, index, new_p, new_mass, new_k):
    a, b = state.a, state.b
    old = (a, b)[index]
    moved = Mouth(old.t, old.x, new_p, new_mass)
    return State(moved if index==0 else a, b if index==0 else moved, new_k)


def hit(distance, lo, hi):
    # A future-directed null ray and a timelike mouth have monotone signed gap.
    return brentq(distance, lo, hi, xtol=2e-14, rtol=1e-14)


def trip(launch, emitter, offset, until, allow_unfinished=False):
    """Positive outgoing ray, elastic reversal at the other mouth, same-port catch."""
    mouths = launch.a, launch.b
    source, mirror = mouths[emitter], mouths[1-emitter]
    t0 = source.t
    # Choose the first forward image on the optical circle, even if detuning
    # has put the mirror just behind the emitter.
    offset -= 2*PI*np.floor((mirror.x+offset-source.x)/(2*PI))
    def to_mirror(t):
        return source.x+t-t0-mirror.at(t).x-offset
    if allow_unfinished and to_mirror(until)<0:
        return []
    t1 = hit(to_mirror, t0, until)
    pre = launch.at(t1)
    target = (pre.a, pre.b)[1-emitter]
    k = launch.k
    energy = H(t1, target.p, target.m)
    h = k*(energy-target.p)/(energy+target.p+2*k)
    reflected = vertex(pre, 1-emitter, target.p+k+h, target.m, -h)
    turn_x = target.x+offset
    def to_emitter(t):
        return turn_x-(t-t1)-source.at(t).x
    if allow_unfinished and to_emitter(until)>0:
        return [reflected]
    t2 = hit(to_emitter, t1, until)
    pre_catch = reflected.at(t2)
    target = (pre_catch.a, pre_catch.b)[emitter]
    p = target.p-h
    caught_energy = H(t2,target.p,target.m)+h
    mass = np.sqrt((caught_energy-p)*(caught_energy+p))/scale(t2)
    caught = vertex(pre_catch, emitter, p, mass, 0.)
    return reflected, caught


def expansion(params, d, birth=START):
    P, k, m = params
    a = Mouth(birth, 0., P-k, m)
    b = Mouth(birth, 0., -P, 1.)
    post = State(a,b,k)
    initial_h = H(birth,a.p,m)+k
    parent_level = np.sqrt((initial_h-P)*(initial_h+P))/scale(birth)
    pre = vertex(post,0,P,parent_level,0.)
    reflect, catch = trip(post,0,d,PI)
    return [pre,post,reflect,catch]


def shoot(d, K, guess):
    def residual(par):
        *_, refl, caught = expansion(par,d)
        mid = caught.at(PI)
        return [-refl.k/K-1, caught.a.m-1, mid.a.x-mid.b.x-PI]
    sol = least_squares(residual, guess, bounds=([.1,.000001,.1],[9.,.4,1.5]),
                        xtol=1e-14, ftol=1e-14, gtol=1e-14)
    if not sol.success or max(abs(sol.fun))>1e-10:
        raise ValueError(f"unresolved expanding solution {sol.message}, {sol.fun}")
    return sol.x


def contracting(start, lower_mass, d, K):
    # Parent mass and momentum are measured on B after the expanding pass.
    b = start.b
    def emission_k(t):
        return (1-(lower_mass/b.m)**2)*(H(t,b.p,b.m)+b.p)/2
    release = hit(lambda t: emission_k(t)-K, PI, 2*PI-1e-7)
    pre = start.at(release)
    post = vertex(pre,1,b.p-K,lower_mass,K)
    # Late B uses its continuous negative-x lift; translate A's image by -2π.
    return [post, *trip(post,1,d-2*PI,2*PI-1e-7,allow_unfinished=True)]


def state_at(history, t):
    index = np.searchsorted([s.a.t for s in history], t, side="right")-1
    return history[max(0,index)].at(t)


def first_reunion(history):
    def sep(t):
        s = state_at(history,t)
        return s.a.x-s.b.x-2*PI
    return hit(sep,PI,2*PI-1e-7)


def assess(history):
    birth = history[0].a.t
    end = 2*PI-birth
    events = history[1:]
    times = [s.a.t for s in events]
    reunion = first_reunion(history)
    joined = state_at(history,reunion)
    before, after = history[0], history[-1]
    kicks, errors = [], []
    for old, new in zip(history,history[1:]):
        old = old.at(new.a.t)
        kicks.append([new.a.p-old.a.p,new.b.p-old.b.p])
        errors.append(max(abs(new.four()-old.four()))/scale(new.a.t))
    rows = []
    for t in np.linspace(birth,end,603)[1:-1]:
        s = state_at(history,t)
        reflected = state_at(history,2*PI-t)
        velocity = s.a.p/H(t,s.a.p,s.a.m)
        partner = reflected.b.p/H(2*PI-t,reflected.b.p,reflected.b.m)
        angle = np.arctan2(np.sin(s.a.x-reflected.b.x-PI),np.cos(s.a.x-reflected.b.x-PI))
        rows.append((t,s.a.x,s.b.x,velocity,partner,angle))
    data = np.array(rows)
    sampled_p = [before.a.p,before.b.p]
    sampled_p.extend(p for s in events for p in (s.a.p,s.b.p))
    active = [abs(s.p/H(s.t,s.p,s.m)) for st in history for s in (st.a,st.b)]
    active.extend(abs(s.p/H(new.a.t,s.p,s.m)) for old,new in zip(history,history[1:])
                  for s in (old.a,old.b))
    diag = dict(times=times, impulses=kicks,
                completed_vertices=len(events), reunion_time_error=reunion-end,
                reunion_mass_difference=joined.four()[0]/scale(reunion)-before.four()[0]/scale(birth),
                vertex_error=max(errors), max_total_p=max(abs(s.four()[1]) for s in history),
                max_mouth_speed=max(active), min_outward_a_p=min(sampled_p[::2]),
                max_inward_b_p=max(sampled_p[1::2]), reunion=reunion,
                reunion_antipode_error=abs(joined.a.x-PI),
                max_pair_angle=float(abs(data[:,5]).max()),
                gain=float(data[:,3]@(-data[:,4])/(data[:,3]@data[:,3])),
                velocity_mismatch=float(abs(data[:,3]+data[:,4]).max()),
                initial_parent_mass=before.four()[0]/scale(birth),
                unresolved_ray_at_reunion=abs(joined.k))
    if len(events)==6:
        # Catch and fusion are distinct location tests; detuned mouths may pass through.
        # Sensitivity to roundoff in the ordering of two simultaneous root solves
        # is removed only when the event times agree within the declared tolerance.
        at_catch = after
        if abs(reunion-at_catch.a.t)<1e-10:
            diag["unresolved_ray_at_reunion"]=0.
        mirror_kicks = np.array(kicks)[::-1, ::-1]
        actual_kicks = np.array(kicks)
        diag.update(impulse_gain=float((actual_kicks*mirror_kicks).sum()/(actual_kicks**2).sum()),
                    catch_reunion_dt=at_catch.a.t-reunion,
                    catch_separation_error=abs(at_catch.a.x-at_catch.b.x-2*PI),
                    reflected_event_error=max(abs(np.array(times)+np.array(times)[::-1]-2*PI)),
                    reflected_impulse_error=float(np.max(abs(np.array(kicks)-np.array(kicks)[::-1,::-1]))),
                    final_pair_rest_energy=at_catch.four()[0]/scale(at_catch.a.t),
                    catch_parent_mass_difference=at_catch.four()[0]/scale(at_catch.a.t)-diag["initial_parent_mass"])
    # A fixed rest-mass parent is an allowed output only when the last ray
    # has been caught at the reunion and the local collision is on shell.
    transfer_complete = (len(events)==6 and abs(diag["catch_reunion_dt"])<1e-8
                         and diag["catch_separation_error"]<1e-8)
    if transfer_complete:
        # The independently located roots agree to event tolerance. Use the
        # post-catch state for both limiting events, including its internal mass.
        incoming = after.at(reunion).four()/scale(reunion)
        parent = np.array([diag["initial_parent_mass"],0.])
        mismatch = float(np.max(np.abs(incoming-parent)))
        diag["fusion_error"] = mismatch
        diag["fused_parent"] = (dict(x=joined.a.x, eta=reunion, p=0., mass=parent[0])
                                if mismatch < 1e-8 else None)
    else:
        diag.update(fusion_error=None, fused_parent=None)
    return diag,rows


def run(out=OUT):
    results = {}
    out.mkdir(parents=True,exist_ok=True)
    for name,d,K in (("primary",.60,.025),("short",.45,.0125),("long",.75,.05)):
        par = shoot(d,K,[1.5,.008,.9])
        alternate = shoot(d,K,[3.,.015,.75])
        expansion_history = expansion(par,d)
        configs = [(name,d,K,True)]
        if name=="primary":
            configs += [("detuned",d,K*1.02,True),("shifted_arm",d+.05,K,True),
                        ("no_release",d,K,False)]
        for case,late_d,late_K,active in configs:
            history = expansion_history.copy()
            if active:
                history.extend(contracting(history[-1],par[2],late_d,late_K))
            diag,rows = assess(history)
            diag.update(d=d,K=K,late_d=late_d,late_K=late_K,launch=par.tolist(),
                        alternate_guess_difference=float(max(abs(par-alternate))),
                        mass_levels=[[s.a.m,s.b.m] for s in history],
                        photon_momenta=[s.k for s in history])
            results[case]=diag
            if case=="primary":
                with (out/"vertices.csv").open("w",newline="") as f:
                    w=csv.writer(f,lineterminator="\n")
                    w.writerow(["vertex","eta","a","chi_A","chi_B","p_A","p_B","k","m_A","m_B"])
                    for label,s in zip(("split","A emits","B reflects","A catches","B emits",
                                        "A reflects","B catches"),history):
                        w.writerow([label,s.a.t,scale(s.a.t),s.a.x,s.b.x,s.a.p,s.b.p,
                                    s.k,s.a.m,s.b.m])
                with (out/"trajectory.csv").open("w",newline="") as f:
                    w=csv.writer(f,lineterminator="\n")
                    w.writerow(["eta","chi_a","chi_b","v_a","reflected_v_b","angle_error"])
                    w.writerows(rows[::3])
    (out/"result.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    return results


if __name__=="__main__":
    run()
