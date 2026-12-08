"""Inverse shooting of paired six-vertex cycles."""
import json

import numpy as np
from scipy.optimize import least_squares, brentq

from . import curvature_barrier as barrier
from . import two_mouth_boomerang as cycle

OUT = cycle.OUT.parent / "20261205_itinerary_exits"
K = .025
PI = np.pi


def inverse(birth, t1, t2, u):
    # Undo the reflection and catch starting with the final momenta (+u,-u).
    h1 = cycle.H(t1,u,1.)
    k = K*(h1-u)/(h1+u+2*K)
    p = u+K+k
    m2 = 1-2*K/(cycle.H(t2,u,1.)-u)
    if m2 <= 0:
        raise ValueError("Spacelike emitting state")
    m = np.sqrt(m2)
    a = cycle.Mouth(birth,0.,p-k,m)
    b = cycle.Mouth(birth,0.,-p,1.)
    x1 = b.at(t1).x
    x2 = a.at(t2).x
    offset = t1-birth-x1
    final_a = cycle.Mouth(t2,x2,u,1.).at(PI)
    final_b = cycle.Mouth(t1,x1,-u,1.).at(PI)
    residual = [x2-(2*t1-birth-t2),final_a.x-final_b.x-PI]
    return residual, [p,k,m], offset


def solve(birth, speed=None, catch=None):
    def unpack(x):
        t1=birth+(PI-birth)*x[0]
        if speed is None:
            return t1, catch, x[1]
        return t1,t1+(PI-t1)*x[1],cycle.scale(t1)*speed/np.sqrt(1-speed**2)

    def residual(x):
        return inverse(birth,*unpack(x))[0]

    for guess in ([.45,.5],[.7,.75],[.25,.15]):
        try:
            fit=least_squares(residual,guess,bounds=([.001,.001],[.999,4 if speed is None else .999]),
                              gtol=1e-14,ftol=1e-14,xtol=1e-14)
            t1,t2,u=unpack(fit.x)
            if birth<t1<t2<PI and max(abs(fit.fun))<1e-10:
                _,launch,d=inverse(birth,t1,t2,u)
                return launch,d
        except ValueError:
            continue
    return None


def evaluate(birth,launch,d):
    exp=cycle.expansion(launch,d,birth)
    hist=exp+cycle.contracting(exp[-1],launch[2],d,K)
    diag,_=cycle.assess(hist)
    if diag["fused_parent"] is None or diag["max_pair_angle"]>1e-8:
        raise ValueError("Failed conjugate closure")
    te,tr=diag["times"][3:5]
    turn=exp[-1].at(PI)
    a,b=turn.a,turn.b
    def gap(t):
        return b.at(t).x+2*PI-a.at(t).x-d
    align=PI if gap(PI)<=0 else brentq(gap,PI,tr)
    va=a.p/cycle.H(tr,a.p,1.)
    vb=b.p/cycle.H(te,b.p,1.)
    low=1024/(cycle.H(tr,a.p,1.)+a.p)
    high=(1-launch[2])/(K/1024)
    jl=np.arange(904,1145)
    spec=np.exp(-((jl-1024)/40)**2)
    freqs=np.r_[low*jl/1024,high*np.linspace(.95,1.05,101)]
    r,t=barrier.scattering(.00049328*freqs)
    threshold_lo=1.20219259/(.95*high)
    threshold_hi=.29831585/(low*1144/1024)
    return dict(birth=birth,launch=launch,d=d,velocity=va,stretch=(1-vb)/(1-va),
                direct_window=te-align,soft_j=-launch[1]/(K/1024),
                R=float(spec@abs(r[:len(jl)])**2/spec.sum()),min_R=min(abs(r[:len(jl)])**2),
                min_T=min(abs(t[len(jl):])**2),edge_radius=[threshold_lo,threshold_hi],
                frequency_ratio=high/low,closure=diag)


def run():
    archive=json.loads((cycle.OUT/"result.json").read_text())["primary"]
    rows={"original":evaluate(cycle.START,archive["launch"],archive["d"])}
    rows["shifted"]=evaluate(cycle.START,*solve(cycle.START,catch=archive["times"][2]+.025))
    attempts=[]
    for speed in (.4,.5,.6):
        for birth in (cycle.START,.8,.6,.4,.25):
            solution=solve(birth,speed=speed)
            attempts.append([speed,birth,solution is not None])
            if solution is not None:
                rows[str(speed)]=evaluate(birth,*solution)
                break
    # Exploratory follow-up at the original birth and barrier radius.
    for speed in (.65, .7, .75, .8, .85, .802, .803, .804):
        rows[str(speed)] = evaluate(cycle.START, *solve(cycle.START, speed=speed))
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/"geometry.json").write_text(json.dumps(dict(attempts=attempts,cases=rows),indent=2)+"\n")


if __name__=="__main__":
    run()
