"""Clock, emission duration and direct-ray interception at archived reflection."""
import json
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq

from . import ground_port as ground
from . import resonant_strip_mouth as strip

OUT = strip.OUT.parent / "20261205_reflection_deadline"


@lru_cache(None)
def geometry(case):
    old,q,p = strip.primary_inputs(case)
    a,b = [strip.cycle.Mouth(np.pi,x,k,1.) for x,k in zip(q,p)]
    te,tr = old["times"][3:5]
    start = brentq(lambda t: b.at(t).x+2*np.pi-a.at(t).x, np.pi,tr)
    end = brentq(lambda t: b.at(t).x+2*np.pi+tr-t-a.at(tr).x, np.pi,tr)
    def line(t):
        return strip.J0/(strip.cycle.H(t,b.p,1.)+b.p)
    I = old["K"]/strip.J0
    native = (1-old["launch"][2])/I
    va = a.p/strip.cycle.H(tr,a.p,1.)
    vb = b.p/strip.cycle.H(te,b.p,1.)
    return dict(emission=te,reflection=tr,first_ray=start,last_ray=end,
                window=end-start,v_A=va,v_B=vb,stretch=(1-vb)/(1-va),
                conjugate_catch=2*np.pi-te,early_conjugate_catch=2*np.pi-(te-.025),
                min_g_10_90=(np.arcsin(np.sqrt(.9))-np.arcsin(np.sqrt(.1)))/(end-start),
                native_resonance=brentq(lambda t:line(t)-native,np.pi,5.7),
                lines=dict(native=native,matched=line(te),early=line(te-.025)))


@lru_cache(None)
def filter_values(case,width):
    geo=geometry(case)
    old,_,p=strip.primary_inputs(case)
    t=geo["reflection"]
    proper = strip.J0/(strip.cycle.H(t,p[0],1.)+p[0])
    js=np.arange(strip.J0-3*width,strip.J0+3*width+1)
    low=proper*js/strip.J0
    high=geo["lines"]["native"]*np.linspace(.95,1.05,101)
    r,trans=ground.barrier.scattering(.00049328*np.r_[low,high])
    probabilities=abs(r[:len(js)])**2
    return probabilities,dict(proper_carrier=proper,upper_wing=low[-1],
                              frequency_gap=geo["lines"]["native"]/proper,
                              min_R=probabilities.min(),min_high_T=min(abs(trans[len(js):])**2))


def run_case(case,clock,width,g,steps):
    old,q,p=strip.primary_inputs(case)
    geo=geometry(case)
    t_ref=geo["reflection"]
    I=old["K"]/strip.J0
    proper=geo["lines"][clock]
    mg=1-I*proper
    j,omega,weights=ground.spectrum(width,0.,3)
    w=weights[1][0]
    jw=j*w
    omega=omega[0]
    plus=slice(len(j)//2,None)
    b=complex(np.sqrt(I))
    f=np.zeros(len(j),complex)
    # End on the exact archived event. All steps have equal conformal duration.
    dt=(t_ref-np.pi)/steps
    ts=np.linspace(np.pi,t_ref,steps+1)
    amid=strip.cycle.scale(ts[:-1]+dt/2)
    angles=(np.sin(g*dt/2),-2*np.sin(g*dt/4)**2)
    drift=np.exp(-1j*omega*dt)
    phase=np.exp(1j*j*q[1])
    p_start=p[1]
    release=np.zeros(len(ts))
    flux=np.zeros(len(ts))
    norm_error=0.
    for i,a in enumerate(amid,1):
        b,kick=strip.port_step(b,f,phase,w,jw,angles)
        p[1]+=kick
        m=mg+proper*abs(b)**2
        H=np.hypot(p[1],a*m)
        q[0]+=dt*p[0]/np.hypot(p[0],a)
        q[1]+=dt*p[1]/H
        b*=np.exp(-1j*dt*proper*a*a*m/H)
        f*=drift
        phase=np.exp(1j*j*q[1])
        b,kick=strip.port_step(b,f,phase,w,jw,angles)
        p[1]+=kick
        release[i]=1-abs(b)**2/I
        va=p[0]/strip.cycle.H(ts[i],p[0],1.)
        flux[i]=(1-va)*abs(np.exp(1j*j[plus]*q[0])@f[plus])**2/(2*np.pi*I)
        norm_error=max(norm_error,abs(np.vdot(f,f).real/I-release[i]))
    t10,t90=[strip.crossing(ts,release,v) for v in (.1,.9)]
    occ=abs(f[plus])**2/I
    R,barrier=filter_values(case,width)
    return dict(case=case,clock=clock,width=width,g=g,steps=steps,empty_mass=mg,
                point=float(dt*(flux.sum()-(flux[0]+flux[-1])/2)),positive=occ.sum(),
                release=release[-1],peak_release=max(release),t10=t10,t90=t90,
                duration=None if t90 is None else t90-t10,kick=p[1]-p_start,
                R=float(R@occ/occ.sum()),filter=barrier,norm_error=norm_error)


def loaded(row):
    modes=ground.spectrum(row["width"],0.,3)
    d=ground.profile.propagate(32768,row["g"],32,spectrum=modes,case=row["case"],
                 source_line=geometry(row["case"])["lines"][row["clock"]])[0]
    return dict(reflection=d["reflection"],reunion=d["reunion"],balance=d["action_error"])


def run():
    cases=("primary","short","long")
    rows=[]
    for case in cases:
        for clock in ("native","matched","early"):
            settings=[(40,192)] if clock=="native" else [(40,192),(40,384),(80,192),(80,384)]
            for width,g in settings:
                rows.append(run_case(case,clock,width,g,8192))
    best=max(rows,key=lambda r:r["point"])
    fine=run_case(best["case"],best["clock"],best["width"],best["g"],16384)
    baseline=next(r for r in rows if r["case"]=="primary" and r["clock"]=="matched")
    data=dict(geometry={c:geometry(c) for c in cases},rows=rows,best_fine=fine,
              best_loaded=loaded(fine),matched_baseline_loaded=loaded(baseline))
    OUT.mkdir(parents=True,exist_ok=True)
    (OUT/"result.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    run()
