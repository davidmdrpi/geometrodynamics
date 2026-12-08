"""Two moving resonators exchanging action with finite-width scalar strip modes."""
import csv
import json

import numpy as np
from scipy.optimize import brentq

from . import two_mouth_boomerang as cycle

OUT = cycle.OUT.parent/"20261203_resonant_strip_mouth"
START, STOP = np.pi, 11*np.pi/6
L, J0 = .005, 1024


def spectrum(radius=24, highest_n=3):
    offsets = np.arange(-radius,radius+1)
    j = np.r_[-(J0+offsets), J0+offsets]
    n = np.arange(highest_n+1)
    omega = np.hypot(j[None,:], n[:,None]*np.pi/L)
    transverse = np.exp(-n*n/4)*np.where(n==0,1.,np.sqrt(2.))
    weights = transverse[:,None]*np.tile(np.exp(-.5*(offsets/8)**2),2)
    weights /= np.linalg.norm(weights)
    return j,omega,np.array([weights*(-1.)**n[:,None],weights])


def primary_inputs(case="primary"):
    old = json.loads((cycle.OUT/"result.json").read_text())[case]
    turn = cycle.expansion(old["launch"],old["d"])[-1].at(START)
    return old, np.array([turn.a.x+old["d"],turn.b.x]), np.array([turn.a.p,turn.b.p])


def port_step(b, field, phase, weights, jw, angle):
    """Exact bright-mode rotation plus integrated canonical force at fixed position."""
    u = np.sum(weights*phase*field)
    v = np.sum(jw*phase*field)
    sin, cm1 = angle  # sin(g dt), cos(g dt)-1
    change = cm1*u-1j*sin*b
    field += (weights*phase.conj())*change
    # Equal angular weights imply sum(j*w²)=0, so v is constant in this subflow.
    kick = 2*np.imag((b.conjugate()*sin-1j*u.conjugate()*cm1)*v)
    return (1+cm1)*b-1j*sin*u, kick


def crossing(times, values, level):
    hits = np.flatnonzero(values >= level)
    if not len(hits):
        return None
    i = hits[0]
    if i==0:
        return float(times[0])
    return float(times[i-1]+(times[i]-times[i-1])*(level-values[i-1])/(values[i]-values[i-1]))


def run_case(steps, coupling=24., empty=False, frozen=False, receiver=True, mirror=False, extended=False):
    old,q,p = primary_inputs()
    if mirror:
        q,p = -q,-p
    initial_p = p.copy()
    K = old["K"]
    action = K/J0
    mg = old["launch"][2]
    proper = (1-mg)/action
    ground = np.array([1.,mg])
    b = np.array([0.,0. if empty else np.sqrt(action)],dtype=complex)
    j,omega,w = spectrum(32,6) if extended else spectrum()
    jw = w*j
    field = np.zeros_like(omega,dtype=complex)
    time = np.linspace(START,STOP,steps+1)
    dt = time[1]-time[0]
    a = np.full_like(time,2.) if frozen else cycle.scale(time)
    amid = np.full(steps,2.) if frozen else cycle.scale((time[1:]+time[:-1])/2)
    field_drift = np.exp(-1j*omega*dt)
    g = np.array([coupling if receiver else 0.,coupling])
    angles = np.column_stack((np.sin(g*dt/2),-2*np.sin(g*dt/4)**2))
    phase = np.exp(1j*q[:,None]*j)
    hist = np.empty((steps+1,8))
    separation = np.empty(steps+1)
    work = 0.
    errors = np.zeros(3)
    def observe(i):
        nonlocal initial_energy
        separation[i] = (-1 if mirror else 1)*(q[0]-q[1])-old["d"]
        occupations = np.abs(field)**2
        ib = np.abs(b)**2
        masses = ground+proper*ib
        pfield = (occupations*j).sum()
        efield = (occupations*omega).sum()
        hist[i] = [ib[1]/action, ib[0]/action, p[1]-initial_p[1],p[0]-initial_p[0],
                   occupations[:,j>0].sum()/action,occupations[:,j<0].sum()/action,
                   pfield,efield]
        if i%8==0 or i==steps:
            energy = (np.hypot(p,a[i]*masses).sum()+efield
                      + 2*np.real(np.sum(g*b.conj()*np.sum(w*phase[:,None,:]*field,axis=(1,2)))))
            if i==0:
                initial_energy=energy
            errors[:] = np.maximum(errors,[abs(ib.sum()+occupations.sum()-(0 if empty else action))/action,
                                           abs((p-initial_p).sum()+pfield),abs(energy-initial_energy-work)])
    initial_energy = 0.
    observe(0)
    for i, am in enumerate(amid):
        for idx in (1,0):
            if g[idx]:
                b[idx],kick = port_step(b[idx],field,phase[idx],w[idx],jw[idx],angles[idx])
                p[idx] += kick
        masses = ground+proper*np.abs(b)**2
        h = np.hypot(p,am*masses)
        # During free drift the momenta and the oscillator actions are constant.
        work += (np.hypot(p,a[i+1]*masses)-np.hypot(p,a[i]*masses)).sum()
        q += dt*p/h
        b *= np.exp(-1j*dt*proper*am**2*masses/h)
        field *= field_drift
        phase = np.exp(1j*q[:,None]*j)
        for idx in (0,1):
            if g[idx]:
                b[idx],kick = port_step(b[idx],field,phase[idx],w[idx],jw[idx],angles[idx])
                p[idx] += kick
        observe(i+1)
    release = (0. if empty else 1.)-hist[:,0]
    thresholds = [crossing(time, release, target) for target in (.1,.5,.9)]
    t90 = thresholds[-1]
    kick90 = None if t90 is None else float(np.interp(t90,time,hist[:,2]))
    bare = {}
    for n, mode_freq in enumerate(omega[:,np.flatnonzero(j==J0)[0]]):
        for sign in (-1,1):
            def detune(eta):
                scale = 2. if frozen else cycle.scale(eta)
                mass = mg if empty else 1.
                energy = np.hypot(initial_p[1],scale*mass)
                return proper*scale**2*mass/energy - (mode_freq-sign*J0*initial_p[1]/energy)
            bare[f"n{n}_j{sign:+d}"] = (brentq(detune,START,STOP) if detune(START)*detune(STOP)<0 else None)
    peak = int(np.argmax(release))
    diag = dict(steps=steps,g=coupling,reference_event=old["times"][3],bare_crossings=bare,
                times_10_50_90=thresholds,peak_depletion=release[peak],peak_eta=time[peak],
                final_depletion=release[-1],kick_B_at_90=kick90,kick_B_final=hist[-1,2],
                kick_B_at_peak=hist[peak,2],kick_A_final=hist[-1,3],
                max_A_action_fraction=hist[:,1].max(),final_A_action_fraction=hist[-1,1],
                first_A_1pct=crossing(time,hist[:,1],.01),
                final_plus_minus=hist[-1,4:6].tolist(), field_momentum=hist[-1,6],
                field_energy=hist[-1,7],background_work=work,
                max_relative_action_error=errors[0],max_momentum_error=errors[1],max_energy_error=errors[2],
                release_and_recoil=bool(kick90 is not None and abs(kick90-(K if mirror else -K))<=.05*K))
    def at(t):
        return dict(eta=t, depletion=float(np.interp(t,time,release)),
                    B_kick=float(np.interp(t,time,hist[:,2])),
                    A_action_fraction=float(np.interp(t,time,hist[:,1])),
                    plus=float(np.interp(t,time,hist[:,4])),minus=float(np.interp(t,time,hist[:,5])))
    diag["at_archived_emission"] = at(old["times"][3])
    diag["at_archived_reflection"] = at(old["times"][4])
    diag["at_archived_reunion"] = at(old["reunion"])
    diag["at_first_10pct"] = None if thresholds[0] is None else at(thresholds[0])
    reunion = crossing(time,separation,2*np.pi)
    diag["at_evolved_reunion"] = None if reunion is None else at(reunion)
    diag["most_negative_B_kick"] = float(hist[:,2].min())
    return diag,time,hist


def run(out=OUT):
    out.mkdir(parents=True,exist_ok=True)
    result={}
    for n in (16384,32768,65536):
        if n==65536:
            x,y=result["primary_16384"],result["primary_32768"]
            if abs(x["peak_depletion"]-y["peak_depletion"])<=.005 and abs(x["kick_B_final"]-y["kick_B_final"])<=.0001:
                break
        diag,t,h=run_case(n)
        result[f"primary_{n}"]=diag
        with (out/"primary.csv").open("w",newline="") as f:
            writer=csv.writer(f,lineterminator="\n")
            writer.writerow(["eta","B_action_fraction","A_action_fraction","B_kick","A_kick",
                             "plus_fraction","minus_fraction","field_momentum","field_energy"])
            for i in range(0,n+1,n//256):
                writer.writerow([t[i],*h[i]])
    for name,params in (("off",dict(coupling=0.)),("empty",dict(empty=True)),("static",dict(frozen=True)),
                        ("no_receiver",dict(receiver=False)),("reflected",dict(mirror=True)),
                        ("weak",dict(coupling=12.)),("strong",dict(coupling=48.))):
        result[name]=run_case(16384,**params)[0]
    # Post-registration check for sensitivity to the Gaussian modal truncation.
    result["extended_band_32768"]=run_case(32768,extended=True)[0]
    (out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    return result


if __name__=="__main__":
    run()
