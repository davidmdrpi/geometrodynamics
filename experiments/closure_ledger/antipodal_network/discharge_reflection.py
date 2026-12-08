"""Independent source and receiver tests against the boomerang's three deadlines."""
import csv
import json

import numpy as np

from . import resonant_strip_mouth as strip

OUT = strip.OUT.parent/"20261203_discharge_reflection"


def first_time(t, mask):
    hits = np.flatnonzero(mask)
    return float(t[hits[0]]) if len(hits) else None


def sample(t, table, eta, labels):
    return {key: float(np.interp(eta,t,col)) for key,col in zip(labels,table.T)}


def source(steps, g):
    old,_,_ = strip.primary_inputs()
    diag,t,h = strip.run_case(steps,coupling=g,receiver=False)
    K = old["K"]
    release = 1-h[:,0]
    table = np.column_stack((release,h[:,4],h[:,5],h[:,2]))
    names = ("released","positive","negative","B_impulse")
    deadlines = {}
    gate = (release>=.9)&(np.abs(h[:,2]+K)<=.05*K)
    for name,eta in zip(("emission","reflection","reunion"),(*old["times"][3:5],old["reunion"])):
        row = sample(t,table,eta,names)
        use = t<=eta
        row.update(peak_released=float(max(release[use].max(),row["released"])),
                   joint_hit=bool(gate[use].any() or (row["released"]>=.9 and abs(row["B_impulse"]+K)<=.05*K)))
        deadlines[name] = row
    return dict(deadlines=deadlines,first_joint_eta=first_time(t,gate),
                first90=diag["times_10_50_90"][-1],impulse_at_90=diag["kick_B_at_90"],
                directed_fraction_at_90=(None if diag["kick_B_at_90"] is None
                                         else -diag["kick_B_at_90"]/(.9*K)),
                action_error=diag["max_relative_action_error"],p_error=diag["max_momentum_error"])


def receiver(steps, add_band=False, tune=False, g=24.):
    old,q0,p0 = strip.primary_inputs()
    K = old["K"]
    I = K/strip.J0
    focus = old["times"][4]
    H = strip.cycle.H(focus,p0[0],1.)
    a = strip.cycle.scale(focus)
    v = p0[0]/H
    target = K*(H-p0[0])/(H+p0[0]+2*K)
    target_j = target/I
    jc = round(target_j)
    observed = strip.J0*(1-v)
    proper = (observed*H/a**2 if tune else (1-old["launch"][2])/I)
    j,omega,w = strip.spectrum()
    profile = w[0]
    if add_band:
        low_j = np.sign(j)*(np.abs(j)-strip.J0+jc)
        low_freq = np.hypot(low_j[None,:],np.arange(omega.shape[0])[:,None]*np.pi/strip.L)
        j = np.r_[j,low_j]
        omega = np.column_stack((omega,low_freq))
        # port_step assumes unit norm; rescale g so original matrix elements are unchanged.
        profile = np.column_stack((profile,profile))/np.sqrt(2)
        g *= np.sqrt(2)
    jw = j*profile
    t = np.linspace(strip.START,old["reunion"],steps+1)
    dt = t[1]-t[0]
    mid = strip.cycle.scale((t[:-1]+t[1:])/2)
    q,p = q0[0],p0[0]
    q_star = strip.cycle.Mouth(t[0],q,p,1.).at(focus).x
    field = np.zeros_like(omega,dtype=complex)
    incident = abs(j-strip.J0)<=24
    amplitude = np.exp(-.5*((j[incident]-strip.J0)/8)**2)
    field[0,incident] = (np.sqrt(I)*amplitude/np.linalg.norm(amplitude)
                         *np.exp(1j*(omega[0,incident]*(focus-t[0])-j[incident]*q_star)))
    b = 0j
    phase = np.exp(1j*j*q)
    angle = np.array([np.sin(g*dt/2),-2*np.sin(g*dt/4)**2])
    drift = np.exp(-1j*omega*dt)
    negative = j<0
    soft = abs(j+jc)<=24
    names = ("R","P_return","A_impulse","stored","soft_n0","return_energy","action_error","p_error")
    data = np.empty((len(t),len(names)))
    def observe(i):
        occ = abs(field)**2
        neg = occ[:,negative]
        field_p = (occ*j).sum()
        data[i] = [neg.sum()/I, -(neg*j[negative]).sum(), p-p0[0], abs(b)**2/I,
                   occ[0,soft].sum()/I, (neg*omega[:,negative]).sum(),
                   abs((abs(b)**2+occ.sum())/I-1),abs(p-p0[0]+field_p-K)]
    observe(0)
    for i,am in enumerate(mid):
        if g:
            b,kick = strip.port_step(b,field,phase,profile,jw,angle)
            p += kick
        mass = 1+proper*abs(b)**2
        energy = np.hypot(p,am*mass)
        q += dt*p/energy
        b *= np.exp(-1j*dt*proper*am**2*mass/energy)
        field *= drift
        phase = np.exp(1j*j*q)
        if g:
            b,kick = strip.port_step(b,field,phase,profile,jw,angle)
            p += kick
        observe(i+1)
    R,pr,dp = data[:,:3].T
    gate = (R>=.9)&(abs(pr-target)<=.05*target)&(abs(dp-K-target)<=.05*(K+target))
    peak = int(R.argmax())
    summary=dict(steps=steps,ideal_return_p=target,ideal_index=target_j,incident_action=I,
                 incident_p=K,proper_frequency=proper,drive_at_focus=observed,
                 conformal_oscillator_at_focus=proper*a**2/H,
                 reflection=sample(t,data,focus,names),reunion=sample(t,data,t[-1],names),
                 peak=sample(t,data,t[peak],names),peak_eta=t[peak],peak_stored=data[:,3].max(),
                 action_error=data[:,-2].max(),p_error=data[:,-1].max(),first_joint=first_time(t,gate))
    # Post hoc spatial check at reunion. Integrate the negative-j action
    # outside the port core over the trailing half circle. Orthogonal normal
    # profiles eliminate cross terms between different n after z integration.
    modes = field[:,negative]*np.exp(1j*j[negative]*q)
    left, right = -np.pi, -3/8
    diff = j[negative][:,None]-j[negative][None,:]
    kernel = ((right-left)/(2*np.pi)*np.exp(1j*diff*(right+left)/2)
              *np.sinc(diff*(right-left)/(2*np.pi)))
    summary["separated_backward_at_reunion"] = float(
        np.einsum("ni,ij,nj->",modes,kernel,modes.conj()).real/I)
    return summary,t,data,names


def run(out=OUT):
    out.mkdir(parents=True,exist_ok=True)
    results = {"source":{}, "mirror":{}}
    for g in (12,24,48,72,96):
        for n in ((16384,32768) if g in (24,72,96) else (16384,)):
            results["source"][f"g{g}_{n}"] = source(n,g)
    for name,low,tune,g in (("off",False,False,0.),("original",False,False,24.),
                            ("low_band",True,False,24.),("tuned",False,True,24.),
                            ("both",True,True,24.)):
        for n in ((16384,32768) if name in ("original","both") else (16384,)):
            diag,t,data,names = receiver(n,low,tune,g)
            results["mirror"][f"{name}_{n}"] = diag
            if n==32768:
                with (out/(name+".csv")).open("w",newline="") as f:
                    writer = csv.writer(f,lineterminator="\n")
                    writer.writerow(["eta",*names])
                    writer.writerows(np.column_stack((t,data))[::n//128])
    off = results["mirror"]["off_16384"]
    if max(off["peak"]["R"],abs(off["reunion"]["A_impulse"]))!=0:
        raise ValueError("The free incident packet changed direction without a receiver.")
    (out/"result.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    return results


if __name__=="__main__":
    run()
