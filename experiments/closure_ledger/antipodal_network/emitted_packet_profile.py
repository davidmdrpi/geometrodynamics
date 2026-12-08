"""Propagate B's complex field and measure collection by a moving strip aperture."""
import csv
import json

import numpy as np

from . import resonant_strip_mouth as strip

OUT = strip.OUT.parent/"20261203_emitted_packet_profile"
NORM_NAMES = ("B", "field", "lab_plus", "overtaking", "inside_overtaking", "collected")


def aperture(j, n, width, lower):
    """Matrix of a physical rectangular window at angular center zero."""
    angular = (width/np.pi)*np.sinc((j[:,None]-j)*width/np.pi)
    def cosine_integral(k):
        return (1-lower)*np.sinc(k*(1-lower)/2)*np.cos(np.pi*k*(1+lower)/2)
    norm = np.where(n==0,1.,np.sqrt(2.))
    normal = (norm[:,None]*norm/2)*(cosine_integral(n[:,None]-n)+cosine_integral(n[:,None]+n))
    return normal, angular


def apply_loss(field, phase, admit, normal, angular, rate_dt):
    # All calculations here take place in A's instantaneous angular frame.
    f = field*phase
    def rhs(x):
        return (-.5*rate_dt)*admit*(normal@(admit*x)@angular)
    k1 = rhs(f)
    mid1 = f+.5*k1
    k2 = rhs(mid1)
    mid2 = f+.5*k2
    k3 = rhs(mid2)
    end = f+k3
    k4 = rhs(end)
    field += phase.conj()*(k1+2*k2+2*k3+k4)/6
    # Integrate the local action current into the load independently of the
    # decrease in the field norm.
    return -np.real(np.vdot(f,k1)+2*np.vdot(mid1,k2)+2*np.vdot(mid2,k3)+np.vdot(end,k4))/3


def profile(f, phase, bins):
    # Only positive angular modes, with their original relative phases.
    coeff = f*phase
    image = np.fft.fftshift(np.fft.ifft(coeff,n=bins,axis=1),axes=1)
    return np.sum(abs(image)**2,axis=0)*bins**2/(2*np.pi)


def propagate(steps, g, rate, width=.08, lower=.75, lab=False, prepared=False,
              empty=False, maps=False, spectrum=None, ground_observer=None,
              case="primary", source_line=None):
    old,q,p = strip.primary_inputs(case)
    p0 = p.copy()
    K = old["K"]
    I = K/strip.J0
    mg = old["launch"][2]
    proper = (1-mg)/I if source_line is None else source_line
    if source_line is not None:
        mg = 1-I*proper
    j,omega,weights = strip.spectrum() if spectrum is None else spectrum
    plus = j>0
    jp = j[plus]
    w = weights[1]
    jw = j*w
    speeds = jp/omega[:,plus]
    n = np.arange(len(w))
    normal,angular = aperture(jp,n,width,lower)
    b = complex(0. if empty or prepared else np.sqrt(I))
    f = np.zeros_like(omega,dtype=complex)
    if prepared:
        focus = old["times"][4]
        aim = strip.cycle.Mouth(np.pi,q[0],p[0],1.).at(focus).x
        amp = np.exp(-.5*((jp-strip.J0)/8)**2)
        f[0,plus] = (np.sqrt(I)*amp/np.linalg.norm(amp)
                     *np.exp(1j*(omega[0,plus]*(focus-np.pi)-jp*aim)))
    # Extend past the expected reunion to locate the actual positional crossing.
    # Use the original #393 time grid for direct source-ledger comparisons.
    dt = (strip.STOP-strip.START)/steps
    time = strip.START+dt*np.arange(int(np.ceil((old["reunion"]+.03-strip.START)/dt))+1)
    amid = strip.cycle.scale(time[:-1]+dt/2)
    angle = (np.sin(g*dt/2),-2*np.sin(g*dt/4)**2)
    drift = np.exp(-.5j*omega*dt)
    phb = np.exp(1j*j*q[1])
    # columns: B, field, lab+, overtaking, finite-window overtaking, collected,
    # B kick, exterior A-minus-B separation, four positive transverse actions.
    history = np.empty((len(time),8+len(w)))
    heat, centers = [], []
    _, angular_all = aperture(j,n,width,lower)
    events = {round((old["times"][k]-strip.START)/dt):name
              for k,name in ((3,"emission"),(4,"reflection"))}
    snapshots = {}
    collected = 0.
    def observe(i):
        v = p[0]/strip.cycle.H(time[i],p[0],1.)
        ph = np.exp(1j*jp*q[0])
        pf = f[:,plus]*ph/np.sqrt(I)
        if ground_observer is not None:
            ground_observer(time[i], v, pf[0])
        forward = pf*(speeds>v)
        occ = abs(pf)**2
        history[i,:8] = [abs(b)**2/I,np.vdot(f,f).real/I,occ.sum(),
                          np.vdot(forward,forward).real,np.vdot(forward,normal@forward@angular).real,
                          collected/I,p[1]-p0[1],q[0]-old["d"]-q[1]]
        history[i,8:] = occ.sum(axis=1)
        event = events.get(i)
        if i and history[i-1,7] < 2*np.pi <= history[i,7]:
            event = "reunion"
        if event:
            all_modes = f*np.exp(1j*j*q[0])/np.sqrt(I)
            def in_window(x, gram):
                return float(np.vdot(x,normal@x@gram).real)
            density = profile(f[:,plus]/np.sqrt(I),ph,1024)
            def peak_offset(values):
                return (int(np.argmax(values))-len(values)//2)*2*np.pi/len(values)
            snapshots[event] = dict(eta=float(time[i]), peak_offset=peak_offset(density),
                                    peak_offset_256=peak_offset(density[::4]),
                                    B_offset=float(np.angle(np.exp(1j*(q[1]-q[0])))),
                                    inside_all=in_window(all_modes,angular_all),
                                    inside_lab_positive=in_window(pf,angular),
                                    inside_overtaking=history[i,4], A_velocity=v)
        if maps and i%max(1,steps//512)==0:
            heat.append(profile(f[:,plus]/np.sqrt(I),ph,256))
            centers.append((time[i],np.angle(np.exp(1j*(q[1]-q[0])))))
    observe(0)
    for i,a in enumerate(amid):
        if g:
            b,kick = strip.port_step(b,f,phb,w,jw,angle)
            p[1] += kick
        m = mg+proper*abs(b)**2
        hb = np.hypot(p[1],a*m)
        va,vb = p[0]/np.hypot(p[0],a),p[1]/hb
        f *= drift
        if rate:
            ph = np.exp(1j*jp*(q[0]+dt*va/2))
            mask = np.ones_like(speeds,dtype=bool) if lab else speeds>va
            # Boolean extraction is a copy; write the updated positive sector back.
            fp = f[:,plus]
            collected += apply_loss(fp,ph,mask,normal,angular,rate*dt)
            f[:,plus] = fp
        f *= drift
        q += dt*np.array([va,vb])
        b *= np.exp(-1j*dt*proper*a*a*m/hb)
        phb = np.exp(1j*j*q[1])
        if g:
            b,kick = strip.port_step(b,f,phb,w,jw,angle)
            p[1] += kick
        observe(i+1)
    reunion = strip.crossing(time,history[:,7],2*np.pi)
    if reunion is None:
        raise ValueError("positional reunion outside simulation window")
    def at(eta):
        values = [float(np.interp(eta,time,c)) for c in history.T]
        return dict(eta=eta,**dict(zip(NORM_NAMES,values[:6])),B_kick=values[6],
                    positive_by_n=values[8:])
    cut = time<=reunion
    slope = np.diff(history[:,5])/dt
    peak = int(np.argmax(np.where(time[1:]<=reunion,slope,-np.inf)))
    hits = {str(fr):strip.crossing(np.r_[time[cut],reunion],
                            np.r_[history[cut,5],at(reunion)["collected"]],fr)
            for fr in (.01,.1,.5,.9)}
    diag = dict(steps=steps,g=g,rate=rate,width=width,lower=lower,lab=lab,
                emission=at(old["times"][3]),reflection=at(old["times"][4]),
                archive_reunion=at(old["reunion"]),reunion=at(reunion),first_fraction=hits,
                peak_rate=float(slope[peak]),peak_rate_eta=float(time[peak]+dt/2),
                peak_window=float(history[cut,4].max()),
                action_error=float(abs(history[:,0]+history[:,1]+history[:,5]-(0 if empty else 1)).max()))
    diag["snapshots"] = snapshots
    diag["optical_centers_meet"] = strip.crossing(time,history[:,7]+old["d"],2*np.pi)
    if slope[peak] == 0:
        diag["peak_rate_eta"] = None
    if empty:
        for snap in snapshots.values():
            snap["peak_offset"] = snap["peak_offset_256"] = None
    return diag,time,history,np.array(heat),np.array(centers)


def run(out=OUT):
    out.mkdir(parents=True,exist_ok=True)
    results = {}
    for g in (24,96):
        for nsteps in (16384,32768):
            for rate in (0,32):
                name = f"g{g}_k{rate}_{nsteps}"
                make_map = nsteps==32768 and rate==0
                d,t,h,density,centers = propagate(nsteps,g,rate,maps=make_map)
                results[name]=d
                if nsteps==32768:
                    with (out/(name+".csv")).open("w",newline="") as fp:
                        writer=csv.writer(fp,lineterminator="\n")
                        writer.writerow(["eta",*NORM_NAMES,"B_kick","separation","n0","n1","n2","n3"])
                        writer.writerows(np.column_stack((t,h))[::128])
                if make_map:
                    from .plot_emitted_packet_profile import plot
                    plot(out,density,centers,d)
                    angles = 2*np.pi*np.arange(-128,128)/256
                    for event,snap in d["snapshots"].items():
                        idx = np.argmin(abs(centers[:,0]-snap["eta"]))
                        np.savetxt(out/f"g{g}_{event}_profile.csv",
                                   np.column_stack((angles,density[idx])),delimiter=",",fmt="%.12g",
                                   header=f"eta={centers[idx,0]:.12g}\nangle_from_A,positive_action_per_rad")
    controls = (("weak_load",96,8,{}),("strong_load",96,128,{}),("narrow",96,32,dict(width=.04)),
                ("wide",96,32,dict(width=.16)),("full_depth",96,32,dict(lower=0.)),
                ("lab_positive",96,32,dict(lab=True)),("prepared",0,32,dict(prepared=True)),
                ("empty",24,32,dict(empty=True)))
    for name,g,rate,opts in controls:
        results[name]=propagate(16384,g,rate,**opts)[0]
    (out/"result.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    return results


if __name__=="__main__":
    run()
