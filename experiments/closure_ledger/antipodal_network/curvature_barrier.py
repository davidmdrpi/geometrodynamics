"""Rest-frame Ellis scalar barrier, lossless internal line and packet timing."""
import json

import numpy as np
from scipy.integrate import quad, solve_ivp

from . import two_mouth_boomerang as cycle

OUT = cycle.OUT.parent/"20261203_curvature_barrier"


def scattering(k, extent=80., step=.0125, strength=1.):
    """Even/odd fundamental solutions, matched to plane waves at both ends."""
    k = np.atleast_1d(k).astype(float)
    u = np.array([np.ones_like(k),np.zeros_like(k)])
    du = np.array([np.zeros_like(k),k])
    count = round(extent/step)
    dx = extent/count
    for n in range(count):
        p2 = k*k-strength/(1+((n+.5)*dx)**2)**2
        phase = np.sqrt(abs(p2))*dx
        c = np.where(p2>=0,np.cos(phase),np.cosh(phase))
        s = np.where(p2>=0,dx*np.sinc(phase/np.pi),
                     dx*np.sinh(phase)/np.where(phase==0,1.,phase))
        u,du = c*u+s*du,-p2*s*u+c*du
    parity = np.exp(-2j*k*extent)*(u+du/(1j*k))/(u-du/(1j*k))
    return (parity[0]+parity[1])/2,(parity[0]-parity[1])/2


def jost(k, extent=80.):
    """Independent outgoing-wave integration, normalized on the right."""
    def rhs(x,y):
        return [y[1],((1+x*x)**-2-k*k)*y[0]]
    wave = np.exp(1j*k*extent)
    sol = solve_ivp(rhs,(extent,-extent),[wave,1j*k*wave],method="DOP853",
                    rtol=3e-11,atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    u,v = sol.y[:,-1]
    incoming = (u+v/(1j*k))*wave/2
    outgoing = (u-v/(1j*k))/wave/2
    return outgoing/incoming,1/incoming


def load(r,t,omega,line,b):
    """A reciprocal inline oscillator on the transmitted port; unit input flux."""
    width = .01*line
    cavity_r = -width/(width-1j*(omega-line))
    phase = np.exp(1j*omega*100*b)
    drive = t*phase/(1-r*cavity_r*phase**2)
    return (r+t*phase*cavity_r*drive, (1+cavity_r)*drive,
            abs(cavity_r*drive)**2)  # stored energy / bare on-resonance value


def intercepted(mouth, eta, focus, j, amp):
    """Exact free right-moving n=0 packet, normalized to unit action."""
    def coordinate(t):
        return mouth.at(t).x-mouth.at(focus).x-(t-focus)
    left,right = coordinate(eta),coordinate(np.pi)
    diff = j[:,None]-j[None,:]
    integral = ((right-left)/(2*np.pi)*np.exp(1j*diff*(right+left)/2)
                *np.sinc(diff*(right-left)/(2*np.pi)))
    spectral = (amp @ integral @ amp).real
    def flux(t):
        speed = mouth.p/cycle.H(t,mouth.p,mouth.m)
        return (1-speed)*abs(amp @ np.exp(1j*j*coordinate(t)))**2/(2*np.pi)
    current = quad(flux,np.pi,eta,epsabs=1e-12)[0]
    return dict(fraction=spectral,current=current,error=abs(spectral-current),
                swept_angle=right-left)


def run(out=OUT):
    old = json.loads((cycle.OUT/"result.json").read_text())["primary"]
    eta = old["times"][4]
    A = cycle.expansion(old["launch"],old["d"])[-1].a
    a = cycle.scale(eta)
    H = cycle.H(eta,A.p,A.m)
    j = np.arange(1000,1049)
    amp = np.exp(-.5*((j-1024)/8)**2)
    amp /= np.linalg.norm(amp)
    weights = amp**2
    K = old["K"]
    line = (1-old["launch"][2])/(K/1024)
    low = j*(H-A.p)/(a*a*A.m)
    high = line*np.linspace(.95,1.05,101)
    freq = np.r_[low,high]
    radii = a*.005/2.**np.arange(6)
    scaled = radii[:,None]*freq
    def amplitudes(extent,step):
        return [val.reshape(scaled.shape) for val in scattering(scaled.ravel(),extent,step)]
    r,t = amplitudes(80.,.0125)
    rc,tc = amplitudes(40.,.025)
    rows = []
    for i,b in enumerate(radii):
        low_r = abs(r[i,:len(j)])**2
        high_t = abs(t[i,len(j):])**2
        action = weights @ low_r
        p_inc = K/1024*(weights*j) @ low_r
        # Conditional 1-D impulse: transmit the balance unchanged, scatter this
        # aggregate elastic fraction at one event with finite mouth mass.
        h = p_inc*(H-A.p)/(H+A.p+2*p_inc)
        r_all,t_all,storage = load(r[i],t[i],freq,line,b)
        rows.append(dict(radius=b,low_reflected=action,lowest_high_T=high_t.min(),
                         central_high_T=high_t[50],high_storage=storage[len(j)+50],
                         low_storage=weights@storage[:len(j)],joint=bool(action>=.95 and high_t.min()>=.90),
                         conditional_return_p=h,conditional_kick=p_inc+h,
                         low_loaded_reflected=weights@abs(r_all[:len(j)])**2,
                         bare_flux_error=max(abs(abs(r[i])**2+abs(t[i])**2-1)),
                         loaded_flux_error=max(abs(abs(r_all)**2+abs(t_all)**2-1)),
                         grid_change=max(abs(abs(r[i])**2-abs(rc[i])**2))))
    low_k = .01
    _,low_t=scattering([low_k],extent=150.,step=.0125)
    control_r,control_t=scattering([.25,1.,3.],strength=0.)
    ode=[]
    for k in (.25,1.,3.):
        rs,ts=scattering([k])
        ri,ti=jost(k)
        ode.append(max(abs(rs[0]-ri),abs(ts[0]-ti)))
    result=dict(proper_low=low[24],conformal_encounter=1024*(1-A.p/H),
                proper_high=line,focus=eta,scan=rows,independent_amplitude_error=max(ode),
                free_error=max(max(abs(control_r)),max(abs(control_t-1))),
                low_energy_ratio=abs(low_t[0])**2/(4*low_k**2/np.pi**2),
                focus_incident=intercepted(A,eta,eta,j,amp),
                reunion_incident=intercepted(A,old["reunion"],eta,j,amp))
    out.mkdir(parents=True,exist_ok=True)
    (out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    return result


if __name__=="__main__":
    run()
