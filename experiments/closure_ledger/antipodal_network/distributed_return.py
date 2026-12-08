"""Lossless distributed angular reflector and moving resonant catcher."""
import json

import numpy as np
from scipy.linalg import eigh

from . import itinerary_exits as geometry
from . import resonant_strip_mouth as strip

cycle = geometry.cycle
K = geometry.K


def band(center, width):
    pos=np.arange(center-3*width,center+3*width+1)
    j=np.r_[-pos,pos]
    weights=np.exp(-.5*((abs(j)-center)/width)**2)
    return j,weights/np.linalg.norm(weights)


def reflector(j,w,width):
    # Average the Hamiltonian of translated #397 ports over a uniform interval.
    matrix=np.outer(w,w)*np.sinc((j[:,None]-j)*width/np.pi)
    values,vectors=eigh(matrix)
    keep=values>1e-13
    return values[keep],np.ascontiguousarray(vectors[:,keep].T,dtype=complex)


def evolve(row,steps=16384,width=.08,strength=384,catch=192, *, aperture=None):
    t_ref=row["closure"]["times"][4]
    t_end=row["closure"]["reunion"]
    exp=cycle.expansion(row["launch"],row["d"],row["birth"])
    turn=exp[-1].at(np.pi)
    q=np.array([turn.a.x+row["d"],turn.b.x])
    p=np.array([turn.a.p,turn.b.p])
    initial=p.copy()
    soft_center=round(abs(row["soft_j"]))
    jh,wh=band(1024,40)
    js,ws=band(soft_center,8)
    j=np.r_[jh,js]
    hard=slice(0,len(jh))
    soft=slice(len(jh),None)
    I=K/1024
    mg=row["launch"][2]
    line=(1-mg)/I
    pre=cycle.contracting(exp[-1],mg,row["d"],K)[0].b
    hs=cycle.H(t_end,pre.p,pre.m)
    soft_line=soft_center*(hs+pre.p)/(cycle.scale(t_end)**2*pre.m)
    b,c=complex(np.sqrt(I)),0j
    field=np.zeros(len(j),complex)
    factory = reflector if aperture is None else aperture
    values,U=factory(j,np.r_[wh,ws]/np.sqrt(2),width)
    # A non-even spatial density can have complex eigenvectors.
    adjoint = U.T if aperture is None else np.ascontiguousarray(U.conj().T)
    soft_back = slice(len(jh), len(jh)+len(js)//2)
    supplied = 0.
    soft_forward = slice(soft_back.stop, None)
    emitted = 0.
    dt=(t_end-np.pi)/steps
    rot=np.expm1(-.5j*dt*strength*values)
    drift=np.exp(-1j*abs(j)*dt)
    angles=[(np.sin(g*dt/2),-2*np.sin(g*dt/4)**2) for g in (192,catch)]
    jwh,jws=jh*wh,js*ws
    a_phase=np.exp(1j*j*q[0])
    b_phase=np.exp(1j*j*q[1])

    def reflect():
        nonlocal supplied
        if strength:
            local=a_phase*field
            change=adjoint@(rot*(U@local))
            # Translation symmetry gives the exact integrated canonical force.
            delta = 2*np.real(local.conj()*change)+abs(change)**2
            p[0] -= j@delta
            if aperture is not None:
                supplied += delta[soft_back].sum()/I
            field[:]+=a_phase.conj()*change

    catch_kick=0.
    def ports():
        nonlocal b,c,catch_kick,emitted
        b,k1=strip.port_step(b,field[hard],b_phase[hard],wh,jwh,angles[0])
        if aperture is not None:
            before = field[soft_forward].copy()
        c,k2=strip.port_step(c,field[soft],b_phase[soft],ws,jws,angles[1])
        if aperture is not None:
            after = field[soft_forward]
            emitted += np.vdot(after-before, after+before).real/I
        catch_kick+=k2
        p[1]+=k1+k2

    names=("separation","A_kick","catch_kick","stored","backward","forward_soft","B_source","B_total_kick")
    if aperture is not None:
        names += ("A_net_backward", "B_net_backward", "B_net_forward")
    def obs():
        result = np.array([q[0]-q[1]-row["d"],p[0]-initial[0],catch_kick,abs(c)**2/I,
                         np.sum(abs(field[soft][js<0])**2)/I,np.sum(abs(field[soft][js>0])**2)/I,
                         abs(b)**2/I,p[1]-initial[1]])
        if aperture is not None:
            result = np.r_[result, supplied, result[4]-supplied, emitted]
        return result
    last=obs()
    peak=0.
    max_return=0.
    err=np.zeros(3)
    work=0.
    e0=np.hypot(p,2.).sum()
    ref=None
    exit_sample = None
    def snapshot(x,t):
        return dict(eta=t,**dict(zip(names,x)))
    for i in range(1,int((np.pi-1e-5)/dt)+1):
        t=np.pi+i*dt
        ports()
        reflect()
        a=cycle.scale(t-dt/2)
        m=mg+line*abs(b)**2+soft_line*abs(c)**2
        masses=np.array([1.,m])
        work+=(np.hypot(p,cycle.scale(t)*masses)-np.hypot(p,cycle.scale(t-dt)*masses)).sum()
        energies=np.hypot(p,a*masses)
        q+=dt*p/energies
        field*=drift
        proper_dt=dt*a*a*m/energies[1]
        b*=np.exp(-1j*line*proper_dt)
        c*=np.exp(-1j*soft_line*proper_dt)
        a_phase=np.exp(1j*j*q[0])
        b_phase=np.exp(1j*j*q[1])
        reflect()
        ports()
        now=obs()
        if i%16==0:
            occ=abs(field)**2
            m=mg+line*abs(b)**2+soft_line*abs(c)**2
            energy=(np.hypot(p[0],cycle.scale(t))+np.hypot(p[1],cycle.scale(t)*m)
                    + abs(j)@occ + strength*(values@abs(U@(a_phase*field))**2)
                    + 2*np.real(192*b.conjugate()*(wh@(b_phase[hard]*field[hard]))
                                +catch*c.conjugate()*(ws@(b_phase[soft]*field[soft]))))
            err=np.maximum(err,[abs((occ.sum()+abs(b)**2+abs(c)**2)/I-1),
                                abs((p-initial).sum()+j@occ),abs(energy-e0-work)])
        if t-dt<t_ref<=t:
            ref=snapshot(last+(now-last)*(1-(t-t_ref)/dt),t_ref)
        if aperture is not None and exit_sample is None:
            # When the optical center of B leaves the nominal support of A.
            boundary = 2*np.pi-row["d"]+width
            if last[0] < boundary <= now[0]:
                f = (boundary-last[0])/(now[0]-last[0])
                exit_sample = snapshot(last+f*(now-last), t-dt+dt*f)
        if now[0]>=2*np.pi:
            frac=(2*np.pi-last[0])/(now[0]-last[0])
            end=snapshot(last+frac*(now-last),t-dt+dt*frac)
            break
        peak=max(peak,now[3])
        max_return=max(max_return,now[4])
        last=now
    else:
        raise ValueError("No reunion before crunch")
    h=row["launch"][1]
    result = dict(steps=steps,width=width,strength=strength,catch_g=catch,catch_line=soft_line,
                rank=len(values),reflection=ref,reunion=end,peak_catch=max(peak,end["stored"]),
                peak_backward=max(max_return,end["backward"]),errors=err.tolist(),
                joint=bool(end["stored"]>=.9 and abs(end["catch_kick"]+h)<=.05*h
                           and abs(end["A_kick"]-K-h)<=.05*(K+h)))
    if aperture is not None:
        result["exit"] = exit_sample
    return result


def run():
    cases=json.loads((geometry.OUT/"geometry.json").read_text())["cases"]
    results={}
    for key in ("original","0.5","shifted","0.802"):
        results[key]=evolve(cases[key])
    for name,args in (("fine",dict(steps=32768)),("point",dict(width=0.)),
                      ("no_reflector",dict(strength=0)),("no_catcher",dict(catch=0))):
        results[name]=evolve(cases["0.5"],**args)
    results["fine_802"] = evolve(cases["0.802"], steps=32768)
    (geometry.OUT/"return.json").write_text(json.dumps(results,indent=2)+"\n")


if __name__=="__main__":
    run()
