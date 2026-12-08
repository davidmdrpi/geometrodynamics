"""Retarded monopole response and prepared incoming waves on the conformal S^3."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, trapezoid

OUT = Path(__file__).resolve().parents[1]/"runs/20261202_chase_bridge"
B, R, WIDTH, CHASE, DELAY = .08, .25, .14, .8, .25
ENERGY = 4*np.pi*(5*np.pi**2/(8*WIDTH))  # integral of F'² for F=sin⁴


def pulse(s):
    k = np.pi/WIDTH
    angle = k*np.clip(s, 0, WIDTH)
    inside = (s>0)&(s<WIDTH)
    return (np.where(inside, np.sin(angle)**4, 0.),
            np.where(inside, 4*k*np.sin(angle)**3*np.cos(angle), 0.))


def free(t, r, start):
    fm, pm = pulse(t-start-r)
    fp, pp = pulse(t-start+r)
    field = (fm-fp)/np.sin(r)
    return field, (pm-pp)/np.sin(r), (-pm-pp-field*np.cos(r))/np.sin(r)


def shell_drive(t, separation, start):
    if separation==0:
        return free(t,B,start)[1]
    # Angular average of the incident time derivative over the mouth shell.
    near,far=abs(separation-B),separation+B
    s=t-start
    return (pulse(s-near)[0]-pulse(s-far)[0]+pulse(s+near)[0]-pulse(s+far)[0]) / (
        2*np.sin(B)*np.sin(separation))


class Port:
    def __init__(self,t,offset,waves,mode):
        self.t=t
        self.offset=offset
        incident=sum(shell_drive(t,abs(x-offset),start) for x,start in waves)
        c,feedback={'off':(0.,0.),'matched':(1.,.5),'reflecting':(2.,1.)}[mode]
        j=c*incident
        lag=round(2*B/(t[1]-t[0]))
        if not np.isclose(t[lag],2*B):
            raise ValueError("the echo time must lie on this time grid")
        for i in range(lag,len(t),lag):
            length=min(lag,len(t)-i)
            j[i:i+length]+=feedback*j[i-lag:i-lag+length]
        self.j=j
        self.integral=cumulative_trapezoid(j,t,initial=0)
        self.power=4*np.pi*np.sin(B)**2*j**2/2 if mode=='matched' else np.zeros_like(t)

    def sample(self,values,t):
        return np.interp(t,self.t,values,left=0.)

    def field(self,t,r):
        near=t-abs(r-B)
        far=t-r-B
        j1=self.sample(self.j,near)
        j2=self.sample(self.j,far)
        pref=-.5*np.sin(B)/np.sin(r)
        field=pref*(self.sample(self.integral,near)-self.sample(self.integral,far))
        return field, pref*(j1-j2), pref*(-np.sign(r-B)*j1+j2)-field/np.tan(r)

    def at_old_focus(self):
        if self.offset==0:
            return -np.sin(B)*self.sample(self.j,self.t-B)
        return self.field(self.t,abs(self.offset))[0]


def coordinates(separation,r,mu):
    cosd=np.cos(separation)*np.cos(r)+np.sin(separation)*np.sin(r)*mu
    d=np.arccos(np.clip(cosd,-1,1))
    dr=(np.cos(separation)*np.sin(r)-np.sin(separation)*np.cos(r)*mu)/np.sin(d)
    angular=np.sin(separation)*np.sqrt(1-mu**2)/np.sin(d)
    return d,dr,angular


def projected(t,r,mu,origin,offset,evaluate):
    d,dr,angular=coordinates(offset-origin,r,mu)
    f,ft,fd=evaluate(t,d)
    return np.array([f,ft,fd*dr,fd*angular])


def sphere_fields(t,r,mu,origin,waves,port):
    incoming=sum(projected(t,r,mu,origin,x,lambda t,d:free(t,d,s)) for x,s in waves)
    secondary=projected(t,r,mu,origin,port.offset,port.field)
    return incoming,secondary


def surface(t,origin,waves,port,n):
    nodes,weights=np.polynomial.legendre.leggauss(n)
    groups=[]
    for low,high in [(-1.,-.5),(-.5,1.)]:
        mu=low+(1+nodes)*(high-low)/2
        area=2*np.pi*np.sin(R)**2*weights*(high-low)/2
        fields=sphere_fields(t[:,None],R,mu,origin,waves,port)
        (_,it,ir,_),(_,st,sr,_)=fields
        groups.append(np.array([(-it*ir)@area,(-st*sr)@area,(-(it*sr+st*ir))@area]))
    cap=groups[0]
    return (cap+groups[1]).sum(axis=0),cap


def interior_energy(t,origin,waves,port,n):
    nodes,w=np.polynomial.legendre.leggauss(n)
    total=0.
    # Split at the thin shell's derivative jump if it is enclosed.
    edges=[0.,B,R] if origin==port.offset else [0.,R]
    for lo,hi in zip(edges,edges[1:]):
        r=(lo+(hi-lo)*(1+nodes)/2)[:,None]
        a,b=sphere_fields(t,r,nodes,origin,waves,port)
        density=.5*np.sum((a+b)**2,axis=0)
        total+=np.pi*(hi-lo)*np.dot(w,np.sin(r[:,0])**2*(density@w))
    return total


def integrate(t,y,lo,hi):
    use=(t>=lo-1e-12)&(t<=hi+1e-12)
    return trapezoid(y[use],t[use])/ENERGY


def measure(name,waves,mode,offset,dt,n):
    t=np.linspace(0,3.1,round(3.1/dt)+1)
    port=Port(t,offset,waves,mode)
    flux,cap=surface(t,0.,waves,port,n)
    power=port.power
    remote=np.interp(t-DELAY,t,power,left=0.)
    cable=cumulative_trapezoid(power-remote,t,initial=0)
    received=cumulative_trapezoid(remote,t,initial=0)
    delayed_storage=cumulative_trapezoid(power,t,initial=0)
    direct_storage=delayed_storage-np.interp(t-DELAY,t,delayed_storage,left=0.)
    work=integrate(t,power,0,3.1)
    balances=[]
    for origin in sorted({0.,offset}):
        outward=flux if origin==0 else surface(t,origin,waves,port,n)[0]
        delta=interior_energy(t[-1],origin,waves,port,n)-interior_energy(t[0],origin,waves,port,n)
        balances.append(abs(integrate(t,outward,0,3.1)+delta/ENERGY+(work if origin==offset else 0.)))
    focus=port.at_old_focus()
    for x,start in waves:
        focus+=free(t,abs(x),start)[0] if x else -2*pulse(t-start)[1]
    cap_energy=[integrate(t,y,0,3.1) for y in cap]
    # For an outer detector a secondary pulse can reach the near rim before
    # it reaches a sphere's far rim. This bound is for the centered setup.
    before_secondary=t<1-B+(R-B)-1e-9
    out=dict(prefront=integrate(t,flux,0,.74),prefront_abs=integrate(t,abs(flux),0,.74),
             prefront_work=integrate(t,power,0,.74),reexpansion=integrate(t,flux,1.05,1.19),
             work=work,received=received[-1]/ENERGY,stored=cable[-1]/ENERGY,
             line_error=max(abs(cable-direct_storage))/ENERGY,
             balance_error=max(balances),cap_incident=cap_energy[0],cap_scattered=cap_energy[1],
             cap_interference=cap_energy[2],cap_change=cap_energy[1]+cap_energy[2],
             peak_focus=max(abs(focus)),early_secondary=max(abs(cap[1,before_secondary]))/ENERGY)
    history=[dict(case=name,t=round(t[i],6),eta=round(t[i]+2.7,6),outward=flux[i]/ENERGY,
                  forward_interference=cap[2,i]/ENERGY,port_power=power[i]/ENERGY,
                  remote_power=remote[i]/ENERGY,old_focus_field=focus[i]) for i in range(0,len(t),round(.01/dt))]
    return out,history


def run(out=OUT):
    e=(1.,0.)
    chase=(0.,CHASE)
    cases=[('incident',[e],'off',0.),('bridge',[e],'matched',0.),('reflector',[e],'reflecting',0.),
           ('chase',[e,chase],'matched',0.),('moved_chase',[e,chase],'matched',-.45),
           ('isolated_free',[chase],'off',0.),('isolated_moved',[chase],'matched',-.45)]
    rows={}
    changes={}
    traces=[]
    for name,waves,mode,x in cases:
        base,_=measure(name,waves,mode,x,.001,32)
        rows[name],series=measure(name,waves,mode,x,.0005,64)
        traces.extend(series)
        # Compare all integrated energy outputs, normalized by the free flash energy.
        keys=('prefront','prefront_abs','prefront_work','reexpansion','work','received','stored',
              'cap_incident','cap_scattered','cap_interference','cap_change')
        changes[name]=max(abs(base[k]-rows[name][k]) for k in keys)
    b,c,m,ref=[rows[k] for k in ('bridge','chase','isolated_moved','reflector')]
    checks=dict(quiet=max(b['prefront_abs'],b['prefront_work'],b['early_secondary'])<1e-9,
                precursor=c['prefront']<-.01,moved=m['prefront']<0<m['reexpansion'],
                forward=b['cap_interference']<0 and ref['cap_interference']<0,
                absorption=b['work']>0 and ref['work']==0,
                budget=max(r['balance_error'] for r in rows.values())<1e-4,
                line=max(r['line_error'] for r in rows.values())<1e-4,
                refinement=max(changes.values())<1e-4)
    result=dict(checks={k:bool(v) for k,v in checks.items()},cases=rows,changes=changes)
    out.mkdir(exist_ok=True,parents=True)
    (out/'result.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    with (out/'flux.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=traces[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(traces)
    return result


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
