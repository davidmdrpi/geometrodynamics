"""Exact cosmological electrovac patch matched to the compact standing shell."""
import numpy as np
from scipy.integrate import cumulative_simpson, quad
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import beta, betainc

from .inner_horizon_flux import background
from .subgap_neck import reference


def primitive(f, x):
    if len(x) == 2:
        return np.array([0., .5*(x[1]-x[0])*sum(f)])
    return cumulative_simpson(f, x=x, initial=0.)


class Patch:
    def __init__(self, epsilon=.005, gap=.01, cut_fraction=1.):
        self.ref = ref = reference(gap)
        self.a, self.b, self.c = ref['squared_horizons']
        self.q, self.mu = ref['charge'], ref['mu']
        self.load = epsilon*ref['mass_gap']
        self.start, self.edge = np.sqrt(.3), np.sqrt(3.)
        if not 0 < cut_fraction <= 1:
            raise ValueError("extraction rays must start in the inner vacuum")
        self.cut = self.start*cut_fraction
        self.width = self.b-self.a
        self.roots = np.sqrt(np.sort(np.roots([1.,-2.,2*(self.mu+self.load),-2*self.q**2]).real))
        self.coeff = 1/self.fp(self.roots,self.load)
        self.kc = -.5/self.coeff[-1]
        self.re, g, f, _, _ = self.slice(self.edge)
        self.scale = g/f
        self.edge_gradient = -.5*g
        self.fe = f

    def F(self,r,m):
        s = r*r
        return (s-self.a)*(s-self.b)*(self.c-s)/(2*s*s)-m/s

    def fp(self,r,m):
        return 2*(self.mu+m)/r**3-4*self.q**2/r**5-r

    def slice(self,p):
        r = np.sqrt(self.b+self.width*p*p)
        g = self.width*p/r
        z = np.clip((p*p-.3)/2.7,0,1)
        m = self.load*betainc(9,9,z)
        f = self.F(r,m)
        field = np.sqrt(6*self.load*(z*(1-z))**8/(2.7*self.width*beta(9,9)*r*r))
        return r,g,f,m,field

    def initial(self,p):
        r,g,f,m,field = self.slice(p)
        scalar = .5*g*r**1.5*field/np.sqrt(f)
        return np.array([r, np.log(.5*g), -scalar, m]), .5*g/f, scalar

    def vacuum_cone(self,u):
        # H=-K(u)K(v), K signed and regular at the black-hole bifurcation.
        ra, rb, rc = np.sqrt([self.a,self.b,self.c])
        ka,kb,kc = self.ref['kappa']
        def labels(x):
            r=np.sqrt(self.b+self.width*x*x)
            smooth = (np.sqrt(self.width)/(r+rb)
                      *((r+ra)/(r-ra))**(kb/(2*ka))
                      *((r+rc)/(rc-r))**(kb/(2*kc)))
            k=x*smooth
            kp=smooth*(1+x*(self.width*x/r)*(-1/(r+rb)
                +kb/(2*ka)*(1/(r+ra)-1/(r-ra))
                +kb/(2*kc)*(1/(r+rc)+1/(rc-r))))
            return k,kp
        k,kp=labels(u)
        v,_=labels(self.cut)
        r,ratio=background(self.ref,np.arcsinh(-k*v))
        return np.array([r,np.log(np.exp(ratio)*kp*v/(2*kb)),0*u,0*u])

    def kruskal_edge(self,p):
        # On the fixed outgoing U=Ue, V/Ve=exp(-kc*Delta v_static).
        # Invert the tortoise using log distance before r rounds to rc.
        ra,rb,rc = self.roots
        distance0 = rc-self.re
        def shift(l):
            r=rc-distance0*np.exp(l)
            return (self.coeff[0]*np.log(((r-ra)/(r+ra))/((self.re-ra)/(self.re+ra)))
                  + self.coeff[1]*np.log(((r-rb)/(r+rb))/((self.re-rb)/(self.re+rb)))
                  + self.coeff[2]*(l+np.log((self.re+rc)/(r+rc))))
        advance=self.scale*(p-self.edge)
        l=0. if advance<=1e-13 else brentq(lambda l:2*shift(l)-advance,-1000.,1e-13)
        dist=distance0*np.exp(l)
        r=rc-dist
        f=(r*r-ra*ra)*(r*r-rb*rb)*(rc+r)*dist/(2*r**4)
        return np.array([r,np.log(-self.edge_gradient*f/self.fe),0.,self.load])

    def rhs(self,u,state,k0,theta0):
        r,lognu,zeta,m=state
        nu=-np.exp(lognu)
        F=self.F(r,m)
        logratio=primitive(zeta*zeta/(3*r*r*nu),u)
        if np.min(logratio)<-200 or not np.all(np.isfinite(state)):
            raise ArithmeticError('unresolved ingoing expansion ratio')
        k=k0*np.exp(logratio)
        lam=k*F
        theta=theta0-primitive(1.5*lam*zeta/r,u)
        return np.array([lam,k*self.fp(r,m),-1.5*nu*theta/r,theta*theta/(3*k)]),k,theta


def axis(start,stop,density):
    return np.linspace(start,stop,max(1,int(np.ceil((stop-start)*density)))+1)


def advance(p,q,stage):
    """RK4 in the actual null coordinate, using unit-interval stage derivatives."""
    h=q-p
    def rhs(w,increment):
        return stage(w,h,increment)
    a=rhs(0.,0.)
    b=rhs(.5,a/2)
    c=rhs(.5,b/2)
    d=rhs(1.,c)
    return (a+2*b+2*c+d)/6


def exterior(model,n,end,diagnostic=False):
    lo,edge=model.cut,model.edge
    first=axis(lo,edge,n)
    labels=np.r_[first,axis(edge,end,n)[1:]]
    u=axis(-lo,lo,n)
    y=model.vacuum_cone(u)
    rows=[]
    checks=[]
    def row(p,y,k,theta):
        r,ln,z,m=y[:,-1]
        return [p,r,ln,z,m,k[-1],theta[-1]]
    _,k,t=model.rhs(u,y,*model.initial(lo)[1:])
    rows.append(row(lo,y,k,t))
    for p,q in zip(labels,labels[1:]):
        inside=q<=edge
        def stage(w,h,dy):
            trial=y+dy
            if inside:
                v=p+w*h
                foot,k0,t0=model.initial(v)
                if w:
                    side=np.column_stack((foot,trial))
                    return h*model.rhs(np.r_[-v,u],side,k0,t0)[0][:,1:]
                return h*model.rhs(u,trial,k0,t0)[0]
            # Advance in cosmological V. The Jacobian is evaluated at each
            # stage; differences of exponentially close endpoints use expm1.
            fraction=-np.expm1(-model.kc*model.scale*h)
            factor=1-w*fraction
            v=p-np.log(factor)/(model.kc*model.scale)
            trial=trial.copy()
            trial[:,0]=model.kruskal_edge(v)
            ks=fraction/(2*model.kc*factor)
            return model.rhs(u,trial,ks,0.)[0]
        y=y+advance(p,q,stage)
        if inside:
            foot,k0,t0=model.initial(q)
            y=np.column_stack((foot,y))
            u=np.r_[-q,u]
        else:
            y[:,0]=model.kruskal_edge(q)
            k0,t0=model.scale/2,0.
        _,k,t=model.rhs(u,y,k0,t0)
        rows.append(row(q,y,k,t))
        if diagnostic and q>edge:
            residual=lapse_check(model,u,y,k,t)/model.scale
            radial=model.F(y[0],y[3])*y[2]**2/(-3*np.exp(y[1]))
            inward=y[3,0]+primitive(radial,u)[-1]
            checks.append([q,np.max(abs(residual[2:-2])),y[0,np.argmax(abs(residual[2:-2]))+2],
                           inward,y[3,-1],np.max(abs(y[0]-y[0,0]+primitive(np.exp(y[1]),u)))])
    if diagnostic:
        return np.array(rows),np.array(checks)
    return np.array(rows)


def lapse_check(model,u,y,k,t):
    """Residual of the unused lapse wave equation in areal gauge.

    Differentiate kF_r across the cone; the derivative in the other null
    direction follows from the scalar, radius and expansion evolution.
    """
    r,ln,z,m=y
    nu=-np.exp(ln)
    f=model.F(r,m)
    fp=model.fp(r,m)
    C=.5+3*(model.mu+m)/r**4-10*model.q**2/r**6
    # H=log(-4*k*nu).  H_p=(log k)_p+k*F_r.  Use a centered
    # directional difference on the separately reconstructed lapse ratio.
    # The p-only normalization drops out of the subsequent u derivative.
    dt=1e-5
    rhs=np.array([k*f,k*fp,-1.5*nu*t/r,t*t/(3*k)])
    def integrand(trial):
        rad,lognu,scalar,_=trial
        return -scalar**2*np.exp(-lognu)/(3*rad**2)
    dlog=primitive((integrand(y+dt*rhs)-integrand(y-dt*rhs))/(2*dt),u)
    hp=dlog+k*(fp-fp[0])+(k-k[0])*fp[0]
    hup=np.gradient(hp,u,edge_order=2)
    return (hup+2*k*nu*C+z*t/r**3)/nu



def interior(model,segment,opposite=None):
    """Evolve the characteristic rectangle from two rays of the standing shell."""
    u=segment[:,0]
    data=CubicSpline(u,segment[:,1:],axis=0)
    _,r,ln,z,m,k,t=segment.T
    # Reflection exchanges the two null tangents and reverses the scalar.
    nu=k*model.F(r,m)
    if max(nu)>=0:
        raise ArithmeticError('reflected incoming ray leaves the trapped patch')
    y=(np.array([r.copy(),np.log(-nu),-t.copy(),m.copy()])
       if opposite is None else opposite.copy())
    if y.shape != (4,len(u)) or not np.isfinite(y).all():
        raise ValueError("invalid transverse segment")
    r0=r[0]
    eta=np.arcsin(np.sqrt((r0*r0-model.a)/model.width))
    tau=quad(lambda w: np.sqrt(2*(model.a+model.width*np.sin(w)**2)/
                       (model.c-model.a-model.width*np.sin(w)**2)),eta,np.pi/2)[0]
    history=[]
    def measure(i):
        p=u[i]
        _,k,t=model.rhs(u,y,*segment[i,-2:])
        r,ln,z,m=y
        nu=-np.exp(ln)
        lam=k*model.F(r,m)
        lapse=np.sqrt(-4*k[i]*nu[i])
        speed=(nu[i]+lam[i])/lapse
        stress=2*(z[i]**2+t[i]**2)/(r[i]**3*lapse**2)
        acc=-model.fp(r[i],m[i])/2-r[i]*stress/6
        # Second mass path starts at the actual exterior extraction ray.
        m2=m[0]+primitive(model.F(r,m)*z*z/(3*nu),u)[i]
        net=t[i]**2/(3*k[i])+model.F(r[i],m[i])*z[i]**2/(3*nu[i])
        if i>=4 and p>model.edge:
            inner_max=max(abs(lapse_check(model,u,y,k,t)[2:i])/model.scale)
        else:
            inner_max=0.
        return np.array([p,r[i],speed,lapse,m[i],m2,acc,net,
                         abs(lam[i]-nu[i])/abs(nu[i]),t[i],z[i],k[i],inner_max])
    prev=measure(0)
    velocity=prev[2]
    mass=prev[4]
    history.append(np.r_[tau,velocity,mass,prev])
    for i,(p,q) in enumerate(zip(u,u[1:]),1):
        def stage(w,h,dy):
            incoming=data(p+w*h)
            trial=(y+dy).copy()
            trial[:,0]=incoming[:4]
            return h*model.rhs(u,trial,*incoming[-2:])[0]
        y=y+advance(p,q,stage)
        y[:,0]=segment[i,1:5]
        now=measure(i)
        h=(q-p)/2
        tau+=h*(prev[3]+now[3])
        velocity+=h*(prev[3]*prev[6]+now[3]*now[6])
        mass+=h*(prev[7]+now[7])
        history.append(np.r_[tau,velocity,mass,now])
        prev=now
    return np.array(history)
