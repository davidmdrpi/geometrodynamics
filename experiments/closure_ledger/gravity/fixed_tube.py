"""Areal, spacelike exterior with a clock normalized on a fixed exterior sphere."""
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
from scipy.optimize import brentq
from scipy.special import beta, betainc

from .kruskal_shell import Patch


def smoothstep(x):
    x = np.clip(x,0.,1.)
    return x**3*(10+x*(-15+6*x))


class FixedTube:
    def __init__(self, gap, epsilon, cells, tube_fraction=.18, inner_fraction=.002):
        self.model = m = Patch(epsilon,gap)
        self.a,self.b,self.c = a,b,c = np.sqrt([m.a,m.b,m.c])
        self.R = np.sqrt(m.b+tube_fraction*m.width)
        self.inner_w = 2.5*np.sqrt(-m.F(np.sqrt((m.a+m.b)/2),0.))
        rmin = a+inner_fraction*(b-a)
        rmax = c+.005
        x = np.linspace(0.,1.,cells+1)
        stretch = 5.
        self.r = rmin+(rmax-rmin)*np.sinh(stretch*x)/np.sinh(stretch)
        self.dr = (rmax-rmin)*stretch*np.cosh(stretch*x)/(cells*np.sinh(stretch))
        self.w = self.shift(self.r)
        self.weights = np.diff(self.r)/2
        self.iR = np.searchsorted(self.r,self.R)
        self.Rfrac = (self.R-self.r[self.iR-1])/(self.r[self.iR]-self.r[self.iR-1])
        rad=self.r
        z=np.clip((rad**2-m.b-.3*m.width)/(2.7*m.width),0,1)
        mass=m.load*betainc(9,9,z)
        G=np.sqrt(self.w**2+m.F(rad,mass))
        field=np.sqrt(6*m.load*(z*(1-z))**8/(2.7*m.width*beta(9,9)*rad**2))
        self.initial=np.array([field/G,np.zeros_like(rad),mass])
        # In inner vacuum v_static = T + H(r) on the initial slice.
        coeff=1/m.fp(np.array([a,b,c]),0.)
        def tort(r):
            roots=np.array([a,b,c])
            return np.dot(coeff,np.log(abs((r-roots)/(r+roots))))
        def dvdr(r):
            w=self.shift(r)
            g=np.sqrt(w*w+m.F(r,0.))
            return 1/(g*(g+w))
        def offset(r):
            return tort(self.R)+quad(dvdr,self.R,r,points=[b],epsabs=1e-11)[0]-tort(r)
        self.corner=brentq(offset,rmin,np.nextafter(b,a),xtol=1e-15)
        self.base_geom = self.geometry(self.initial)
        self.dt = .55*np.min(self.dr/(self.base_geom[1]*(abs(self.w)+self.base_geom[0])))

    def shift(self,r):
        return (self.inner_w*(1-smoothstep((r-self.b)/(self.R-self.b)))
                -.14*smoothstep((r-self.model.re-.01)/(self.c-self.model.re-.025)))

    def geometry(self,y):
        phi,P,mass=y
        r,w=self.r,self.w
        F=self.model.F(r,mass)
        G2=w*w+F
        if np.min(G2)<=0:
            raise ArithmeticError('areal spacelike chart failure')
        G=np.sqrt(G2)
        X,Y=G*P/r**3,G*phi
        mr=r**3/3*(X*X+Y*Y+2*w/G*X*Y)
        slope=(mr/(2*r*r)+r*(X*X+Y*Y)/6)/G2
        integral=np.r_[0.,np.cumsum((slope[:-1]+slope[1:])*self.weights)]
        i=self.iR
        lognorm=integral[i-1]+self.Rfrac*(integral[i]-integral[i-1])
        N=G*np.exp(integral-lognorm)
        if F[0]>=0 or F[-1]>=0:
            raise ArithmeticError('exterior boundary has incoming characteristics')
        return G,N,X,Y,mr

    def slopes(self,f):
        out=np.gradient(f,axis=1,edge_order=2)
        out[:,2:-2]=(f[:,:-4]-8*f[:,1:-3]+8*f[:,3:-1]-f[:,4:])/12
        return out/self.dr

    def ray_values(self,y,geometry,ray):
        r,l=ray
        if not self.r[0]<r<self.R:
            raise ArithmeticError('extraction ray outside strip')
        G,N,X,Y,mr=geometry
        vals=[np.interp(r,self.r,v) for v in (N,X,Y,y[2])]
        lapse,normal,spatial,mass=vals
        w=self.shift(r)
        g=np.sqrt(w*w+self.model.F(r,mass))
        k=lapse/(g+w)
        nu=-np.exp(l)
        z=r**1.5*(normal-spatial)*nu/(-w-g)
        t=r**1.5*lapse*(normal+spatial)
        return np.array([r,l,z,mass,k,t]), np.array([k*self.model.F(r,mass),k*self.model.fp(r,mass)])

    def rhs(self,y,ray):
        G,N,X,Y,mr = geom = self.geometry(y)
        r,w=self.r,self.w
        phi,P,mass=y
        flux=np.array([N*(X+w*phi),N*(r**3*Y+w*P)])
        grad=self.slopes(flux)
        # Sixth-difference dissipation for the two propagating scalar fields.
        grad[:,3:-3]+=(.12*(N*(abs(w)+G)/self.dr)[3:-3]/64*
                       np.diff(y[:2],n=6,axis=1))
        mt=N*r**3/(6*G)*((G+w)**2*(X+Y)**2-(G-w)**2*(X-Y)**2)
        trace,ray_rhs=self.ray_values(y,geom,ray)
        return np.vstack([grad,mt]),ray_rhs,trace

    def evolve(self,end,spacing=.08,observer=None):
        y=self.initial.copy()
        r0=self.corner
        w=self.shift(r0)
        g=np.sqrt(w*w+self.model.F(r0,0.))
        N=np.interp(r0,self.r,self.base_geom[1])
        ray=np.array([r0,np.log(-N*self.model.F(r0,0.)/(g+w))])
        times=np.linspace(0.,end,1+int(np.ceil(end/spacing)))
        trace=[[0.,*self.ray_values(y,self.base_geom,ray)[0]]]
        # Save ingoing null travel speeds only between the extraction ray and
        # the fixed sphere. These locate the originating tube-clock readings.
        stop=self.iR+1
        speeds=np.empty((len(times),stop))
        G,N,*_=self.base_geom
        speeds[0]=(N*(self.w+G))[:stop]
        if observer is not None:
            observer(0.,y,self.base_geom)
        for index,(p,q) in enumerate(zip(times,times[1:]),1):
            steps=int(np.ceil((q-p)/self.dt))
            dt=(q-p)/steps
            for _ in range(steps):
                a,ar,_=self.rhs(y,ray)
                b,br,_=self.rhs(y+dt*a/2,ray+dt*ar/2)
                c,cr,_=self.rhs(y+dt*b/2,ray+dt*br/2)
                d,dr,_=self.rhs(y+dt*c,ray+dt*cr)
                y+=dt*(a+2*b+2*c+d)/6
                ray+=dt*(ar+2*br+2*cr+dr)/6
            geom=self.geometry(y)
            if observer is not None:
                observer(q,y,geom)
            G,N,*_=geom
            speeds[index]=(N*(self.w+G))[:stop]
            trace.append([q,*self.ray_values(y,geom,ray)[0]])
        G,N,X,Y,mr=self.geometry(y)
        integrated=y[2,0]+cumulative_trapezoid(mr,self.r,initial=0.)
        diagnostics=dict(max_mass_error=max(abs(integrated-y[2])),load=self.model.load,
                         min_G=min(G),corner=self.corner,dt=self.dt)
        return np.array(trace),diagnostics,(self.r[:stop],times,speeds)


def tube_reading(T, r, R, travel):
    """Follow the past ingoing ray to the fixed tube; its v_R equals T there."""
    grid,times,speeds=travel
    j=min(len(times)-1,np.searchsorted(times,T))
    while j>0:
        t=times[j-1]
        dt=T-t
        def speed(radius,frac):
            return ((1-frac)*np.interp(radius,grid,speeds[j-1])
                    +frac*np.interp(radius,grid,speeds[j]))
        frac=dt/(times[j]-t)
        mid=r+dt*speed(r,frac)/2
        previous=r+dt*speed(mid,frac/2)
        if previous>=R:
            return T-dt*(R-r)/(previous-r)
        T,r,j=t,previous,j-1
    return None
