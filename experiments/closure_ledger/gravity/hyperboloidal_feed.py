"""Spacelike evolution of #373's shell with a horizon-penetrating electrovac collar."""
import numpy as np
from scipy.integrate import solve_ivp, simpson

from .inner_horizon_flux import background
from .kruskal_shell import Patch


def collar_chart(model, time, y):
    """Outgoing static offset, incoming Kruskal label and chart determinant.

    y=1-exp[-kc*(v_static-v_edge)] on the static side. The displayed
    expressions extend smoothly to y=1 and a neighborhood beyond it.
    """
    kc, scale = model.kc, model.scale
    norm = 1+time*y
    redshift = np.exp(-kc*scale*time)
    outgoing = -y/(kc*norm)
    incoming = -redshift*(1-y)
    det = redshift*(y*y/kc+scale*(1-y))/norm**2
    return outgoing,incoming,det


def height(model, u):
    """v=T+h(u). The populated part starts on the original time-symmetric slice."""
    cut = model.cut
    d = np.maximum(u+cut, 0.)
    e = np.exp(-d/(.2*cut))
    h = np.where(u <= -cut, -u, cut-.2*d-.16*cut*(1-e))
    slope = np.where(u <= -cut, -1., -.2-.8*e)
    return h, slope


def initial_state(model, u, h):
    """The bent inner, empty part of the initial cut is known exact electrovac."""
    ka,kb,kc = model.ref['kappa']
    ra,rb,rc = np.sqrt([model.a,model.b,model.c])
    def label(p):
        r = np.sqrt(model.b+model.width*p*p)
        smooth = (np.sqrt(model.width)/(r+rb)*((r+ra)/(r-ra))**(kb/(2*ka))
                  *((rc+r)/(rc-r))**(kb/(2*kc)))
        dl = model.width*p/r*(-1/(r+rb)+kb/(2*ka)*(1/(r+ra)-1/(r-ra))
                              +kc**-1*kb/2*(1/(rc+r)+1/(rc-r)))
        return p*smooth, smooth*(1+p*dl)
    y = np.zeros((6,len(u)))
    matter = u <= -model.cut
    base,k,theta = model.initial(-u[matter])
    y[:4,matter],y[4,matter],y[5,matter] = base,np.log(k),theta
    ku,du = label(u[~matter])
    kv,dv = label(h[~matter])
    r,ratio = background(model.ref,np.arcsinh(-ku*kv))
    y[0,~matter] = r
    y[1,~matter] = ratio+np.log(du*kv/(2*kb))
    y[4,~matter] = np.log(dv/(2*kb*kv))
    return y


def boundary(model, end):
    """Advance log(rc-r_edge) in T. No V_c step or inverse Kruskal map."""
    ra,rb,rc = model.roots
    def factor(r):
        return (r*r-ra**2)*(r*r-rb**2)*(rc+r)/(2*r**4)
    def rhs(_,l):
        return -.5*model.scale*factor(rc-np.exp(l))
    sol = solve_ivp(rhs,(0,end),[np.log(rc-model.re)],method='DOP853',
                    dense_output=True,rtol=2e-13,atol=1e-14)
    if not sol.success:
        raise ArithmeticError(sol.message)
    def values(t):
        l = sol.sol(t)[0]
        r = rc-np.exp(l)
        return r,l+np.log(-model.edge_gradient*factor(r)/model.fe)
    return values


def upwind(f, du):
    deriv = np.gradient(f,du,axis=-1,edge_order=2)
    deriv[:,2:-1] = (f[:,:-3]-6*f[:,1:-2]+3*f[:,2:-1]+2*f[:,3:])/(6*du)
    return deriv


def exterior(model, cells, end, cone=None, peak_nodes=False):
    u = np.linspace(-model.edge,model.cut,cells+1)
    du = u[1]-u[0]
    h,slope = height(model,u)
    y = initial_state(model,u,h)
    total = end-h[-1]
    steps = int(np.ceil(total/(.65*du*min(abs(slope)))))
    dt = total/steps
    times = np.linspace(0,total,steps+1)
    edge_r,edge_ln = boundary(model,total)(np.arange(2*steps+1)*(dt/2))
    def impose(z,i):
        z[:,0] = [edge_r[i],edge_ln[i],0.,model.load,np.log(model.scale/2),0.]
    def rhs(z,i):
        impose(z,i)
        r,ln,zeta,m,b,theta = z
        k = np.exp(b)
        nu = -np.exp(ln)
        lam = k*model.F(r,m)
        db,dtheta = upwind(z[4:],du)
        return np.array([lam,k*model.fp(r,m),-1.5*nu*theta/r,theta**2/(3*k),
                         (db-zeta**2/(3*r*r*nu))/slope,(dtheta+1.5*lam*zeta/r)/slope])
    corner = model.vacuum_cone(np.array([model.cut]))[:,0]
    trace = [[model.cut,*corner,model.initial(model.cut)[1],0.]]
    sheet = np.full((7,len(u)),np.nan)
    for j,T in enumerate(times[:-1]):
        a = rhs(y,2*j)
        b = rhs(y+dt*a/2,2*j+1)
        c = rhs(y+dt*b/2,2*j+1)
        d = rhs(y+dt*c,2*j+2)
        new = y+dt*(a+2*b+2*c+d)/6
        impose(new,2*j+2)
        label = times[j+1]+h[-1]
        if label>model.cut+1e-12:
            trace.append([label,*new[:4,-1],np.exp(new[4,-1]),new[5,-1]])
        if cone is not None:
            w = (cone-h-T)/dt
            take = (w>=-1e-12)&(w<=1+1e-12)
            if np.any(take):
                weight = w[take]
                interpolated = (1-weight)*y[:,take]+weight*new[:,take]
                sheet[:6,take] = interpolated
                r,ln,zeta,m,beta,_ = interpolated
                # H_v = (log k)_T + k F_r at fixed outgoing label.
                db = (1-weight)*a[4,take]+weight*rhs(new,2*j+2)[4,take]
                sheet[6,take] = db+np.exp(beta)*model.fp(r,m)
        y = new
    trace = np.asarray(trace)
    if not np.all(np.isfinite(trace)):
        raise ArithmeticError('nonfinite extraction trace')
    if cone is None:
        return trace
    if not np.isfinite(sheet).all():
        raise ValueError('requested cone outside spacelike evolution')
    r,ln,zeta,m,beta,theta,hv = sheet
    nu,k = -np.exp(ln),np.exp(beta)
    curvature = .5+3*(model.mu+m)/r**4-10*model.q**2/r**6
    residual = (np.gradient(hv,u,edge_order=2)+2*k*nu*curvature+zeta*theta/r**3)/model.scale
    inward = m[0]+simpson(model.F(r,m)*zeta**2/(3*nu),x=u)
    sl = slice(2,-2)
    result = dict(label=cone,undivided_max=float(max(abs(residual[sl]))),
                divided_max=float(max(abs(residual[sl]/nu[sl]))),
                inward_mass=inward,ray_mass=m[-1])
    if peak_nodes:
        for name,values in [('undivided_peak',residual),('divided_peak',residual/nu)]:
            i=2+int(np.argmax(abs(values[sl])))
            result[name]=dict(index=i,r=r[i],nu=nu[i],undivided=residual[i],divided=residual[i]/nu[i])
    return result
