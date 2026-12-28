"""Check the joint barriers, analytic entry, and propagation of both constraints."""
from copy import deepcopy
import json

import numpy as np
import pytest
import sympy as s

from experiments.closure_ledger import vortex_continuation_probe as probe
from geometrodynamics.bulk import vortex_continuation as cont

Q = cont.Q
ARCHIVE = probe.ROOT/"runs/20261227_vortex_continuation_probe/probe.json"


@pytest.mark.parametrize("index", (0, 1))
def test_joint_margins_and_analytic_entry(index):
    archive = json.loads(ARCHIVE.read_text())
    row = archive["local"][index]
    assert not archive["original_launch_certified"]
    assert probe.assess(row["data"]) == row
    assert row["certified"] and row["positive"]
    assert all(isinstance(x, Q) and x > 0 for x in cont.margins(index).values())
    assert max(cont.small_terms()) < Q("4e-15")
    wall, pull, variation, _ = cont.potentials(index, True)
    assert wall < Q(".00575") and pull < Q(".00655") and variation < Q(".000012")
    bounds = cont.certificate(row["data"], index)
    assert all(isinstance(x, Q) for x in bounds.values())
    assert bounds["sigma_correction"] < Q("1.6e-9")
    assert bounds["lapse_correction"] < Q("1.2e-10")
    limits = cont.delay_intervals(row["data"], index)
    assert Q(".168") < limits["delay_min"] < limits["delay_max"] < Q(".199")
    assert Q("7.7") < limits["pole_min"] < limits["pole_max"] < 10
    assert bounds["lipschitz"] < Q(".0011")
    assert Q(1, 100)**5/120/(1-Q(1, 100)) < Q("1e-12")


@pytest.mark.parametrize("field,i,n,value,error", [
    ("positions", 1, 0, ".01", "geometry"),
    ("velocities", 2, 0, ".25", "axis velocities"),
    ("velocities", 3, 0, ".731", "constraint contraction"),
    ("positions", 7, 1, ".001", "electric slope"),
    ("positions", 4, 4, ".000002", "entry coefficients"),
    ("velocities", 7, 3, "1e-10", "electric norm"),
])
def test_bad_data_fail_closed(field, i, n, value, error):
    data = deepcopy(json.loads(ARCHIVE.read_text())["local"][0]["data"])
    data[field][i][n] = value
    with pytest.raises(ValueError, match=error):
        cont.certificate(data, 0)


def test_invisible_fifth_order():
    # Adding this to v_G changes only y^6 and above in the two constraints.
    delta = Q(".00001")
    assert 25*delta > cont.B[5]
    assert delta*4**5 < Q(".011")
    assert delta*(9*cont.T_MAX/cont.RHO)**5 < Q("1e-80")



def test_axis_lapse_substitution():
    # At zero the angular gradient equals the G gradient and A_t energy vanishes.
    w, r, s2, w2, r2, vacuum, wall, field, sigma, curve, grad, mass, vec, kin = (
        s.symbols("w r s2 w2 r2 vacuum wall field sigma curve grad mass vec kin"))
    L = w+3*r
    W = (2*w2+3*r2-w*L+(vacuum-wall)/2+3*field/4+grad+mass/4+3*vec/4)
    R = r2-r*L+(vacuum+wall)/2-field/4+sigma-2*curve+mass/4-vec/4
    S = (vacuum-wall+field/2-kin-W-3*R+2*w2-w*w-3*r*r+grad+mass/2+vec/2)/2
    ham = (-3*w2-6*r2+s2+3*curve+w*L+3*r*(r+w)-vacuum
           -(wall+field+3*sigma+kin+2*grad+mass+vec)/2)
    assert s.expand(s2+S-w2-W-ham) == 0


def test_constraints_propagate_symbolically():
    # Absolute fields, before extracting the simple zeros at the axis.
    q,u,v,xx,tx,xxx,txx = [s.symbols(name+'0:8') for name in ('q','t','x','d','b','c','a')]
    S,W,R,C,A,G,P,B=q
    st,wt,rt,ct,at,gt,pt,bt=u
    sx,wx,rx,cx,ax,gx,px,bx=v
    F,mu,h,k,m2,L,alpha,g0,H0=s.symbols('F mu h k m2 L alpha g0 H0')
    N=s.exp(2*S)
    inv=s.exp(-6*R)
    f=s.exp(-2*W)
    time,vol=wt+3*rt,wx+3*rx
    vac=N*(L+alpha*(G**2-g0)**2)
    H=N*inv*H0
    mass=mu*N*P**2
    J=B-h*P
    flux=N*inv*J**2
    vector=inv*(bt**2-bx**2)/m2
    field=f*(ax**2-at**2)
    cur=N*s.exp(-2*R)
    wind=N*f*G**2
    sigma=F*cur*s.sin(C)**2
    w=wx*vol-wt*time+(vac-H)/2+3*field/4+wind+k*(mass/4-flux/2+3*vector/4)
    r=rx*vol-rt*time+(vac+H)/2-field/4+sigma-2*cur+k*(mass/4+flux/2-vector/4)
    a=(vac-H+field/2+F*(cx**2-ct**2)-w-3*r+wx**2+3*rx**2-wt**2-3*rt**2
       +gx**2-gt**2+k*(mass/2-flux+vector/2+px**2-pt**2))/2
    rhs=[a,w,r,cx*vol-ct*time-3*cur*s.sin(C)*s.cos(C),
         (3*rx-wx)*ax+(wt-3*rt)*at,vol*gx-time*gt-N*f*G-4*alpha*N*(G**2-g0)*G,
         vol*px-time*pt-N*(mu*P-h*inv*J),(wx-3*rx)*bx-(wt-3*rt)*bt-m2*N*J]
    energy=(H+f*(ax**2+at**2)+3*sigma+F*(cx**2+ct**2)+wind+gx**2+gt**2
            +k*(mass+flux+px**2+pt**2+inv*(bx**2+bt**2)/m2))/2
    ham=(-xx[1]-3*xx[2]-wx**2-6*rx**2-3*wx*rx+sx*vol+3*cur
         +st*time+3*rt*(rt+wt)-vac-energy)
    mom=(-tx[1]-3*tx[2]+sx*time+st*vol-wx*wt-3*rx*rt-F*cx*ct
         -f*ax*at-gx*gt-k*(px*pt+inv*bx*bt/m2))
    def derivative(expr, direction):
        return sum(expr.diff(x)*y for x,y in zip(q+u+v+xx+tx,direction))
    def dx(expr):
        return derivative(expr,v+tx+xx+xxx+txx)
    def dt(expr):
        acc=tuple(i+j for i,j in zip(xx,rhs))
        return derivative(expr,u+acc+tx+txx+tuple(map(dx,acc)))
    for i,j in ((ham,mom),(mom,ham)):
        assert s.expand(dt(i)-dx(j)+time*i-vol*j)==0


def test_constraint_map_against_full_disk():
    # Independent floating check of the analytic correction, using the original
    # unabridged residual including curvature, gauge and electric terms.
    params = probe.reg.focus.opening.setup()[0]
    for row in json.loads(ARCHIVE.read_text())["local"]:
        data = row["data"]
        t = float(data["T"])
        radius = np.sqrt(float(cont.RHO)/t)
        state = np.pad(np.array([data["positions"], data["velocities"]], dtype=float),
                       ((0, 0), (0, 0), (0, 8)))
        q, v = state
        q[:3, 0] = np.log(q[:3, 0])
        q[7, 1:] *= t
        v[7] *= t
        model = probe.reg.Disk(params, state.copy(), t)
        C, M = model.rhs(state, constraints=True, radius=radius)
        M = radius*np.r_[0., M[:-1]]
        d = 2*np.arange(len(C))
        weights = 4.**np.arange(len(C))
        assert abs(C)@weights < row["entry"]["hamiltonian"]
        assert abs(M)@weights < row["entry"]["momentum"]

        def mul(a, b):
            return np.convolve(a, b)[:len(C)]

        def solve(b, a):
            x = np.zeros_like(a)
            for i in range(len(x)):
                x[i] = (b[i]-mul(a, x)[i])/a[0]
            return x

        k = np.zeros_like(C)
        for _ in range(6):
            h = solve(-M+model.F*mul(d*q[3], k), (d == 0)+d*(q[1]+3*q[2]))
            k = solve(C+mul(v[1]+3*v[2], h)-model.F*mul(k, k)/2, model.F*v[3])
        assert abs(h)@weights < row["entry"]["lapse_correction"]
        assert abs(k)@weights < row["entry"]["sigma_correction"]
        v[0] += h
        v[3] += k
        C, M = model.rhs(state, constraints=True, radius=radius)
        assert abs(C)@weights < 1.e-14
        assert radius*abs(M[:-1])@weights[1:] < 1.e-14
