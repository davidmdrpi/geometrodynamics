"""Track two conjugate test-mouth pairs and first null returns on closed FRW."""
import csv
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import null_space

PI = np.pi
START, STOP = PI/6, 11*PI/6
SLICES = np.linspace(START, STOP, 241)
OUT = Path(__file__).resolve().parents[1] / "runs/20261202_two_pair_identity"
EMISSIONS = (1/4, 1/3, 1/2, 2/3)


def scale(eta):
    return 1 - np.cos(eta)


def cosmic_time(eta):
    return eta - np.sin(eta)


def speed(eta, momentum):
    return momentum / np.hypot(momentum, scale(eta))


def phase(eta, momentum):
    return quad(speed, PI, eta, args=(momentum,), epsabs=2e-13, epsrel=2e-13)[0]


def rotate_frame(x, tangent, angle):
    return (np.cos(angle)*x + np.sin(angle)*tangent,
            -np.sin(angle)*x + np.cos(angle)*tangent)


def distance(x, y):
    return 2*np.arctan2(np.linalg.norm(x-y, axis=-1), np.linalg.norm(x+y, axis=-1))


@dataclass
class Mouth:
    pair: str
    charge: int
    momentum: float
    position: np.ndarray
    tangent: np.ndarray


def initial_frames(case):
    e1,e2,e3,e4 = np.eye(4)
    p,q = (.0,.0) if case=="comoving" else (.4,.7)
    b, tb = e3, (e2+e4)/np.sqrt(2)
    if case=="crossed":
        target, ta = rotate_frame(e1,e2,phase(PI/3,p))
        at_target = np.cos(.9)*ta+np.sin(.9)*e3
        b,tb = rotate_frame(target,at_target,-phase(2*PI/3,q))
    frames = [Mouth("A",1,p,e1,e2), Mouth("A",-1,p,-e1,e2),
              Mouth("B",1,q,b,tb), Mouth("B",-1,q,-b,-tb if case=="broken" else tb)]
    if case=="rotated":
        # A nontrivial orientation-preserving signed permutation in R^4.
        for m in frames:
            m.position = np.roll(m.position,1)*[-1,1,1,1]
            m.tangent = np.roll(m.tangent,1)*[-1,1,1,1]
        frames = [frames[i] for i in (3,0,1,2)]
    return frames


def evolve(m, tol):
    x,tangent = rotate_frame(m.position,m.tangent,phase(START,m.momentum))
    def rhs(eta,y):
        v = speed(eta,m.momentum)
        return np.r_[v*y[4:8],-v*y[:4],scale(eta)**2/np.hypot(m.momentum,scale(eta))]
    sol = solve_ivp(rhs,(START,STOP),np.r_[x,tangent,0.],method="DOP853",
                    rtol=tol,atol=tol*.01,dense_output=True)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.sol


def norm(x):
    return np.linalg.norm(x,axis=-1)


def match(frames,paths):
    pos = [i for i,m in enumerate(frames) if m.charge>0]
    neg = [i for i,m in enumerate(frames) if m.charge<0]
    direct = np.array([paths[i](SLICES).T for i in pos])
    mirror = np.array([paths[i](SLICES[::-1]).T for i in neg])
    orders = [[0,1],[1,0]]
    costs = np.array([norm(direct[:,:,:4]+mirror[o,:,:4]).sum(axis=0) for o in orders])
    chosen = np.argmin(costs,axis=0)
    expected = next(i for i,o in enumerate(orders) if all(
        frames[p].pair==frames[neg[k]].pair for p,k in zip(pos,o)))
    ref = mirror[orders[expected]]
    return dict(correct_assignments=int(sum(chosen==expected)),
                minimum_assignment_gap=float(np.min(abs(costs[0]-costs[1]))),
                mirror_position=float(distance(-direct[:,:,:4],ref[:,:,:4]).max()),
                mirror_tangent=float(norm(direct[:,:,4:8]-ref[:,:,4:8]).max()),
                same_slice=float(distance(-direct[:,:,:4],ref[:,::-1,:4]).max()),
                proper_time_error=float(abs(direct[:,:,8]+ref[:,:,8]-direct[:,-1:,8]).max()))


def null_focus(x):
    x = x/norm(x)
    directions = null_space(x.reshape(1,4)).T
    def rhs(s,y):
        points,tangents = y.reshape(2,3,4)
        return np.array([tangents,-points]).ravel()
    sol = solve_ivp(rhs,(0,PI),np.array([np.tile(x,(3,1)),directions]).ravel(),
                    method="DOP853",rtol=3e-13,atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    ends = sol.y[:12,-1].reshape(3,4)
    return ends[0], max(norm(ends+x))


def flash_rows(case,frames,paths):
    rows=[]
    for m,source in zip(frames,paths):
        if m.charge<0:
            continue
        for f in EMISSIONS:
            emit=f*PI
            receive=emit+PI
            focus,err=null_focus(source(emit)[:4])
            offsets={other.pair:float(distance(focus,path(receive)[:4]))
                     for other,path in zip(frames,paths) if other.charge<0}
            hits=lambda aperture: ",".join(sorted(k+"-" for k,v in offsets.items() if v<=aperture))
            rows.append(dict(case=case,source=m.pair+"+",emit_pi=f,receive_pi=f+1,
                             mirror_pi=2-f,causal_to_image="null" if f==.5 else
                             ("timelike" if f<.5 else "spacelike"),
                             ratio_comoving=scale(emit)/scale(receive),
                             distance_A=offsets["A"],distance_B=offsets["B"],
                             hits_001=hits(.001),hits_020=hits(.02),null_error=err))
    return rows


def calculate(case,tol):
    frames=initial_frames(case)
    paths=[evolve(m,tol) for m in frames]
    diag=match(frames,paths)
    constraints=[]
    reference=[]
    samples=[]
    for m,path in zip(frames,paths):
        track=path(SLICES).T
        x,t=track[:,:4],track[:,4:8]
        constraints.extend([max(abs(norm(x)-1)),max(abs(norm(t)-1)),max(abs((x*t).sum(axis=1)))])
        exact=np.array([rotate_frame(m.position,m.tangent,phase(s,m.momentum))[0] for s in SLICES])
        reference.append(max(norm(x-exact)))
        for j in range(0,len(SLICES),10):
            eta=SLICES[j]
            samples.append(dict(case=case,pair=m.pair,charge=m.charge,eta_pi=eta/PI,
                                cosmic_time=cosmic_time(eta),scale=scale(eta),proper_time=track[j,8],
                                speed=speed(eta,m.momentum),**dict(zip(("x1","x2","x3","x4"),x[j]))))
    diag.update(max_constraint=max(constraints),analytic_position=max(reference))
    return diag,flash_rows(case,frames,paths),samples


def write_csv(path,rows):
    with path.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(out=OUT):
    diagnostics,flashes,samples={},{},[]
    refined={}
    for case in ("generic","rotated","comoving","broken","crossed"):
        d,rows,track=calculate(case,1e-11)
        fine,frows,_=calculate(case,2e-13)
        diagnostics[case]=d
        flashes[case]=rows
        samples.extend(track)
        refined[case]=max(abs(r[k]-s[k]) for r,s in zip(rows,frows) for k in ("distance_A","distance_B"))
        refined[case]=max(refined[case],abs(d["mirror_position"]-fine["mirror_position"]),
                          abs(d["same_slice"]-fine["same_slice"]),fine["analytic_position"])
    all_rows=sum(flashes.values(),[])
    engineered=next(r for r in flashes["crossed"] if r["source"]=="A+" and r["emit_pi"]==1/3)
    valid=("generic","rotated","crossed","comoving")
    def own_hit(r):
        return r["hits_001"]==r["source"][0]+"-"
    rotated={(r["source"],r["emit_pi"]):r for r in flashes["rotated"]}
    rotation_error=max(abs(r[k]-rotated[r["source"],r["emit_pi"]][k])
                       for r in flashes["generic"] for k in ("distance_A","distance_B"))
    checks=dict(geodesics=max(d[k] for d in diagnostics.values() for k in
                              ("max_constraint","analytic_position","proper_time_error"))<1e-8,
                identification=all(diagnostics[c]["correct_assignments"]==241 and
                    diagnostics[c]["minimum_assignment_gap"]>1e-8 and
                    max(diagnostics[c]["mirror_position"],diagnostics[c]["mirror_tangent"])<1e-8 for c in valid),
                controls=diagnostics["generic"]["same_slice"]>.05 and diagnostics["broken"]["mirror_position"]>.05,
                rotation=rotation_error<1e-8,refinement=max(refined.values())<1e-8,
                null_propagation=max(r["null_error"] for r in all_rows)<1e-8,
                stationary=all(own_hit(r) for r in flashes["comoving"]),
                mirror_emission=all(own_hit(r) for c in valid for r in flashes[c] if r["emit_pi"]==.5),
                cross_pair=engineered["distance_A"]>.02 and engineered["hits_001"]=="B-" and engineered["hits_020"]=="B-")
    out.mkdir(parents=True,exist_ok=True)
    write_csv(out/"flashes.csv",all_rows)
    write_csv(out/"worldlines.csv",samples)
    inputs={case:[dict(pair=m.pair,charge=m.charge,momentum=m.momentum,
                      position_at_turn=m.position.tolist(),unit_tangent_at_turn=m.tangent.tolist())
                  for m in initial_frames(case)] for case in diagnostics}
    summary=dict(inputs=inputs,checks={k:bool(v) for k,v in checks.items()},diagnostics=diagnostics,
                 refined_errors=refined,rotation_error=rotation_error)
    (out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    return summary


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
