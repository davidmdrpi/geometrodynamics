"""Reproduce the cold overlap check and archive both intersecting null traces."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import gzip
import io
import json
from pathlib import Path

import numpy as np

from .kruskal_shell import Patch, exterior, interior
from .subgap_neck import exact_clock

OUT = Path(__file__).resolve().parents[1]/'runs/20261128_kruskal_shell'
TARGETS = (.936614,1.0693,1.09,1.11,1.12,1.13)


def interpolate(grid,table,x):
    if x<grid[0] or x>grid[-1]:
        raise ValueError('event lies outside the overlap')
    return np.array([np.interp(x,grid,col) for col in table.T])


def trace_bytes(model,segment):
    p,r,ln,z,m,k,t=segment.T
    nu=-np.exp(ln)
    lam=k*model.F(r,m)
    lapse=-4*k*nu
    # Both rays are expressed in the same logical null labels. Odd scalar
    # reflection across the standing center exchanges and negates its gradients.
    values=np.column_stack((segment,nu,lam,lapse,lam,nu,-t,-z))
    out=io.StringIO()
    np.savetxt(out,values,fmt='%.17g',delimiter=',',header=
               'label,r,log_minus_r_u,zeta,delta_mu,k,theta,right_ru,right_rv,omega2,left_ru,left_rv,left_zeta,left_theta')
    return gzip.compress(out.getvalue().encode(),mtime=0)


def experiment(spec):
    n,load,cut=spec
    model=Patch(load,cut_fraction=cut)
    segment,checks=exterior(model,n,8.,True)
    hist=interior(model,segment)
    samples=[]
    for tau in TARGETS:
        if tau>hist[-1,0]:
            continue
        _,acc,mass,p,r,U,_,dm,radial,_,_,sym,_,_,_,core=interpolate(hist[:,0],hist,tau)
        _,r_ext,_,z_ext,m_ext,k_ext,t_ext=interpolate(segment[:,0],segment,p)
        _,res,peak,inward,outward,defect=interpolate(checks[:,0],checks,p)
        samples.append(dict(tau=tau,label=p,r=r,U=U,U_integral=acc,delta_mu=dm,central_flux=mass,
                            interior_radial_mass=radial,exterior_radial_mass=inward,
                            exterior_evolved_mass=outward,segment_r=r_ext,segment_zeta=z_ext,
                            segment_theta=t_ext,segment_mass_rate=t_ext**2/(3*k_ext),
                            exterior_lapse_max=res,exterior_peak_r=peak,interior_lapse_max=core,
                            radial_constraint_max=defect,symmetry_relative_error=sym))
    ans=dict(density=n,epsilon=load,cut_fraction=cut,segment_nodes=len(segment),
             terminal_tau=hist[-1,0],terminal_U=hist[-1,5],samples=samples)
    if not load:
        orbit=exact_clock(model.ref,[s['tau'] for s in samples])
        ans['vacuum_radius_error']=max(abs(s['r']-rr) for s,(rr,_) in zip(samples,orbit))
        ans['vacuum_velocity_error']=max(abs(s['U']-vv) for s,(_,vv) in zip(samples,orbit))
    return ans,trace_bytes(model,segment) if spec==(1024,.005,1.) else None


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--replay-segments',action='store_true',
                        help='recompute the cold checkpoint using only the archived pair')
    args=parser.parse_args()
    if args.replay_segments:
        trace=np.loadtxt(OUT/'null_segments.csv.gz',delimiter=',')
        left=np.array([trace[:,1],np.log(-trace[:,10]),trace[:,12],trace[:,4]])
        hist=interior(Patch(),trace[:,:7],left)
        point=interpolate(hist[:,0],hist,1.12)
        print(json.dumps(dict(tau=point[0],signed_velocity=point[5],delta_mu=point[7])))
        return
    specs=[(n,.005,1.) for n in (64,128,256,512,1024)]
    specs.extend([(256,.005,.8),(256,0.,1.)])
    OUT.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(args.workers) as pool:
        results=list(pool.map(experiment,specs))
    archive=[row for row,_ in results]
    (OUT/'probe.json').write_text(json.dumps(archive,indent=2,allow_nan=False)+'\n')
    (OUT/'null_segments.csv.gz').write_bytes(next(blob for _,blob in results if blob))


if __name__=='__main__':
    main()
