"""Audit the two advanced clocks and attempt the 99%-vacuum-clock checkpoints."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from .fixed_tube import FixedTube, tube_reading
from .hyperboloidal_feed import exterior
from .kruskal_shell import Patch, interior
from .kruskal_shell_probe import interpolate, trace_bytes
from .subgap_neck import exact_clock

OUT=Path(__file__).resolve().parents[1]/'runs/20261129_fixed_tube'


def tube_case(case):
    gap,cells,epsilon,end,frac=case
    tube=FixedTube(gap,epsilon,cells,frac)
    model=tube.model
    segment,diag,travel=tube.evolve(end,spacing=.10 if gap==.05 else .32)
    hist=interior(model,segment)
    target=.99*model.ref['turn_tau']
    clocks=[1.4,1.446,target] if gap==.05 else [1.12,1.132,1.4,target]
    rows=[]
    for tau in clocks:
        if not hist[0,0]<=tau<=hist[-1,0]:
            continue
        _,acc,integral,T,r,U,lapse,mass,path,*_=interpolate(hist[:,0],hist,tau)
        ray=interpolate(segment[:,0],segment,T)
        v=tube_reading(T,ray[1],tube.R,travel)
        rows.append(dict(tau=tau,T_at_ray=T,v_at_fixed_tube=v,r=r,U=U,U_acc=acc,
                         lapse=lapse,mass=mass,radial_mass=path,integrated_mass=integral))
    row=dict(gap=gap,epsilon=epsilon,cells=cells,tube_fraction=frac,R=tube.R,end_T=end,
             target=target,target_reached=bool(rows and rows[-1]['tau']==target),
             end_tau=hist[-1,0],end_U=hist[-1,5],checks=diag,events=rows)
    if not epsilon and rows:
        orbit=exact_clock(model.ref,[s['tau'] for s in rows])
        row['vacuum_errors']=[dict(r=s['r']-o[0],U=s['U']-o[1]) for s,o in zip(rows,orbit)]
    if cells==1536 and epsilon and frac==.18:
        (OUT/f'segments_{gap}.csv.gz').write_bytes(trace_bytes(model,segment))
    return row


def old_case(case):
    gap,cells,epsilon=case
    model=Patch(epsilon,gap)
    advances=[60.,90.,105.,116.,120.] if gap==.05 else [
        model.scale*(p-model.edge) for p in (8.,8.25,8.5)]
    end=model.edge+advances[-1]/model.scale
    raw=exterior(model,cells,end)
    grid=np.linspace(model.cut,end,1+int(np.ceil((end-model.cut)*cells/2)))
    seg=CubicSpline(raw[:,0],raw,axis=0)(grid)
    seg[:,0]=grid
    hist=interior(model,seg)
    rows=[]
    for v in advances:
        p=model.edge+v/model.scale
        tau,acc,_,_,r,U,lapse,mass,path,_,_,_,_,_,k,_=interpolate(grid,hist,p)
        rows.append(dict(p=p,edge_delta_v=v,tau=tau,U=U,mass=mass,dtau_dp=lapse,k_center=k,
                         k_extraction=interpolate(grid,seg,p)[5],k_edge=model.scale/2))
    result=dict(gap=gap,epsilon=epsilon,cells=cells,A=model.scale,kc=model.kc,events=rows)
    if gap==.01:
        result['peak_audit']=exterior(model,cells,end,cone=8.25,peak_nodes=True)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=['audit','warm','cold'])
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--replay',action='store_true')
    args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    if args.replay:
        if args.mode=='audit':
            parser.error('choose warm or cold to replay an archived trace pair')
        gap=.05 if args.mode=='warm' else .01
        model=Patch(.005,gap)
        seg=np.loadtxt(OUT/f'segments_{gap}.csv.gz',delimiter=',')
        opposite=np.array([seg[:,1],np.log(-seg[:,10]),seg[:,12],seg[:,4]])
        hist=interior(model,seg[:,:7],opposite)
        row=interpolate(hist[:,0],hist,.99*model.ref['turn_tau'])
        print(json.dumps(dict(tau=row[0],U=row[5],mass=row[7])))
        return
    if args.mode=='audit':
        cases=[(.05,n,.005) for n in (96,192,384)]+[(.05,192,0.),(.01,384,.005)]
        fn=old_case
    else:
        gap,end=(.05,165.) if args.mode=='warm' else (.01,880.)
        cases=[(gap,n,.005,end,.18) for n in (384,768,1536)]
        cases.extend([(gap,768,0.,end,.18),(gap,768,.005,end,.22)])
        fn=tube_case
    with ProcessPoolExecutor(args.workers) as pool:
        rows=list(pool.map(fn,cases))
    (OUT/(args.mode+'.json')).write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
