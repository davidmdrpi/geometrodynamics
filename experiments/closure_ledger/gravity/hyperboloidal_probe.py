"""Warm validation followed by the cold standing-shell handoff."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid
from scipy.interpolate import CubicSpline

from .hyperboloidal_feed import collar_chart, exterior
from .kruskal_shell import Patch, exterior as characteristic_feed, interior
from .kruskal_shell_probe import interpolate, trace_bytes
from .subgap_neck import exact_clock

OUT = Path(__file__).resolve().parents[1]/'runs/20261128_hyperboloidal_handoff'


def run(case):
    gap,cells,epsilon,cut = case
    model = Patch(epsilon,gap,cut)
    warm = gap == .05
    end = 12. if warm else 7.6
    clocks = [.75,1.2,1.4] if warm else [.780512,.936614,1.12]
    raw = exterior(model,cells,end)
    axis = np.linspace(model.cut,end,1+int(np.ceil((end-model.cut)*cells/2)))
    segment = CubicSpline(raw[:,0],raw,axis=0)(axis)
    segment[:,0] = axis
    hist = interior(model,segment)
    samples = []
    for tau in clocks:
        _,acc,_,p,r,U,_,mass,radial,*_ = interpolate(hist[:,0],hist,tau)
        point = interpolate(raw[:,0],raw,p)
        samples.append(dict(tau=tau,label=p,r=r,U=U,U_acc=acc,mass=mass,radial_mass=radial,
                            ray_mass=point[4]))
    first,last = samples[0],samples[-1]
    selected = (raw[:,0]>first['label'])&(raw[:,0]<last['label'])
    window = np.vstack([interpolate(raw[:,0],raw,first['label']),raw[selected],
                        interpolate(raw[:,0],raw,last['label'])])
    integrated = trapezoid(window[:,6]**2/(3*window[:,5]),x=window[:,0])
    result = dict(gap=gap,cells=cells,epsilon=epsilon,cut=cut,end=end,
                  terminal_clock=hist[-1,0],samples=samples,
                  transmitted=integrated,endpoint_gain=last['ray_mass']-first['ray_mass'],
                  lapse=exterior(model,cells,end,cone=last['label']))
    # Validate the analytic continuation of this exterior slice at the checkpoint.
    # At the matter edge the cut time depends on the outgoing label.
    T = last['label'] - model.edge
    outgoing,incoming,det = collar_chart(model,T,np.array([0.,1.,1.001]))
    result['collar_at_edge_time'] = dict(time=T,outgoing=outgoing.tolist(),
                                         incoming=incoming.tolist(),det=det.tolist())
    if not epsilon:
        vacuum = exact_clock(model.ref,clocks)
        result['vacuum_max_velocity_error'] = max(abs(s['U']-v) for s,(_,v) in zip(samples,vacuum))
    if cells==384 and epsilon:
        # Independent old characteristic integration, matched on its own central clocks.
        other = characteristic_feed(model,256,end)
        other_hist = interior(model,other)
        labels = [interpolate(other_hist[:,0],other_hist,tau)[3] for tau in (clocks[0],clocks[-1])]
        ref_mass = [interpolate(other[:,0],other,p)[4] for p in labels]
        result['characteristic_gain'] = ref_mass[1]-ref_mass[0]
        (OUT/f'traces_{gap}.csv.gz').write_bytes(trace_bytes(model,segment))
    return result


def extension(cells):
    """Exploratory cold reach at a fixed ray label beyond the #377 cutoff."""
    model = Patch(.005,.01)
    end,probe = 8.5,8.25
    raw = exterior(model,cells,end)
    axis = np.linspace(model.cut,end,1+int(np.ceil((end-model.cut)*cells/2)))
    segment = CubicSpline(raw[:,0],raw,axis=0)(axis)
    segment[:,0] = axis
    hist = interior(model,segment)
    tau,acc,_,_,r,U,_,mass,radial,*_ = interpolate(hist[:,3],hist,probe)
    return dict(cells=cells,label=probe,tau=tau,U=U,U_acc=acc,r=r,mass=mass,radial_mass=radial,
                lapse=exterior(model,cells,end,cone=probe),terminal_tau=hist[-1,0])


def replay(gap):
    table = np.loadtxt(OUT/f'traces_{gap}.csv.gz',delimiter=',')
    left = np.array([table[:,1],np.log(-table[:,10]),table[:,12],table[:,4]])
    hist = interior(Patch(.005,gap),table[:,:7],left)
    event = interpolate(hist[:,0],hist,1.4 if gap==.05 else 1.12)
    return dict(tau=event[0],U=event[5],mass=event[7])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('geometry',choices=['warm','cold'])
    parser.add_argument('--replay',action='store_true')
    parser.add_argument('--extension',action='store_true',help='exploratory cold run past p=8')
    parser.add_argument('--workers',type=int,default=3)
    args=parser.parse_args()
    gap=.05 if args.geometry=='warm' else .01
    if args.replay:
        print(json.dumps(replay(gap)))
        return
    OUT.mkdir(parents=True,exist_ok=True)
    if args.extension:
        if args.geometry!='cold':
            parser.error('the extension uses the cold preparation')
        with ProcessPoolExecutor(args.workers) as pool:
            rows=list(pool.map(extension,(96,192,384)))
        (OUT/'extension.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
        return
    cases=[(gap,n,.005,1.) for n in (48,96,192,384)]+[(gap,192,.005,.8),(gap,192,0.,1.)]
    with ProcessPoolExecutor(args.workers) as pool:
        rows=list(pool.map(run,cases))
    (OUT/(args.geometry+'.json')).write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    main()
