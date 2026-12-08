"""Finite-band work, outgoing radiation and records for two passive bright modes."""
import csv
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from .collective_receiver import K, pointer

OUT = Path(__file__).resolve().parents[1] / 'runs/20261130_radiative_split'
GAMMA = .0025
LOAD = .03
PAIRS = ((4,4), (12,12), (36,36), (4,36), (36,4))
ANGLES = (0., 1/6, 1/4, 1/3, 1/2)
BOUNDARIES = ('open', 'identity', 'antipodal')


def counter_rotating(area, cycles):
    """Real fundamental columns from two input phases; integrate dH/dt at fixed state."""
    duration = cycles*2*np.pi/K
    columns = np.array([1+0j, 1j, (1+1j)/np.sqrt(2)])
    def dynamics(t, state):
        a,b,_ = state.reshape(3,3)
        g = 2*area/duration*np.sin(np.pi*t/duration)**2
        gp = 2*np.pi*area/duration**2*np.sin(2*np.pi*t/duration)
        return np.array([-1j*(K*a+2*g*b.real), -1j*(K*b+2*g*a.real),
                         4*gp*a.real*b.real/K]).ravel()
    initial = np.array([columns, np.zeros(3), np.zeros(3)]).ravel()
    sol = solve_ivp(dynamics,(0,duration),initial,method='DOP853',rtol=1e-12,atol=1e-14)
    if not sol.success:
        raise RuntimeError(sol.message)
    a,b,w = sol.y[:, -1].reshape(3,3)
    wp = w[2].real
    a,b,w = a[:2],b[:2],w[:2]
    work = np.diag(w.real)
    work[0,1] = work[1,0] = wp-w.real.mean()
    arm = np.array([a.real,a.imag])
    receiver = np.array([b.real,b.imag])
    out = []
    for boundary,r,h in (('open',0.,1.),('antipodal',.5,-1.)):
        t = np.sqrt(1-r*r)
        incident = np.linalg.solve(np.eye(2)-r*h*arm,t*np.eye(2))
        escape = -r*np.eye(2)+t*h*arm@incident
        absorb = receiver@incident
        heat = absorb.T@absorb
        total = heat+escape.T@escape
        gain = incident.T@work@incident
        lo,hi = np.linalg.eigvalsh(heat)
        tlo,thi = np.linalg.eigvalsh(total)
        out.append(dict(area_over_pi=area/np.pi,cycles=cycles,boundary=boundary,
                        capture_min=lo,capture_max=hi,action_min=tlo,action_max=thi,
                        switch_work_error=np.linalg.norm(total-np.eye(2)-gain,2)))
    return out


def seam(boundary):
    return {'open': (0.,1.), 'identity': (.5,1.), 'antipodal': (.5,-1.)}[boundary]


def drive(time, duration):
    return np.where((time>=0)&(time<=duration), np.sin(np.pi*time/duration)**2*np.cos(time), 0.)


@lru_cache(maxsize=12)
def spectrum(duration, dt, pad):
    count = int(np.ceil((duration+pad)/dt))
    omega = 2*np.pi*np.fft.rfftfreq(count,dt)
    s = drive(dt*np.arange(count), duration)
    weights = abs(np.fft.rfft(s))**2
    weights[1:((count+1)//2)] *= 2
    return omega,weights/weights.sum()


def partition(pair, angle, boundary, duration, load=LOAD, dt=.25, pad=4096):
    omega,weight = spectrum(duration,dt,pad)
    gamma = GAMMA*np.array(pair)[:,None]
    split = np.array([np.cos(angle*np.pi),np.sin(angle*np.pi)])[:,None]
    rho,h = seam(boundary)
    t = np.sqrt(1-rho**2)
    # Fourier convention d/dt -> +i omega. The velocity is per unit arm input.
    velocity = np.sqrt(2*gamma)*1j*omega/(1-omega**2+1j*omega*(gamma+load))
    reflection = 1-np.sqrt(2*gamma)*velocity
    bright = np.sum(split**2*reflection,axis=0)
    incident = t/(1-rho*h*bright)
    y = split*reflection*incident
    escaped = -rho+t*h*np.sum(split*y,axis=0)
    orthogonal = -split[1]*y[0]+split[0]*y[1]
    heat = (2*load*abs(velocity*split*incident)**2)@weight
    powers = [*heat, np.dot(weight,abs(escaped)**2), np.dot(weight,abs(orthogonal)**2)]
    return dict(zip(('left','right','escape','orthogonal'),powers))


def time_control():
    """Independently integrate the real ODE, two loads and both output powers."""
    pair,angle,boundary,duration = (4,36),1/6,'antipodal',128
    gamma = GAMMA*np.array(pair)
    c = np.array([np.cos(np.pi*angle),np.sin(np.pi*angle)])
    k = np.sqrt(2*gamma)
    rho,h = seam(boundary)
    t = np.sqrt(1-rho**2)
    def dynamics(time,state):
        q,v = state[:2],state[2:4]
        s = drive(time,duration)
        x = (t*s-rho*h*(c@(k*v)))/(1-rho*h)
        y = c*x-k*v
        return np.r_[v,-q-(gamma+LOAD)*v+k*c*x,2*LOAD*v*v,
                     (-rho*s+t*h*(c@y))**2,(-c[1]*y[0]+c[0]*y[1])**2,s*s]
    sol = solve_ivp(dynamics,(0,1200),np.zeros(9),method='DOP853',rtol=2e-10,atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    f = sol.y[:,-1]
    expected = list(partition(pair,angle,boundary,duration).values())
    return dict(max_output_error=max(abs(f[4:8]/f[8]-expected)),stored_at_stop=f[:4]@f[:4]/f[8])


def write_table(out, name, rows):
    with (out/f'{name}.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.14g') if isinstance(v,float) else v for k,v in row.items()})


def run(out=OUT):
    full = [row for area in np.pi*np.array([1/3,1/2,2/3]) for cycles in (2,8,32)
            for row in counter_rotating(area,cycles)]
    cells,records = [],[]
    for duration in (128,2048):
        for boundary in BOUNDARIES:
            for n in (1,4,12,36,64):
                for load in (0.,LOAD):
                    powers = partition((n,n),0,boundary,duration,load)
                    cells.append(dict(kind='single',n_left=n,n_right=n,angle_over_pi=0.,
                                      boundary=boundary,duration=duration,load=load,**powers))
            for nl,nr in PAIRS:
                for angle in ANGLES:
                    p = partition((nl,nr),angle,boundary,duration)
                    cells.append(dict(kind='split',n_left=nl,n_right=nr,angle_over_pi=angle,
                                      boundary=boundary,duration=duration,load=LOAD,**p))
                    for z in (0,3):
                        for action in (1,2,4):
                            energy = action*K/(1+z)
                            wl,wr = energy*p['left'],energy*p['right']
                            left,lt = pointer(wl,2.)
                            right,rt = pointer(wr,2.)
                            records.append(dict(n_left=nl,n_right=nr,angle_over_pi=angle,
                                                boundary=boundary,duration=duration,z=z,J=action,
                                                work_left=wl,work_right=wr,left_click=int(left),
                                                right_click=int(right),left_tie=int(lt),right_tie=int(rt)))
    outputs = ('left','right','escape','orthogonal')
    single = [r for r in cells if r['kind']=='single' and r['load'] and r['duration']==2048]
    peaks = {b:max((r for r in single if r['boundary']==b),key=lambda r:r['left']) for b in BOUNDARIES}
    split = [r for r in cells if r['kind']=='split']
    indexed = {(r['n_left'],r['n_right'],round(r['angle_over_pi'],8),r['boundary'],r['duration']):r for r in split}
    exchange_error = max(abs(r['left']-indexed[r['n_right'],r['n_left'],round(.5-r['angle_over_pi'],8),
                                                r['boundary'],r['duration']]['right']) for r in split)
    refinement = 0.
    for duration in (128,2048):
        for b in BOUNDARIES:
            ref = partition((4,36),1/6,b,duration,dt=.125,pad=8192)
            primary = partition((4,36),1/6,b,duration)
            refinement = max(refinement,max(abs(ref[k]-primary[k]) for k in outputs))
    open32 = [r for r in full if r['cycles']==32 and r['boundary']=='open']
    summary = dict(full_cells=len(full),radiative_cells=len(cells),readouts=len(records),
                   open32_max_fraction_error=max(abs(r[k]-np.sin(np.pi*r['area_over_pi'])**2)
                       for r in open32 for k in ('capture_min','capture_max')),
                   switch_work_error=max(r['switch_work_error'] for r in full),
                   energy_balance_error=max(abs(sum(r[k] for k in outputs)-1) for r in cells),
                   pure_radiation_load=max(r['left']+r['right'] for r in cells if r['load']==0),
                   share_error=max(abs(r['left']/(r['left']+r['right'])-np.cos(np.pi*r['angle_over_pi'])**2)
                                   for r in split if r['n_left']==r['n_right']),
                   exchange_error=exchange_error, refinement_error=refinement,
                   time_control=time_control(), peaks={b:[r['n_left'],r['left']] for b,r in peaks.items()})
    expected_peaks = {'open':12,'identity':4,'antipodal':36}
    checks = {
        'long_contact': summary['open32_max_fraction_error'] < .01,
        'long_packet_matching': all(peaks[b]['n_left']==n and peaks[b]['left']>.99
                                    for b,n in expected_peaks.items()),
        'radiation_balance': summary['energy_balance_error']<1e-8 and summary['pure_radiation_load']<1e-8,
        'partition_and_exchange': max(summary['share_error'], exchange_error)<1e-8,
        'refinement': refinement<1e-8,
        'time_domain': summary['time_control']['max_output_error']<1e-6,
    }
    summary['registered_numerical_checks'] = {k:bool(v) for k,v in checks.items()}
    labels = ('miss','single','double')
    counts = {label:0 for label in labels}
    for row in records:
        counts[labels[row['left_click']+row['right_click']]] += 1
    summary['record_counts'] = counts
    summary['all_rows_exclusive'] = counts['single']==len(records)
    out.mkdir(parents=True,exist_ok=True)
    for name,rows in [('full_contact',full),('radiation',cells),('records',records)]:
        write_table(out,name,rows)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
