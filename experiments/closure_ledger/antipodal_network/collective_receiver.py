"""Work and escaped action of a resonant assembly on one sewn conformal harmonic."""
import csv
import json
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

from .antipodal_two_time import flight_time

OUT = Path(__file__).resolve().parents[1] / 'runs/20261130_collective_receiver'
DEGREE = 7
K = DEGREE + 1
PI = np.pi
DURATION = PI / 2
SPRING = 0.15
TOL = 1e-8


def scale(eta, z):
    """Return a and its conformal derivative. The contact occupies the plateau."""
    if eta < PI/4:
        return 1 + z * np.sin(2*eta)**2, 2*z*np.sin(4*eta)
    if eta > 3*PI/4:
        a, da = scale(PI-eta, z)
        return a, -da
    return 1+z, 0.


@lru_cache(maxsize=None)
def propagation(z):
    # The complex rescaled scalar satisfies q'' + K² q = 0.
    def rhs(eta, state):
        q, momentum, _ = state
        return [momentum, -K*K*q, scale(eta, z)[0]]
    sol = solve_ivp(rhs, (0, PI), [1+0j, -1j*K, 0j], method='DOP853',
                    rtol=2e-13, atol=2e-14, dense_output=True, max_step=PI/80)
    if not sol.success:
        raise RuntimeError(sol.message)
    t1, t2 = PI/2-.015, PI/2+.015
    q, _, clock = sol.sol([t1, t2])
    omega = -np.angle(q[1]/q[0]) / (clock[1]-clock[0]).real

    def work_rate(eta):
        a, da = scale(eta, z)
        return -K*da/a**2
    up = quad(work_rate, 0., PI/4)[0]
    down = quad(work_rate, 3*PI/4, PI)[0]
    return omega, sol.y[0, -1], up, down


def laplacian(b):
    return 2*b - np.roll(b, 1) - np.roll(b, -1)


@lru_cache(maxsize=None)
def contact(n, area, coupling):
    """Unit incident action. Integrate the receiver state and its work in parallel."""
    strength = area / np.sqrt(n) if coupling == 'collective' else area
    def rhs(s, state):
        a, b = state[0], state[1:n+1]
        spring = laplacian(b)
        pulse = 2 * strength * np.sin(PI*s)**2
        db = -1j*(pulse*a + SPRING*spring)
        # Free receiver Hamiltonian / omega includes the ring coupling.
        gradient = b + SPRING/(K*DURATION)*spring
        powers = 2*np.real(np.conj(gradient)*db)
        return np.r_[-1j*pulse*b.sum(), db, powers]
    initial = np.zeros(1+2*n, dtype=complex)
    initial[0] = 1
    sol = solve_ivp(rhs, (0, 1), initial, method='DOP853',
                    rtol=1e-12, atol=1e-14, max_step=.05)
    if not sol.success:
        raise RuntimeError(sol.message)
    final = sol.y[:, -1]
    b = final[1:n+1]
    stored = np.vdot(b,b).real + SPRING/(K*DURATION)*sum(abs(b-np.roll(b,1))**2)
    return final[0], final[n+1:].real, stored


def measure(n, area, coupling, z, action, boundary):
    omega, phase, expanding, contracting = propagation(z)
    after, mouth_work, stored = contact(n, area, coupling)
    theta = area if coupling == 'collective' else np.sqrt(n)*area
    source = np.sqrt(action)
    reflection = 0.5
    transmission = np.sqrt(1-reflection**2)
    parity = (-1)**DEGREE if boundary == 'antipodal' else 1
    returned = parity*phase*after
    if boundary == 'open':
        incident = source
        escape = after*incident
        seam = 0.
        predicted = np.sin(theta)**2
    else:
        incident = transmission*source/(1-reflection*returned)
        escape = -reflection*source + transmission*returned*incident
        seam = abs(incident - transmission*source - reflection*returned*incident)/source
        h = parity*(-1)**K
        predicted = transmission**2*np.sin(theta)**2/abs(1-reflection*h*np.cos(theta))**2
    before_action = abs(incident)**2
    after_action = abs(after*incident)**2
    local_work = omega*before_action*mouth_work
    work = sum(local_work)
    eta = work/(action*omega)
    escaped = abs(escape)**2
    background = expanding*before_action + contracting*after_action
    # In the open control the unabsorbed output also propagates to the final cut.
    return dict(n=n, area_over_pi=area/PI, coupling=coupling, z=z, action=action,
                boundary=boundary, omega=omega, work=work, eta=eta,
                escaped_action=escaped, background_work=background, predicted=predicted,
                fit_error=abs(eta-predicted), frequency_error=abs(omega*(1+z)/K-1),
                assembly_error=abs(eta-stored*before_action/action),
                share_error=max(abs(local_work-work/n))/(action*omega),
                action_error=abs(eta+escaped/action-1), seam_error=seam,
                energy_error=abs(work+K*escaped-K*action-background)/(K*action))


def pointer(energy, barrier):
    # Treat roundoff-sized separatrix differences as ties.
    tie = abs(energy-barrier) <= 1e-9*barrier
    time = np.inf if tie else flight_time(energy, barrier)
    return bool(np.isfinite(time)), bool(tie)


def run(out=OUT):
    rows = [measure(n, area, coupling, z, j, boundary)
            for n in (1,4,16,64) for area in (PI/3, PI/2, 2*PI/3)
            for coupling in ('collective','individual') for z in (0,1,3,9)
            for j in (.375,1.,2.5) for boundary in ('open','identity','antipodal')]
    errors = {k:max(row[k] for row in rows) for k in rows[0] if k.endswith('_error')}
    if max(errors.values()) >= TOL:
        raise ArithmeticError(errors)
    barriers = []
    for z in (0,1,3):
        for j in (.125,.375,.75,1.,2.,4.):
            row = measure(4, 2*PI/3, 'collective', z, j, 'antipodal')
            for count in (1,4):
                w = row['work']/count
                passed, tie = pointer(w, 2.)
                barriers.append(dict(z=z, incident_action=j, pointers=count,
                                     clicks=count*int(passed), ties=count*int(tie),
                                     transmitted_action=count*w/row['omega'] if passed else 0.,
                                     incident_pointer_energy=w))
    out.mkdir(parents=True, exist_ok=True)
    for name, data in [('linear',rows), ('barriers',barriers)]:
        with (out/f'{name}.csv').open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=data[0], lineterminator='\n')
            writer.writeheader()
            for row in data:
                writer.writerow({k:format(v,'.13g') if isinstance(v,float) else v
                                 for k,v in row.items()})
    summary = dict(linear_cases=len(rows), barrier_cases=len(barriers), max_errors=errors)
    (out/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    return summary


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
