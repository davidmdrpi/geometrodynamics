"""Reciprocal moving scatterer on the contracting scalar strip."""
import json

import numpy as np

from . import resonant_strip_mouth as strip

OUT = strip.OUT.parent / "20261204_swept_mode_recoil"


def scatter(field, port, j, phase_change):
    """Exact unit-norm port flow and the integrated force -dH/dq."""
    overlap = port @ field
    derivative = (j * port) @ field
    rotation = np.expm1(-1j * phase_change)
    field += rotation * overlap * port.conj()
    # The two signs have equal weights, so sum(j |port|²) vanishes.
    return 2 * np.imag(overlap.conjugate() * derivative * rotation.conjugate() / 1j)


def setup(sector):
    j, omega, weights = strip.spectrum()
    soft_j = np.r_[-np.arange(32, 81), np.arange(32, 81)]
    soft_w = np.exp(-0.5 * ((abs(soft_j) - 56) / 8)**2)
    soft_w /= np.linalg.norm(soft_w)
    hard = weights[0].copy()
    if sector == "excited":
        hard[0] = 0
    elif sector == "ground":
        hard[1:] = 0
    elif sector != "all":
        raise ValueError(sector)
    receiver = np.r_[hard.ravel(), soft_w] / np.sqrt(2)
    return (np.r_[np.tile(j, len(hard)), soft_j], np.r_[omega.ravel(), abs(soft_j)],
            weights[1].ravel(), receiver)


def event_kinematics():
    old, _, p = strip.primary_inputs()
    mass = strip.cycle.scale(old["times"][4])
    mouth_energy = np.hypot(p[0], mass)
    action = old["K"] / strip.J0
    rows = []
    for n in range(4):
        incident = action * strip.J0
        energy = action * np.hypot(strip.J0, n*np.pi/strip.L)
        total_e, total_p = mouth_energy + energy, p[0] + incident
        boost = total_p / total_e
        # Reverse the same channel in the two-body center-of-momentum frame.
        reflected = ((2*boost*energy - (1+boost**2)*incident) / (1-boost**2))
        # Select a backward massless outgoing packet and keep A on its mass shell.
        h = (total_e**2-total_p**2-mass**2) / (2*(total_e+total_p))
        # For a backward ground packet with action s, h/s is a ratio of
        # affine functions of s. Its extrema at each j occur at the endpoints.
        carriers = np.arange(strip.J0-24, strip.J0+25)
        transverse = n*np.pi/strip.L
        frequencies = np.hypot(carriers, transverse)
        magnitudes = np.array([
            (mouth_energy*frequencies-p[0]*carriers+share*transverse**2/2)
            / (mouth_energy+p[0]+share*(frequencies+carriers))
            for share in (0., action)])
        rows.append(dict(n=n, converted_abs_j_range=[magnitudes.min(),magnitudes.max()], specular_j=reflected/action, specular_kick=incident-reflected,
                         converted_j=-h/action, converted_kick=incident+h))
    return rows


def evolve(steps, strength, sector="all"):
    old, q, p = strip.primary_inputs()
    initial = p.copy()
    I = old["K"] / strip.J0
    ground_mass = old["launch"][2]
    proper = (1-ground_mass)/I
    j, omega, source, receiver = setup(sector)
    hard = slice(0, len(source))
    soft = (j >= -80) & (j <= -32)
    weight = receiver @ receiver
    receiver /= np.sqrt(weight)
    field = np.zeros(len(j), dtype=complex)
    b = complex(np.sqrt(I))
    dt = (strip.STOP-strip.START)/steps
    angle = (np.sin(96*dt/2), -2*np.sin(96*dt/4)**2)
    drift = np.exp(-1j*omega*dt)
    time = strip.START + dt*np.arange(int((old["reunion"]+.05-strip.START)/dt)+1)
    scales = strip.cycle.scale(time)
    mids = strip.cycle.scale(time[:-1]+dt/2)
    phase_b = np.exp(1j*j[hard]*q[1])
    port = receiver*np.exp(1j*j*q[0])
    jw = j[hard]*source
    history = np.zeros((len(time), 6))
    history[0, 0] = q[0]-q[1]-old["d"]
    errors = np.zeros(3)
    min_late_speed = 1.
    work = 0.
    initial_energy = np.hypot(p, scales[0]).sum()
    for i, a in enumerate(mids, 1):
        b, kick = strip.port_step(b, field[hard], phase_b, source, jw, angle)
        p[1] += kick
        p[0] += scatter(field, port, j, strength*weight*dt/2)
        masses = np.array([1., ground_mass+proper*abs(b)**2])
        energies = np.hypot(p, a*masses)
        work += (np.hypot(p,scales[i]*masses)-np.hypot(p,scales[i-1]*masses)).sum()
        if time[i-1] >= 4.78:
            min_late_speed = min(min_late_speed, p[0]/energies[0])
        q += dt*p/energies
        b *= np.exp(-1j*dt*proper*a*a*masses[1]/energies[1])
        field *= drift
        port = receiver*np.exp(1j*j*q[0])
        phase_b = np.exp(1j*j[hard]*q[1])
        p[0] += scatter(field, port, j, strength*weight*dt/2)
        b, kick = strip.port_step(b, field[hard], phase_b, source, jw, angle)
        p[1] += kick
        occ = abs(field)**2
        delta = p-initial
        history[i] = [q[0]-q[1]-old["d"], *delta, occ[soft].sum()/I,
                      (occ[soft] @ j[soft])/I, 1-abs(b)**2/I]
        energy = (np.hypot(p[0],scales[i])+np.hypot(p[1],scales[i]*(ground_mass+proper*abs(b)**2))
                  + omega @ occ + strength*weight*abs(port @ field)**2
                  + 192*np.real(b.conjugate()*((source*phase_b) @ field[hard])))
        errors = np.maximum(errors, [abs((occ.sum()+abs(b)**2)/I-1),
                                     abs(delta.sum()+j@occ),abs(energy-initial_energy-work)])
    reunion = strip.crossing(time, history[:,0], 2*np.pi)
    target = event_kinematics()[0]["converted_kick"]
    def sample(t):
        kick, bkick, fraction, momentum, released = [np.interp(t,time,col) for col in history[:,1:].T]
        return dict(eta=t, kick_A=kick,kick_B=bkick,soft_backward=fraction,
                    mean_soft_j=momentum/fraction if fraction else None, released=released,
                    joint=bool(fraction>=.9 and abs(kick-target)<=.05*target))
    if reunion is None:
        raise ValueError("Reunion outside the integration interval")
    return dict(late_start=sample(4.78), min_A_speed_after_4_78=min_late_speed,
                reflection=sample(old["times"][4]), reunion=sample(reunion),
                max_errors=errors.tolist())


def run():
    data = {"kinematics": event_kinematics(), "runs": {}}
    for steps, strength, sector in [(16384,96,"all"),(32768,96,"all"),(16384,0,"all"),
                                    (16384,24,"all"),(16384,384,"all"),(32768,384,"all"),
                                    (16384,96,"excited"),(16384,96,"ground")]:
        data["runs"][f"{steps}_{strength}_{sector}"] = evolve(steps,strength,sector)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT/"result.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    run()
