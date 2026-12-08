"""Passive axial throat channel on the closed dust cover, with two free endpoints."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid

from . import chase_bridge as bridge
from .bridge_exterior_recoil import axial_gradient

EPOCH = 2.7
LENGTH = .25
OUT = Path(__file__).resolve().parents[1] / "runs/20261202_two_mouth_stress"


def integral(values, time):
    return cumulative_trapezoid(values, time, axis=0, initial=0.)


def matched_force(t, n):
    """Use the independently checked shell reaction from #388, in flash units."""
    mu, weights = np.polynomial.legendre.leggauss(n)
    port = bridge.Port(t, 0., [(1., 0.)], "matched")
    field = bridge.projected(t[:, None], bridge.B, mu, 0., 1.,
                             lambda time, d: bridge.free(time, d, 0.))
    return (-2*np.pi*np.sin(bridge.B)**2 / bridge.ENERGY
            * port.j * (axial_gradient(field, bridge.B, mu) @ weights))


def propagate(t, force, impedance):
    """Characteristic propagation with RK4 endpoints and retarded outgoing traces."""
    dt = t[1] - t[0]
    lag = round(LENGTH/dt)
    if lag < 1 or not np.isclose(lag*dt, LENGTH, atol=1e-13, rtol=0):
        raise ValueError("The characteristic transit time must span whole steps.")
    a = 1-np.cos(EPOCH+t)
    a_mid = 1-np.cos(EPOCH+t[:-1]+dt/2)
    p = np.zeros((len(t), 2))
    q = np.zeros_like(p)
    outgoing = np.zeros_like(p)
    traction = np.zeros_like(p)
    drive = np.column_stack((force, np.zeros_like(force)))
    zero = np.zeros(2)
    for i in range(len(t)):
        incoming = outgoing[i-lag, ::-1] if i >= lag else zero
        v1 = p[i]/np.hypot(a[i], p[i])
        outgoing[i] = v1-incoming
        traction[i] = impedance*(2*incoming-v1)
        if i == len(t)-1:
            break
        inc_next = outgoing[i+1-lag, ::-1] if i+1 >= lag else zero
        # Linear interpolation of the incoming characteristics and the drive.
        load1 = drive[i] + 2*impedance*incoming
        load4 = drive[i+1] + 2*impedance*inc_next
        mid = (load1+load4)/2
        k1 = load1-impedance*v1
        p2 = p[i]+dt*k1/2
        v2 = p2/np.hypot(a_mid[i], p2)
        k2 = mid-impedance*v2
        p3 = p[i]+dt*k2/2
        v3 = p3/np.hypot(a_mid[i], p3)
        k3 = mid-impedance*v3
        p4 = p[i]+dt*k3
        v4 = p4/np.hypot(a[i+1], p4)
        k4 = load4-impedance*v4
        p[i+1] = p[i]+dt*(k1+2*k2+2*k3+k4)/6
        q[i+1] = q[i]+dt*(v1+2*v2+2*v3+v4)/6

    # Spatial integrals on a characteristic slice equal integrals over the
    # preceding transit window of the two emitted traveling wave profiles.
    def on_line(values):
        total = integral(values.sum(axis=1), t)
        return impedance*(total - np.interp(t-LENGTH, t, total, left=0.))
    line_p = on_line(outgoing)
    line_e = on_line(outgoing**2)
    h = np.hypot(a[:, None], p)
    v = p/h
    kinetic = p**2/(h+a[:, None])
    clock_defect = integral(-kinetic*a[:, None]/h, t)
    background_work = integral((-kinetic/h).sum(axis=1)*np.sin(EPOCH+t), t)
    external_work = integral(force*v[:, 0], t)
    applied = integral(force, t)
    return dict(p=p, q=q, traction=traction, line_p=line_p, line_e=line_e,
                clock_defect=clock_defect, external=applied, external_work=external_work,
                background_work=background_work,
                momentum_error=p.sum(axis=1)+line_p-applied,
                energy_error=kinetic.sum(axis=1)+line_e-external_work-background_work)


def track(tracker, t, data):
    frames = tracker.initial_frames("comoving")
    paths = [tracker.evolve(mouth, 1e-12) for mouth in frames]
    def endpoint(index):
        def path(eta):
            # Equal global rotations have opposite oriented angles in the
            # local frames of A+ and A- used by #386.
            sign = frames[index].charge
            angle = sign*np.interp(eta-EPOCH, t, data["q"][:, index], left=0.)
            x, tangent = tracker.rotate_frame(frames[index].position[:, None],
                                              frames[index].tangent[:, None], angle)
            tau = (tracker.cosmic_time(eta)-tracker.cosmic_time(tracker.START)
                   + np.interp(eta-EPOCH, t, data["clock_defect"][:, index], left=0.))
            return np.vstack((x, tangent, tau))
        return path
    paths[:2] = [endpoint(0), endpoint(1)]
    return tracker.match(frames, paths)


def diagnose(tracker, t, data):
    stop = tracker.STOP-EPOCH
    def end(series):
        return float(np.interp(stop, t, series))
    diag = track(tracker, t, data)
    active = t <= stop
    return dict(mirror_rad=diag["mirror_position"], same_slice_rad=diag["same_slice"],
                assignments=diag["correct_assignments"],
                final_angle=[end(col) for col in data["q"].T],
                final_endpoint_momentum=[end(col) for col in data["p"].T],
                traction_impulse=[end(integral(col, t)) for col in data["traction"].T],
                line_momentum=end(data["line_p"]), exterior_impulse=end(data["external"]),
                line_energy=end(data["line_e"]), applied_work=end(data["external_work"]),
                background_work=end(data["background_work"]),
                remote_before_arrival=float(np.abs(data["p"][t<1-bridge.B+LENGTH-1e-12, 1]).max()),
                max_momentum_error=float(np.abs(data["momentum_error"][active]).max()),
                max_energy_error=float(np.abs(data["energy_error"][active]).max()))


def run(tracker, out=OUT):
    out.mkdir(parents=True, exist_ok=True)
    cases = [("unlinked", 0.), ("soft", .25), ("unit", 1.), ("stiff", 4.), ("no_flash", 1.)]
    result = {name: [] for name, _ in cases}
    for dt, n in ((.001, 40), (.0005, 80)):
        t = np.arange(round(3.1/dt)+1)*dt
        force = matched_force(t, n)
        for name, z in cases:
            applied = np.zeros_like(force) if name == "no_flash" else force
            data = propagate(t, applied, z)
            diag = diagnose(tracker, t, data)
            result[name].append(dict(dt=dt, angular_nodes=n, impedance=z, **diag))
            if name == "unit" and n == 80:
                with (out/"unit_trace.csv").open("w", newline="") as f:
                    w = csv.writer(f, lineterminator="\n")
                    w.writerow(("eta","q_plus","q_minus","p_plus","p_minus",
                                "traction_plus","traction_minus","line_momentum","exterior_impulse"))
                    columns = [*data["q"].T, *data["p"].T, *data["traction"].T,
                               data["line_p"], data["external"]]
                    for eta in tracker.SLICES:
                        w.writerow([eta, *(np.interp(eta-EPOCH, t, c, left=0.) for c in columns)])
    (out/"result.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    return result


if __name__ == "__main__":
    import two_pair_identity
    run(two_pair_identity)
