"""Shoot internal field moments across the two time cuts of the #389 throat."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid

from .two_mouth_stress import EPOCH, LENGTH, matched_force

OUT = Path(__file__).resolve().parents[1] / "runs/20261202_field_only_two_time"
CASES = (("retarded", 0, True, True), ("even", 1, True, True),
         ("reflected", 2, True, True), ("no_spatial_flip", 2, False, True),
         ("zero_drive", 2, True, False))


class Line:
    def __init__(self, tracker, cells):
        self.dx = LENGTH/cells
        self.time = np.linspace(tracker.START, tracker.STOP, 240*(cells*5//16)+1)
        self.dt = self.time[1]-self.time[0]
        half = (self.time[1:]+self.time[:-1])/2
        self.a_mid = tracker.scale(half)
        self.a = tracker.scale(self.time)
        # The original port requires its 2b echo to lie on its own time grid.
        source_dt = .0005*64/cells
        source_time = np.arange(round(3.1/source_dt)+1)*source_dt
        self.force = np.interp(self.time-EPOCH, source_time,
                               matched_force(source_time, 80), left=0., right=0.)
        self.ext_impulse = cumulative_trapezoid(self.force, self.time, initial=0.)
        x = np.linspace(-.5, .5, cells+1)
        bump = np.cos(np.pi*np.minimum(abs(x)/(3/8), 1.)/2)**6
        bump[abs(x)>=3/8] = 0.
        modes = np.vstack((bump, x*bump))
        self.modes = modes / np.sqrt((modes*modes).sum(axis=1)[:, None]/cells)
        self.weights = np.full(cells+1, self.dx)
        self.weights[[0, -1]] /= 2

    def velocity(self, p, a, linear):
        v = p/self.weights
        edges = p[:, [0, -1]]
        half = self.dx/2
        if linear:
            v[:, [0, -1]] = edges/(a+half)
        else:
            # Invert p = a*gamma*v + (dx/2)*v at the massive endpoints.
            edge_v = edges/np.hypot(a, edges)
            for _ in range(3):
                gamma = 1/np.sqrt(1-edge_v**2)
                edge_v -= ((a*gamma+half)*edge_v-edges)/(a*gamma**3+half)
            v[:, [0, -1]] = edge_v
        return v

    def force_on_nodes(self, q, drive):
        strain = np.diff(q, axis=1)/self.dx
        f = np.empty_like(q)
        f[:, 1:-1] = np.diff(strain, axis=1)
        f[:, 0] = strain[:, 0]+drive
        f[:, -1] = -strain[:, -1]
        return f

    def integrate(self, coeff, modes, drive, linear, record=False):
        """Rows are independent trajectories; inputs contain only internal modes."""
        coeff = np.atleast_2d(coeff)
        q = LENGTH*(coeff[:, :modes] @ self.modes[:modes])
        v = coeff[:, modes:] @ self.modes[:modes]
        p = v*self.weights  # both endpoints have exactly zero initial velocity
        initial_momentum = p.sum(axis=1)
        initial_energy = (.5*((v*v) @ self.weights)
                          + .5*np.sum(np.diff(q, axis=1)**2, axis=1)/self.dx)
        if record:
            track = np.empty((len(self.time), 4))
            momentum = np.empty(len(self.time))
            track[0] = [0., 0., 0., 0.]
            momentum[0] = initial_momentum[0]
        f = self.force_on_nodes(q, drive*self.force[0])
        for i, a_mid in enumerate(self.a_mid):
            p += self.dt/2*f
            q += self.dt*self.velocity(p, a_mid, linear)
            f = self.force_on_nodes(q, drive*self.force[i+1])
            p += self.dt/2*f
            if record:
                track[i+1, :2] = q[0, [0, -1]]
                track[i+1, 2:] = self.velocity(p, self.a[i+1], linear)[0, [0, -1]]
                momentum[i+1] = p.sum()
        v = self.velocity(p, self.a[-1], linear)
        projection = self.modes[:modes].T * (self.dx/LENGTH)
        final = np.column_stack((q @ projection / LENGTH, v @ projection))
        if record:
            balance = momentum-initial_momentum[0]-drive*self.ext_impulse
            return final[0], track, dict(initial_energy=float(initial_energy[0]),
                    initial_momentum=float(initial_momentum[0]), external_impulse=float(drive*self.ext_impulse[-1]),
                    momentum_error=float(np.abs(balance).max()))
        return final


def solve_boundary(line, modes, flip, drive):
    size = 2*modes
    if size == 0:
        return np.empty(0), np.empty(0), np.empty(0), 0
    parity = np.array([1., -1. if flip else 1.])[:modes]
    signs = np.r_[parity, -parity]
    # Compute the homogeneous response and the affine drive separately.
    final = line.integrate(np.eye(size), modes, 0., linear=True)
    jacobian = final.T-np.diag(signs)
    singular = np.linalg.svd(jacobian, compute_uv=False)
    if singular[-1] <= 1e-12*singular[0]:
        raise ValueError(f"unresolved shooting system: singular values {singular}")
    forced = line.integrate(np.zeros(size), modes, float(drive), linear=True)[0]
    coeff = np.linalg.solve(jacobian, -forced)
    for iteration in range(6):
        final = line.integrate(coeff, modes, float(drive), linear=False)[0]
        residual = final-signs*coeff
        if np.max(abs(residual)) < 1e-13:
            return coeff, signs, singular, iteration
        coeff -= np.linalg.solve(jacobian, residual)
    raise ValueError(f"nonlinear boundary solve failed: {residual}")


def measured(tracker, line, trajectory):
    time = line.time
    q, v = trajectory[:, :2], trajectory[:, 2:]
    frames = tracker.initial_frames("comoving")
    paths = [tracker.evolve(m, 1e-12) for m in frames]
    for index in (0, 1):
        tau = cumulative_trapezoid(line.a*np.sqrt(1-v[:, index]**2), time, initial=0.)
        def path(eta, index=index, tau=tau):
            angle = frames[index].charge*np.interp(eta, time, q[:, index])
            x, tangent = tracker.rotate_frame(frames[index].position[:, None],
                                              frames[index].tangent[:, None], angle)
            return np.vstack((x, tangent, np.interp(eta, time, tau)))
        paths[index] = path
    match = tracker.match(frames, paths)
    # Evaluate the mirrored contact window on the full symmetric grid.
    contact = (time >= EPOCH+.92) & (time <= EPOCH+1.22)
    target = -v[contact, 0]
    early = v[::-1, 1][contact]
    scale = np.linalg.norm(target)
    return dict(mirror_rad=match["mirror_position"], assignments=match["correct_assignments"],
                peak_early_minus=float(abs(v[time<np.pi, 1]).max()),
                early_minus_excursion=float(abs(q[time<np.pi, 1]).max()),
                signed_gain=float(early@target/scale**2) if scale else None,
                relative_rms=float(np.linalg.norm(early-target)/scale) if scale else None,
                final_angles=q[-1].tolist())


def run_case(tracker, line, modes, flip, drive):
    coeff, signs, singular, corrections = solve_boundary(line, modes, flip, drive)
    final, trace, budget = line.integrate(coeff, modes, float(drive), linear=False, record=True)
    error = max(abs(final-signs*coeff), default=0.)
    result = dict(coeff=coeff.tolist(), final_moments=final.tolist(), singular_values=singular.tolist(),
                  nonlinear_corrections=corrections, field_error=float(error),
                  **budget, **measured(tracker, line, trace))
    return result, trace


def run(tracker, out=OUT):
    out.mkdir(parents=True, exist_ok=True)
    results = {}
    for cells in (64, 128, 256):
        if cells == 256 and abs(results[64]["reflected"]["mirror_rad"]-
                                results[128]["reflected"]["mirror_rad"]) <= 1e-6:
            break
        line = Line(tracker, cells)
        results[cells] = {}
        for name, modes, flip, drive in CASES:
            row, trace = run_case(tracker, line, modes, flip, drive)
            results[cells][name] = row
            if name == "reflected":
                with (out/"reflected_track.csv").open("w", newline="") as f:
                    writer = csv.writer(f, lineterminator="\n")
                    writer.writerow(["eta", "q_plus", "q_minus", "v_plus", "v_minus",
                                     "reflected_q_minus", "reflected_v_minus"])
                    for index in np.linspace(0, len(trace)-1, 241).round().astype(int):
                        writer.writerow([line.time[index], *trace[index], trace[-1-index, 1],
                                         trace[-1-index, 3]])
    (out/"result.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
    return results


if __name__ == "__main__":
    import two_pair_identity
    run(two_pair_identity)
