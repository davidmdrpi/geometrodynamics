"""Replay the two closed packet launches to b/2 and transfer in the delay variable."""

import json
from pathlib import Path

import numpy as np

from experiments.closure_ledger import vortex_regularity_probe as reg
from geometrodynamics.bulk import vortex_bridge as bridge, vortex_closed as closed
from geometrodynamics.bulk import vortex_continuation as cont, vortex_handoff as handoff

ROOT = reg.ROOT
FOCUS = reg.focus
SOURCE = ROOT/"runs/20261227_vortex_continuation_probe/probe.json"
RHO = float(cont.RHO)
GRIDS = (80, 96, 112, 128)


def transfer(parent, seed):
    """Stop the original patch at b/2, before the transverse reversal."""
    class Done(Exception):
        pass

    record = {}

    def observe(grid, y, v, dt, event):
        if event != 3:
            return
        clock = -1/(grid.tip[0]@v[2])
        x, q, u = reg.profiles(grid.p, grid.spacing, y, v)
        mask = x*x <= .4*clock
        record.update(clock=clock, x=x[mask].tolist(), q=q[:, mask].tolist(),
                      u=u[:, mask].tolist(), incoming=seed["err"].tolist(),
                      patch=grid.errors(y, v).tolist(), time=float(seed["t"]))
        raise Done

    try:
        FOCUS.follow(parent, seed, reg.parent(parent.n)["variant"], observer=observe)
    except Done:
        return record
    raise ArithmeticError("missed inward b/2")


def fit(record, degree):
    if not FOCUS.opening.accurate(record["incoming"]) or max(record["patch"][:2]) >= 1.e-5:
        raise ValueError("incoming check failed")
    clock = record["clock"]
    x = np.array(record["x"])
    if not (clock > 0 and len(x) > degree and np.all(np.diff(x) > 0)
            and x[0] > 0 and x[-1]**2 <= .4*clock and x[-1]**2 > .3*clock):
        raise ValueError("invalid fit disk")
    a = np.vstack((record["q"], clock*np.array(record["u"])))
    design = np.polynomial.polynomial.polyvander(x*x/(.4*clock), degree)
    modes = np.linalg.lstsq(design, (a-a[:, :1]).T, rcond=None)[0].T
    modes[:, 0] += a[:, 0]
    residual = np.max(abs(modes@design.T-a))
    initial = modes.reshape(2, 8, -1)*(RHO/.4)**np.arange(degree+1)
    axis = max(abs(initial[:, 0, 0]-initial[:, 1, 0]))
    initial[:, 0, 0] = initial[:, 1, 0]
    return initial, residual, axis


class MovingDisk(reg.Disk):
    """y = x²/(rho U) with U the evolved clock, before normalization at b/16."""

    def rhs(self, state, constraints=False):
        radius = np.sqrt(RHO/self.clock(state))
        out = super().rhs(state, constraints=constraints, radius=radius)
        if not constraints:
            out -= (state[1, 1, 0]+3*state[1, 2, 0])*(self.powers/2)*state
        return out

    def normalize(self, state, scale):
        T = self.clock(state)*scale
        q, v = state*scale**(self.powers/2)
        v *= scale
        q[7, 1:] /= T
        v[7] /= T
        return T, q, v

    def defects(self, state):
        # T²C and xTM on 0 <= y <= 1. Omit the last order without input support.
        C, M = self.rhs(state, True)
        return [sum(abs(C[:-1])), np.sqrt(RHO/self.clock(state))*sum(abs(M[:-1]))]


def compare(T, q, v, case, model):
    old = json.loads(SOURCE.read_text())["local"][case]["data"]
    ref = np.array([old["positions"], old["velocities"]], float)
    ref[0, :3, 0] = np.log(ref[0, :3, 0])
    P = np.array(cont.B, float)[:, None]
    V = np.array([*cont.B[:-1], cont.BT], float)[:, None]
    n = np.arange(1, q.shape[-1])
    L = v[1]+3*v[2]
    J = q[7, 0]-model.hc*q[6, 0]
    U = (T*np.exp(q[0, 0]-3*q[2, 0]))**2
    u, j = map(float, cont.CASES[case])
    S = q[0, 0]
    W, R = -v[1:3, 0]
    axis = [T/1.e-19, np.exp(S)/.2, T*np.exp(-3*q[2, 0])/15,
            T*np.exp(-2*S)/1.e-12, U/u, abs(J)/j, max(abs(q[4:7, 0]))/7,
            .245/min(W, R), max(W, R)/.365, 1.1/(-L[0]),
            *abs(v[3:, 0])/[.75, .03, .01, 1.34, 1.e-11],
            abs(q[7, 1])/.0001, abs(L[1])/.00016]
    if min(W, R) <= 0 or not np.isfinite(axis).all() or not np.isfinite([q, v]).all():
        raise ValueError("invalid late state")
    diff = abs(np.stack((q, v))[:, :, :5]-ref)
    return dict(axis=max(axis), J=J, U=U, D=-L[0], T=T,
                coefficients=max(np.max(abs(q[:, 1:])*n**3/P), np.max(abs(v[:, 1:])*n**2/V),
                                 max(abs(L[1:])*n**2)/float(cont.VOL)),
                position_gap=np.max(diff[0, :, 1:]*n[:4]**3/P),
                velocity_gap=np.max(diff[1, :, 1:]*n[:4]**2/V),
                axis_gap=np.max(diff[:, :, 0], axis=1).tolist(),
                time_gap=abs(T/float(old["T"])-1),
                volume_gap=abs(L[1]/(ref[1, 1, 1]+3*ref[1, 2, 1])-1))


def evolve(p, record, n, degree):
    initial, residual, axis = fit(record, degree)
    model = MovingDisk(p, initial, record["clock"])
    case = int(n > 100)
    fine = 96+32*case
    ref = json.loads((reg.ROOT/"runs/20261227_vortex_regularity_probe/probe.json").read_text())
    previous = next(r for r in ref["runs"] if r["n"] == fine and r["degree"] == 8)
    targets = 2.**(-np.arange(9, 19*8+1)/8)
    states, _ = model.integrate(targets, .05)
    if not np.allclose(np.exp(states[1:, 0, 2, 0])/model.b, targets, rtol=1.e-8, atol=0):
        raise ArithmeticError("wrong crossings")
    if not (np.exp(initial[0, 0, 0]) > 0 and abs(np.exp(initial[0, 2, 0])/model.b-.5) < 1.e-6
            and 0 < model.vev2 <= .00005 and 0 <= model.alpha <= 1.e7
            and 4 <= model.m2 <= 9 and abs(model.hc) <= .024 and abs(model.F) <= 3
            and abs(model.lam) <= 1 and 4*model.q2 <= .00029):
        raise ValueError("wrong handoff or parameters")
    scale = -1/states[24, 1, 2, 0]
    data = handoff.centre(*model.normalize(initial, scale))
    proof = handoff.certify(data)
    corrected, t = handoff.project(data, model)
    projected = MovingDisk(p, corrected, t)
    follow, _ = projected.integrate(targets, .05)
    row = summary(model, states, scale, case, previous)
    second = summary(projected, follow, 1., case, previous)
    second["clock_mismatch"] = abs(follow[24, 1, 2, 0]+1)
    return dict(n=n, degree=degree, count=len(record["x"]), residual=residual,
                axis_adjustment=axis, data=data, proof={k: float(x) for k, x in proof.items()},
                projected=second, **row)


def summary(model, states, scale, case, previous):
    initial = model.initial
    T, q, v = model.normalize(states[-1], scale)
    samples = [bridge.usage(*model.normalize(s, scale), model.hc, model.q2)
               for s in [initial, *states]]
    peak = {k: max(row[k] for row in samples) for k in samples[0]}
    reversal = np.exp(states[0, 0, 2, 0])/model.b
    return dict(transfer=model.defects(initial), late=model.defects(states[-1]),
                reversal=reversal, reversal_gap=abs(reversal/previous["reversal"]-1),
                peak=peak, below_atol=int(np.sum(abs(states[-1]) < 1.e-50)),
                **compare(T, q, v, case, model))


def extension(p):
    model = reg.Disk(p, np.zeros((2, 8, 5)), 1.)
    z, weights = np.polynomial.legendre.leggauss(96)
    fields = p["fields"]((1+z)*p["end"]/2)
    flux = p["end"]/2*(weights@(fields["B"]*fields["W"]))
    if not 0 < flux < 1:
        raise ValueError("unexpected flux")
    rows = []
    for i, ref in enumerate(json.loads(SOURCE.read_text())["local"]):
        data = ref["data"]
        cont.certificate(data, i)
        T = float(data["T"])
        points = np.r_[T*np.linspace(.01, 5, 501), np.geomspace(5*T, .25, 201),
                       np.linspace(.25, 2., 501)]
        samples = [closed.extend(data, model, x, flux) for x in points]
        reserve = min(s[2] for s in samples)
        errors = np.max(np.abs([s[3] for s in samples]), axis=0)
        rows.append(dict(flux=flux, minimum=reserve, constraint=errors.tolist()))
    return rows


def score(rows, caps):
    if [(r["n"], r["degree"]) for r in rows] != [(n, d) for n in GRIDS for d in (4, 6)]:
        raise ValueError("incomplete grid study")
    if len(caps) != 2:
        raise ValueError("missing closed extension")
    both = rows+[r["projected"] for r in rows]
    checks = dict(corrected=all(max(r["projected"]["transfer"]) < 1.e-12 for r in rows),
                  extension=all(c["minimum"] > .4 and max(c["constraint"]) < 1.e-11
                                for c in caps),
                  barrier=min(bridge.bridge_margins().values()) > 0,
                  samples=all(max(r["peak"].values()) < 1 for r in both),
                  entry=all(max(r["axis"], r["coefficients"]) < 1 for r in both),
                  comparison=all(max(r[k] for k in ("reversal_gap", "position_gap",
                                                     "velocity_gap", "volume_gap")) < .01
                                 for r in both))
    return {k: bool(v) for k, v in checks.items()}


ARCHIVE = ROOT/"runs/20261227_vortex_closed_probe"


def main(out, saved):
    if saved is not None and out.resolve() == saved.resolve():
        raise ValueError("keep incoming data separate")
    p, modes = FOCUS.opening.setup()
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for n in GRIDS:
        name = f"b{n}.json"
        record = (json.loads((saved/name).read_text()) if saved is not None
                  else transfer(*FOCUS.reconstruct(p, modes, n)))
        (out/name).write_text(json.dumps(record, allow_nan=False)+"\n")
        for d in (4, 6):
            rows.append(evolve(p, record, n, d))
    caps = extension(p)
    result = dict(checks=score(rows, caps), extensions=caps, runs=rows,
                  margins={k: float(v) for k, v in bridge.bridge_margins().items()},
                  continuum_launch_verified=False)
    (out/"probe.json").write_text(json.dumps(result, indent=1, allow_nan=False)+"\n")


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT/"runs/vortex_closed_probe")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--saved", type=Path, default=ARCHIVE)
    source.add_argument("--from-launch", action="store_true")
    args = parser.parse_args()
    main(args.out, None if args.from_launch else args.saved)
