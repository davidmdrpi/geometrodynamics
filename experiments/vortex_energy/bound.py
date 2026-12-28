"""Local, outward-rounded propagation for frozen Galerkin matrices."""
import argparse
from copy import copy
from fractions import Fraction
import json

import numpy as np
from scipy.integrate import DOP853

from geometrodynamics.waves.vortex_energy import Galerkin, source
from .interval import Box, mv, norm, product, total, transpose, up
from .run import initial, setup


def frame(a, position):
    """Certify B^T M B >= .99 I, or the corresponding position inequality."""
    B = np.linalg.inv(np.linalg.cholesky(a.mass+position*a.stiffness)).swapaxes(-1, -2)
    t = product(a.T, B)
    H = Box(a.weights[..., None])
    gram = product(transpose(t), H*t)
    if position:
        d = product(a.D, B)
        gram = gram+product(transpose(d), H*d)
    defect = total((gram-np.eye(a.n)).mag()).max()
    if not defect < .01:
        raise ArithmeticError(f"uncertified frame {defect}")
    # 1/sqrt(.99) < 1.006.
    return B, defect


def evaluate(grid, q, d, v):
    fields = source(grid, q, d, v)
    return Box(np.stack([x.lo for x in fields]), np.stack([x.hi for x in fields]))


class Tube:
    def __init__(self, a):
        self.a = a
        self.grid = copy(a.grid)
        for name in ("N W R w r c B h L F chi g gx U dU ddU alpha wind wxx m2 aH").split():
            setattr(self.grid, name, Box(getattr(a.grid, name)))
        if not np.all(a.weights > 0):
            raise ArithmeticError("nonpositive weights")
        B, self.velocity = frame(a, False)
        C, self.position = frame(a, True)
        self.dual = transpose(B)
        self.gain = [up(1.006*norm(product(t, b))) for t, b in
                     ((a.T, C), (a.D, C), (a.T, B))]

        self.position_gain = [up(1.006*norm(product(t, B))) for t in (a.T, a.D)]

    def slab(self, state, h, incoming, displacement, forcing=0.):
        """Propagate fieldwise energy radii about a quadratic path, including restart."""
        a = self.a
        q, v = state
        acc = a.rhs(q, v)
        t = Box(h)
        H = Box(a.weights)
        T, D, G = a.T, a.D, a.factor

        def weak(A, x):
            return mv(transpose(A), H*x)

        def drag(x):
            return mv(transpose(G), mv(G, x))

        def dual(x):
            return up(1.006*norm(mv(self.dual, x)))

        y0, d0, v0 = mv(T, q), mv(D, q), mv(T, v)
        a0, d1, d2 = mv(T, acc), mv(D, v), mv(D, acc)
        f0 = evaluate(self.grid, y0, d0, v0)
        r0 = weak(T, a0-f0)+weak(D, d0)+drag(v)
        r1 = weak(D, d1)+drag(acc)
        r2 = weak(D, d2)
        linear = Box(dual(r0))+t*dual(r1)+t*t*dual(r2)/2
        motion = (t*v0.mag()+t*t*a0.mag()/2, t*d1.mag()+t*t*d2.mag()/2, t*a0.mag())
        incoming = np.broadcast_to(incoming, (8,))
        if not (h > 0 and np.all(displacement >= 0) and np.all(incoming >= 0) and np.all(np.asarray(forcing) >= 0)):
            raise ValueError("invalid propagation parameters")

        def image(radii):
            fields = []
            distance = (Box(displacement)+t*radii).hi
            for i, (start, drift, gain) in enumerate(zip((y0, d0, v0), motion, self.gain)):
                feedback = (Box(gain)*radii[:, None]).hi
                if i < 2:
                    integrated = (Box(self.position_gain[i])*distance[:, None]).hi
                    feedback = np.minimum(feedback, integrated)
                width = (drift+feedback).hi
                fields.append(start+Box(-width, width))
            delta = (evaluate(self.grid, *fields)-f0).mag()
            nonlinear = up(np.sqrt(total((H*delta*delta).hi)))
            return (Box(incoming)+t*(linear+nonlinear+radii+forcing)).hi

        tube = 1.2*incoming+1.e-16
        for _ in range(16):
            result = image(tube)
            if np.all(result < tube):
                break
            tube = np.maximum(tube, 1.25*result)
        else:
            raise ArithmeticError("tube did not close")

        new = np.array([q+h*v+h*h*acc/2, v+h*acc])
        dq = (Box(q)+t*v+t*t*acc/2)-new[0]
        dv = (Box(v)+t*acc)-new[1]
        end = up(result+difference(a, dq, dv))
        if not np.isfinite(end).all():
            raise ArithmeticError("nonfinite bound")
        distance = (Box(displacement)+t*tube+difference(a, dq, 0*v)).hi
        return new, end, tube, np.minimum(distance, end)


def difference(a, q, v):
    square = Box(0.)
    for op, x in ((a.T, q), (a.D, q), (a.T, v)):
        square = square+total((Box(a.weights)*mv(op, x)**2).hi)
    return up(np.sqrt(square.hi))


def propagate(a, state, h=2.**-15, steps=16):
    """Enclose the endpoint error of an actual DOP853 run, via a separate path."""
    if steps < 1 or not 0 < h*steps < 39 or Fraction(h)*steps != Fraction(h*steps):
        raise ValueError("expected a positive dyadic step and count")

    def rhs(t, vec):
        y, v = vec.reshape(state.shape)
        return np.stack([v, a.rhs(y, v)]).ravel()

    solver = DOP853(rhs, 0., state.ravel(), 39., max_step=.012, atol=1.e-13, rtol=1.e-9)
    while solver.t < h*steps:
        solver.step()
        if solver.status == "failed":
            raise ArithmeticError("reference integration failed")
    proof = Tube(a)
    radius = np.full(8, 1.e-14)
    distance = radius.copy()
    largest = np.zeros(8)
    for step in range(steps):
        try:
            state, radius, tube, distance = proof.slab(state, h, radius, distance)
        except ArithmeticError as exc:
            raise ArithmeticError(f"failed after {step} slabs at t={step*h}: {exc}") from exc
        largest = np.maximum(largest, tube)
    endpoint = solver.y if solver.t == h*steps else solver.dense_output()(h*steps)
    target = endpoint.reshape(state.shape)
    gap = difference(a, *(Box(state)-target))
    end = up(radius+gap)
    if not np.all(np.isfinite(end)):
        raise ArithmeticError("invalid endpoint")
    return dict(n=a.n, sine=a.sine, h=h, steps=steps, time=h*steps,
                frame=[proof.position, proof.velocity], maximum_tube=largest.tolist(),
                gap=gap.tolist(), final=end.tolist(), total=float(norm(end)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--stress", type=int, choices=(0, 1))
    args = parser.parse_args()
    p, modes = setup()
    if args.stress is not None:
        model = Galerkin(p, 128, sine=True)
        print(propagate(model, initial(model, args.stress, modes), 2.**-12, 512))
        raise SystemExit
    rows = []
    for original in (False, True):
        for phase in (0, 1):
            model = Galerkin(p, 128 if original else (96, 128)[phase], sine=original)
            state = initial(model, phase, modes if original else None)
            runs = [(2.**-15, 16)]
            if original:
                runs.extend([(.012/64, 64), (2.**-12, 128)])
            for h, steps in runs:
                record = propagate(model, state, h, steps)
                rows.append(dict(phase=phase, original=original, **record))
    print(json.dumps(rows, indent=2, allow_nan=False))
