"""Independent uniform-space, high-order time-series Maxwell evolution."""
import ctypes as ct
from functools import lru_cache
from math import comb
from pathlib import Path
import platform
import subprocess
import tempfile

import numpy as np
from scipy.sparse import diags

from experiments.delayed_maxwell import meridian as ring

M = 12
COLUMNS = ("energy", "charge", "left_charge", "work", "left_out", "right_out",
           "left_in", "right_in", "pole_energy", "cut_current", "pole_current", "opposite_current")


@lru_cache(None)
def library():
    with tempfile.TemporaryDirectory() as tmp:
        so = Path(tmp)/"transport.so"
        flags = ["-mprefer-vector-width=512"] if platform.machine() == "x86_64" else []
        subprocess.run(["c++", "-std=c++17", "-O3", "-march=native", *flags, "-shared", "-fPIC",
                        str(Path(__file__).with_name("transport.cpp")), "-o", str(so)], check=True)
        fn = ct.CDLL(str(so)).propagate
    fn.argtypes = ([ct.c_int]*3+[ct.c_double, np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")]
                   +[np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")]*7)
    fn.restype = None
    return fn


def laplace(dx):
    a = [2*(-1)**(r+1)*comb(2*M, M-r)/comb(2*M, M)/r**2 for r in range(1, M+1)]
    return np.r_[-2*sum(a), a]/dx**2


def samples(n, period):
    dx = period/n
    grid = (np.arange(n)-n//2)*dx
    index = np.abs((np.arange(n)+n//4) % (n//2)-n//4)
    return grid, index.astype(np.int32)


def launch(period, n, potential):
    x, index = samples(n, period)
    dx = period/n
    c = -laplace(dx)*dx
    offsets = list(range(-M, M+1))+[i-n for i in range(1, M+1)]+[n-i for i in range(1, M+1)]
    k = diags([c[min(abs(i), n-abs(i))] for i in offsets], offsets, shape=(n, n))
    z = ring.initial((x, np.full(n, dx), k), .5*np.log(potential[index]/ring.RATE))
    return z.transpose(0, 2, 1).copy()


def stencil(z):
    """Lagrange value and derivative for a displacement in mesh units."""
    x = np.arange(-M, M+1)
    basis = []
    for i in x:
        d = x[x != i]
        p = (z-d)/(i-d)
        basis.append([p.prod(), sum(np.delete(p, j).prod()/(i-d[j]) for j in range(len(d)))])
    return np.array(basis).T


def operators(n, period, order):
    dx = period/n
    interp = []
    for pos in (-.30, .30, 0., -period/2):
        y = n/2+pos/dx
        center = round(y)
        val, grad = stencil(y-center)
        interp.append(np.r_[center, val, grad/dx])
    # Integrate the interpolated density over cells in [-period/2,0].
    # Periodic summation gives unit weights except near the two ends.
    z, w = np.polynomial.legendre.leggauss(13)
    panel = sum(b/2*stencil((1+a)/2)[0] for a, b in zip(z, w))
    indicator = (np.arange(n) < n//2).astype(float)
    half = sum(b*np.roll(indicator, j-M) for j, b in enumerate(panel))
    z, w = np.polynomial.legendre.leggauss(order)
    return .001**2*laplace(dx), np.array(interp), np.column_stack(((1+z)/2, w/2)), half


def evolve(period, medium, initial, order=8):
    n = initial.shape[-1]
    frames = len(medium)-1
    if (initial.shape != (2, 4, n) or n % 64 or not 64 <= n <= 65536
            or medium.shape != (frames+1, 2, n//4+1) or not 1 <= frames <= 50000
            or not 2 <= order <= 64 or not np.isfinite(period) or period <= 1.2
            or not np.isfinite(initial).all() or not np.isfinite(medium).all()):
        raise ValueError("invalid periodic problem")
    _, index = samples(n, period)
    out = np.empty((frames+1, 2, len(COLUMNS)))
    arrays = (medium, initial, *operators(n, period, order))
    library()(n, frames, order, period/n, index,
              *(np.ascontiguousarray(a, dtype=np.float64) for a in arrays), out)
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite record")
    return out
