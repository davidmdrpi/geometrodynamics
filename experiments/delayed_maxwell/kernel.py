"""Typed interface to the bundled, batched degree-eight element solver."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import subprocess
import tempfile

import numpy as np


@lru_cache(None)
def library():
    with tempfile.TemporaryDirectory() as tmp:
        so = Path(tmp)/"waves.so"
        subprocess.run(["c++", "-std=c++17", "-O3", "-march=native", "-shared",
                        "-fPIC", str(Path(__file__).with_name("waves.cpp")), "-o", str(so)],
                       check=True)
        func = ct.CDLL(str(so)).replay
    func.argtypes = ([ct.c_int]*6
                     +[np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")]*3
                     +[np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")]*8)
    func.restype = None
    return func


def evolve(grid, log_f, index, steps, *, drive=None, closed=None):
    _, mass, stiffness = grid
    n, frames = len(mass), len(log_f)-1
    if (not isinstance(steps, (int, np.integer)) or log_f.ndim != 3 or n < 2
            or not np.isfinite(mass).all() or not np.isfinite(stiffness.data).all()):
        raise ValueError("invalid medium")
    m = log_f.shape[2]
    if (frames <= 0 or steps <= 0 or log_f.shape != (frames+1, 2, m)
            or not np.isfinite(log_f).all() or index.shape != (n,)
            or not np.issubdtype(index.dtype, np.integer) or min(index) < 0 or max(index) >= m
            or mass.shape != (n,) or stiffness.shape != (n, n) or min(mass) <= 0):
        raise ValueError("invalid medium")
    k = stiffness.tocsr()
    k.check_format(full_check=True)
    if closed is None:
        if drive is None or drive.shape != (2*frames*steps+1, 56):
            raise ValueError("invalid drive")
        width, left, right = 56, -1, -1
        initial = ends = fraction = np.zeros(1)
    else:
        width = 4
        left, right, fraction, ends, initial = closed
        if (not 0 <= left < right < n or right-left < 8 or fraction.shape != (n,)
                or ends.shape != (2, 9) or initial.shape != (2, n, width)):
            raise ValueError("invalid collar")
        drive = np.zeros(1)
    # All offsets in the compiled kernel use signed int.
    if max(k.nnz, 2*(frames+1)*m, (2*frames*int(steps)+1)*width,
           (frames+1)*9*width, 2*n*width) >= 2**31:
        raise ValueError("array too large")
    out = np.empty((frames+1, 9, width))
    library()(n, m, steps, frames, left, right,
              *(np.ascontiguousarray(a, np.int32) for a in (index, k.indptr, k.indices)),
              *(np.ascontiguousarray(a, np.float64) for a in
                (mass, k.data, log_f, fraction, ends, initial, drive)), out)
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite state")
    return out[:, :, ::2]+out[:, :, 1::2]
