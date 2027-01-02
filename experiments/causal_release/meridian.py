"""Exploratory search for a compact trapped meridian away from the orbit family."""
import numpy as np
from scipy.fft import rfft, irfft
from scipy.ndimage import map_coordinates

from geometrodynamics.bulk.causal_release import Meridian, Placement
from .audit import step8


def bend(v, x):
    """Neumann solve h'' = mean(v) - v. Set the mean of h to zero."""
    # Solve in cosine modes, suppressing only the constant mode.
    k = np.arange(len(x))*np.pi/x[-1]
    modes = rfft(np.r_[v, v[-2:0:-1]])
    modes[0] = 0
    modes[1:] /= k[1:]**2
    return tuple(irfft(modes*a)[:len(x)] for a in (1, 1j*k, -k*k))


def search(launch, n, end, step=step8):
    grid = Meridian(n)
    y, data = launch.initial(grid)
    steps = int(np.ceil(end/(.375*grid.dx)))
    dt = end/steps
    x = grid.x
    rows = []
    minimum = 1.
    for i in range(steps+1):
        sx = grid.derivatives(y[1:2])[0][0]
        rows.append(np.array([y[6], sx, y[1], y[4]]))
        minimum = min(minimum, grid.flow(y, check=True)["minimum"])
        if i < steps:
            y = step(grid, y, dt)
    fields = np.asarray(rows).transpose(1, 0, 2)
    best = None
    for i in np.linspace(0, steps, min(161, steps+1)).astype(int):
        # Iterate the Neumann solve on the graph, then test its actual
        # curvature. A failed search does not exclude a trapped surface.
        source = fields[0, i]
        for _ in range(6):
            h, slope, curve = bend(source, x)
            t = i*dt+h
            if min(t) <= 0 or max(t) >= end or max(abs(slope)) >= 1:
                break
            idx = np.array([t/dt, np.arange(len(x))])
            st, sx = [map_coordinates(a, idx, order=1) for a in fields[:2]]
            source = (1-slope*slope)*(st+sx*slope)
        if min(t) <= 0 or max(t) >= end or max(abs(slope)) >= 1:
            continue
        idx = np.array([t/dt, np.arange(len(x))])
        st, sx, s, r = [map_coordinates(a, idx, order=1) for a in fields]
        expansion = (np.exp(3*r-s)/np.sqrt(1-slope**2)
                     *(st+slope*sx+curve/(1-slope**2)))
        if best is None or max(expansion) < best["maximum"]:
            # Re-differentiate the sampled height with a local stencil.
            a = np.pad(h, 2, mode="reflect")
            first = (8*(a[3:-1]-a[1:-3])-a[4:]+a[:-4])/(12*grid.dx)
            second = (16*(a[3:-1]+a[1:-3])-30*h-a[:-4]-a[4:])/(12*grid.dx**2)
            local = (np.exp(3*r-s)/np.sqrt(1-first**2)
                     *(st+first*sx+second/(1-first**2)))
            best = dict(local_max=max(local), center=i*dt, low=min(t), high=max(t), tilt=max(abs(slope)),
                        maximum=max(expansion), minimum=min(expansion), orbit=minimum)
    return {k: float(v) for k, v in best.items()}


def scaled(n):
    H = .006
    rows = {}
    for tag, near in (("near", True), ("late", False)):
        launch = Placement(1.70, near, expansion=H, width=H/.06)
        _, data = launch.initial(Meridian(64))
        rows[tag] = search(launch, n, 2.8*H/data["lapse"])
    return rows


if __name__ == "__main__":
    import json
    from pathlib import Path
    results = {str(p): search(Placement(p, True), 384, 1.65) for p in (1.62, 1.70, 1.78)}
    for n in (3072, 6144):
        results[str(n)] = scaled(n)
    Path(__file__).with_name("meridians.json").write_text(json.dumps(results, indent=2)+"\n")
