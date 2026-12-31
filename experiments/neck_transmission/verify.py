"""Independent velocity formulation evaluated directly on the spatial series."""
import numpy as np
from scipy.integrate import solve_ivp

from experiments.incoming_neck.launch import space
from .fan import reference


def direct(modes, q, edge=.28, side=-1):
    curve, _, peak = reference()
    _, coord = space()
    k = 2*np.arange(modes.shape[-1])*coord.speed

    def rhs(t, state):
        x, v, _ = state
        i = min(int(t*1000), len(modes)-2)
        r = t*1000-i
        (y0, v0), (y1, v1) = modes[i:i+2]
        co, si = np.cos(k*x), -k*np.sin(k*x)
        h = r*r*(3-2*r)
        d = 6*r*(1-r)
        z = (1-h)*y0+h*y1+.001*r*(r-1)*((r-1)*v0+r*v1)
        dz = 1000*d*(y1-y0)+(3*r*r-4*r+1)*v0+r*(3*r-2)*v1
        f = curve(abs(x))+z@co
        fx = np.sign(x)*curve(abs(x), 1)+z@si
        return [v, -(1-v*v)*(fx+v*(dz@co)), np.exp(f)*np.sqrt(1-v*v)]

    def exit_event(t, state):
        return abs(state[0])-edge

    exit_event.direction = 1
    exit_event.terminal = True
    mu = q*np.exp(curve(edge))/peak
    init = [edge, -np.sqrt(1-mu*mu), 0.]
    sol = solve_ivp(rhs, (0., (len(modes)-1)/1000), init, method="DOP853",
                    dense_output=True, events=exit_event, rtol=2e-11, atol=1e-12, max_step=.003)
    if sol.status != 1 or np.sign(sol.y[0, -1]) != side:
        raise ValueError("independent exit failed")
    times = np.linspace(0., sol.t[-1], 201)
    return [float(times[-1]), float(sol.y[2, -1])], np.column_stack([times, sol.sol(times)[0]]).tolist()
