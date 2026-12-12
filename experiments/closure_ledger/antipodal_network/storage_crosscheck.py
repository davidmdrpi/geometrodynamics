"""Independent continuous-time reference in B's frame (no split maps)."""

import json

import numpy as np
from scipy.integrate import solve_ivp

from .reciprocal_storage import OUT, Design, I, cycle, orbit, wave


def reference(row, des=None, rtol=2e-12, *, normal_modes=False, rim=None):
    if des is None:
        des = Design()
    # Different ordering, explicit signed channel sums and analytic forces.
    jh = np.arange(1024 - des.hard_span, 1025 + des.hard_span)
    js = np.arange(111 - des.soft_span, 112 + des.soft_span)
    j = np.r_[-jh, js, jh, -js]
    high = abs(j) > 500
    source, catch = des.source, des.catch

    def weights(center, width, mask):
        w = mask * np.exp(-0.5 * ((abs(j) - center) / width) ** 2)
        return w / np.linalg.norm(w)

    hard = weights(1024 + getattr(des, "source_bias", 0), des.hard_width, high)
    soft = weights(111 + getattr(des, "catch_bias", 0), des.soft_width, ~high)
    channels = []
    for sign in (1, -1):
        u = weights(
            1024 + des.bias,
            getattr(des, "converter_hard_width", des.hard_width),
            high & (sign * j > 0),
        )
        v = weights(
            111 + getattr(des, "converter_soft_bias", 0),
            getattr(des, "converter_soft_width", des.soft_width),
            ~high & (sign * j < 0),
        )
        channels.append((u, v))
    _, k, m0 = row["launch"]
    L = (1 - m0) / I
    a, b, d = des.bright, des.store, des.mix
    init = cycle.expansion(row["launch"], row["d"], row["birth"])[-1].at(np.pi)
    if rim is not None and normal_modes:
        raise ValueError("rim state already uses the normal basis")
    start = 7 if rim is None else 5 + len(rim.g)
    y0 = np.zeros(start + len(j), complex)
    y0[:5] = [init.a.x - init.b.x, init.a.p, init.b.p, 0, 1]

    def flow(t, y):
        sep, pa, pb = y[:3].real
        F = y[start:]
        h = y[4]
        if rim is None:
            c, z = y[5:7]
            excitation = (
                a * abs(c) ** 2 + b * abs(z) ** 2 + 2 * d * (z.conjugate() * c).real
            )
            to_field = catch * c
        else:
            modes = y[5:start]
            excitation = rim.omega @ abs(modes) ** 2
            to_field = rim.g @ modes
            if rim.real_force:
                to_field = 2 * to_field.real
        m = m0 + I * (L * abs(h) ** 2 + excitation)
        scale = 1 - np.cos(t)
        H = np.hypot(pb, scale * m)
        rate = scale**2 * m / H
        phase = np.exp(1j * j * (sep + row["d"]))
        local = phase * F
        action = 0
        for u, v in channels:
            r, s = u @ local, v @ local
            action += u * (des.hard_shift * r + des.convert * s) + v * (
                des.convert * r + des.soft_shift * s
            )
        # -dH/dq for each translated port, in physical momentum units.
        a_force = 2 * I * np.vdot(action, j * local).imag
        h_force = 2 * I * source * (h.conjugate() * (hard @ (j * F))).imag
        c_force = 2 * I * (to_field.conjugate() * (soft @ (j * F))).imag
        dy = np.empty_like(y)
        dy[:4] = [
            pa / np.hypot(pa, scale) - pb / H,
            a_force,
            h_force + c_force,
            c_force,
        ]
        dy[4] = -1j * (rate * L * h + source * (hard @ F))
        if rim is None:
            dy[5] = -1j * (rate * (a * c + d * z) + catch * (soft @ F))
            dy[6] = -1j * rate * (b * z + d * c)
        else:
            drive = soft @ F
            if rim.real_force:
                drive = 2 * drive.real
            dy[5:start] = -1j * (rate * rim.omega * modes + rim.g * drive)
        dy[start:] = -1j * (
            (abs(j) - j * pb / H) * F
            + action * phase.conj()
            + source * h * hard
            + to_field * soft
        )
        return dy

    def reunion(t, y):
        return y[0].real - 2 * np.pi

    reunion.terminal = True
    reunion.direction = 1
    sol = solve_ivp(
        flow,
        (np.pi, 5.5),
        y0,
        method="DOP853",
        events=reunion,
        rtol=rtol,
        atol=rtol * 1e-3,
    )
    if sol.status != 1:
        raise RuntimeError(sol.message)
    y = sol.y[:, -1]
    values = {
        "eta": sol.t[-1],
        "stored": float(np.vdot(y[5:start], y[5:start]).real),
        **(
            {"internal": abs(y[6]) ** 2}
            if rim is None
            else {
                "low": abs(y[5]) ** 2,
                "high": abs(y[6]) ** 2,
                "action": np.vdot(y[4:], y[4:]).real,
            }
        ),
        "A_ratio": (y[1].real - init.a.p) / (wave.K + k),
        "catch_ratio": -y[3].real / k,
    }
    return dict(
        values=values,
        **(
            {
                "normal_action": (
                    abs(np.linalg.eigh(des.receiver())[1].T @ y[5:7]) ** 2
                ).tolist()
            }
            if normal_modes
            else {}
        ),
        rtol=rtol,
        **(
            {}
            if rim is not None and rim.real_force
            else {"action_error": abs(np.vdot(y[4:], y[4:]).real - 1)}
        ),
        momentum_error=abs(
            y[1].real + y[2].real + I * (j @ abs(y[start:]) ** 2) - init.a.p - init.b.p
        ),
    )


if __name__ == "__main__":
    results = reference(orbit(0.802))
    print(results)
    OUT.mkdir(exist_ok=True, parents=True)
    (OUT / "reference.json").write_text(
        json.dumps(results, allow_nan=False, indent=2) + "\n"
    )
