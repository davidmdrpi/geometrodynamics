"""Independent continuous-time reference in B's frame (no split maps)."""

import json

import numpy as np
from scipy.integrate import solve_ivp

from .reciprocal_storage import OUT, ArmState, Design, I, basis, cycle, orbit, wave


def reference(
    row,
    des=None,
    rtol=2e-12,
    *,
    normal_modes=False,
    rim=None,
    real_network=False,
    expanding=False,
    source_phase=0.0,
    resonator=None,
    relative_phase=0.0,
    reflected_birth=False,
    history_initial=None,
):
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
    if (real_network or expanding) and (rim is None or not rim.real_force):
        raise ValueError("real rim required")
    history = cycle.expansion(row["launch"], row["d"], row["birth"])
    init = (
        history[-1].at(np.pi)
        if not expanding
        else cycle.State(history[0].b, history[0].a, 0.0)
    )
    # Opposite Fourier index, in this implementation's independent ordering.
    opposite = np.roll(np.arange(len(j)), len(j) // 2)
    if rim is not None and normal_modes:
        raise ValueError("rim state already uses the normal basis")
    start = 7 if rim is None else 5 + len(rim.g)
    if resonator is not None:
        if not real_network:
            raise ValueError("reference resonator requires real network")
        start += 2  # displacement and scaled velocity, not traveling amplitudes
    if relative_phase and not expanding:
        raise ValueError("relative phase requires expansion")
    end = start + len(j)
    replay = history_initial is not None
    y0 = np.zeros(end + (2 if replay else 0), complex)
    y0[:5] = [init.a.x - init.b.x, init.a.p, init.b.p, 0, np.exp(1j * source_phase)]
    if expanding:
        fractions = np.linalg.solve(
            [[1.0, 1.0], rim.omega[:2]], [1.0, (init.b.m - m0) / I]
        )
        y0[5:7] = np.sqrt(fractions) * y0[4]
        y0[6] *= np.exp(1j * relative_phase)
        y0[4] = 0

    if replay:
        if resonator is None or not (expanding or reflected_birth):
            raise ValueError("history replay requires a fixed passive arm")
        state = history_initial
        index = {k: i for i, k in enumerate(basis(des)[0])}
        order = [index[k] for k in j]
        y0[:3] = [state.q[0] - state.q[1], *state.p]
        y0[4 : start - 2] = state.bank
        left, right = state.auxiliary
        y0[start - 2 : start] = [
            left + right.conjugate(),
            -1j * (left - right.conjugate()),
        ]
        y0[start:end] = state.field[order] * np.exp(1j * j * state.q[1])
        y0[end] = state.q[1]

    def flow(t, y):
        sep, pa, pb = y[:3].real
        F = y[start:end]
        h = y[4]
        if rim is None:
            c, z = y[5:7]
            excitation = (
                a * abs(c) ** 2 + b * abs(z) ** 2 + 2 * d * (z.conjugate() * c).real
            )
            to_field = catch * c
        else:
            modes = y[5 : 5 + len(rim.g)]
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
        displacement = local + local[opposite].conj() if real_network else local
        action = 0
        for column, (u, v) in enumerate(channels):
            r, s = u @ displacement, v @ displacement
            if resonator is None:
                action += u * (des.hard_shift * r + des.convert * s) + v * (
                    des.convert * r + des.soft_shift * s
                )
            else:
                q, velocity = y[start - 2 : start]
                ports = np.array([r, s])
                if column == 0:
                    forcing = resonator.link @ ports
                load = resonator.direct @ ports + resonator.link * (
                    q if column == 0 else q.conj()
                )
                action += u * load[0] + v * load[1]
        # -dH/dq for each translated port, in physical momentum units.
        a_force = 2 * I * np.vdot(action, j * local).imag
        emit = h + h.conjugate() if real_network else h
        h_force = 2 * I * source * (emit.conjugate() * (hard @ (j * F))).imag
        c_force = 2 * I * (to_field.conjugate() * (soft @ (j * F))).imag
        dy = np.empty_like(y)
        dy[:4] = [
            pa / np.hypot(pa, scale) - pb / H,
            a_force,
            h_force + c_force,
            c_force,
        ]
        dy[4] = -1j * (
            rate * L * h + source * (hard @ (F + F.conj() if real_network else F))
        )
        if rim is None:
            dy[5] = -1j * (rate * (a * c + d * z) + catch * (soft @ F))
            dy[6] = -1j * rate * (b * z + d * c)
        else:
            drive = soft @ F
            if rim.real_force:
                drive = 2 * drive.real
            dy[5 : 5 + len(rim.g)] = -1j * (rate * rim.omega * modes + rim.g * drive)
            if resonator is not None:
                dy[start - 2] = resonator.omega * velocity
                dy[start - 1] = -resonator.omega * q - 2 * forcing
        if replay:
            dy[end] = pb / H
            dy[end + 1] = np.sin(t) * scale * (1 / np.hypot(pa, scale) + m * m / H)
        dy[start:end] = -1j * (
            (abs(j) - j * pb / H) * F
            + action * phase.conj()
            + source * emit * hard
            + to_field * soft
        )
        return dy

    def reunion(t, y):
        return y[0].real - 2 * np.pi

    if reflected_birth and (expanding or resonator is None):
        raise ValueError("reflected birth requires a contracting passive arm")
    reunion.terminal = True
    reunion.direction = 1
    terminal = 2 * np.pi - row["birth"] if reflected_birth else 5.5
    interval = (row["birth"], np.pi) if expanding else (np.pi, terminal)
    sol = solve_ivp(
        flow,
        interval,
        t_eval=np.linspace(*interval, 257) if replay else None,
        y0=y0,
        method="DOP853",
        events=None if expanding or reflected_birth else reunion,
        rtol=rtol,
        atol=rtol * 1e-3,
    )
    if sol.status != (0 if expanding or reflected_birth else 1):
        raise RuntimeError(sol.message)
    if replay:
        inverse = np.argsort(order)

        def sample(y):
            qb = y[end].real
            q, p = y[start - 2 : start]
            return ArmState(
                np.array([y[0].real + qb, qb]),
                y[1:3].real.copy(),
                y[4 : start - 2].copy(),
                (y[start:end] * np.exp(-1j * j * qb))[inverse],
                np.array([q + 1j * p, (q - 1j * p).conjugate()]) / 2,
            )

        return sol.t, [sample(y) for y in sol.y.T], sol.y[3].real, sol.y[-1].real
    y = sol.y[:, -1]
    limit = start if resonator is None else start - 2
    aux = 0.5 * np.vdot(y[limit:start], y[limit:start]).real
    if reflected_birth:
        return {
            "eta": sol.t[-1],
            "pair": (-np.angle(y[5:7])).tolist(),
            "fundamental": (abs(y[5:7]) ** 2).tolist(),
            "field": np.linalg.norm(y[start:]) ** 2,
            "omitted": abs(y[4]) ** 2
            + aux
            + np.linalg.norm(y[7:limit]) ** 2
            + np.linalg.norm(y[start:]) ** 2,
            "rtol": rtol,
        }
    if expanding:
        return {
            **({"auxiliary": aux} if resonator is not None else {}),
            "hard_phase": np.angle(y[4]),
            "hard": abs(y[4]) ** 2,
            "soft": np.linalg.norm(y[5:limit]) ** 2,
            "field": np.linalg.norm(y[start:]) ** 2,
            "separation": -y[0].real,
            "p_A": y[2].real,
            "p_B": y[1].real,
            "rtol": rtol,
        }
    values = {
        "eta": sol.t[-1],
        "stored": float(np.vdot(y[5:limit], y[5:limit]).real),
        **({"auxiliary": aux} if resonator is not None else {}),
        **(
            {"internal": abs(y[6]) ** 2}
            if rim is None
            else {
                "low": abs(y[5]) ** 2,
                "high": abs(y[6]) ** 2,
                "action": np.vdot(y[4:], y[4:]).real - aux,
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
