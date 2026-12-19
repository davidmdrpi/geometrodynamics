"""Two reciprocal Bragg channels and a proper-time receiver on the #402 orbit.

Exchange-only amplitudes have unit total squared norm. Physical field action is I times
that norm. Mechanical momenta have the original #400 units.
"""

import json
from dataclasses import asdict, dataclass

import numpy as np

from . import phase_matched_aperture as pm

wave = pm.wave
cycle = wave.cycle
I = wave.K / 1024
OUT = pm.OUT.parent / "20261212_reciprocal_storage"


@dataclass(frozen=True)
class Design:
    source: float = 192
    convert: float = 41
    hard_shift: float = -13.4
    soft_shift: float = -20.3
    catch: float = 9
    bright: float = 29.3
    store: float = 34
    mix: float = 15.5
    hard_width: float = 4
    soft_width: float = 1
    bias: float = 2.64
    # full integer bands of #402
    hard_span: int = 120
    soft_span: int = 24

    def reflector(self):
        return np.array(
            [[self.hard_shift, self.convert], [self.convert, self.soft_shift]], float
        )

    def receiver(self):
        return np.array([[self.bright, self.mix], [self.mix, self.store]], float)


def orbit(speed):
    if speed == 0.802:
        return json.loads((wave.geometry.OUT / "geometry.json").read_text())["cases"][
            "0.802"
        ]
    return wave.geometry.evaluate(
        cycle.START, *wave.geometry.solve(cycle.START, speed=speed)
    )


@dataclass(frozen=True)
class SplitPorts(Design):
    """Independent centers and widths, still conjugate under reversal."""

    source_bias: float = 0
    catch_bias: float = 0
    converter_soft_bias: float = 0
    converter_hard_width: float = 4
    converter_soft_width: float = 1


def basis(design):
    """Rows 0,1,2,3 select hard+, hard-, soft+, soft- respectively."""

    def band(center, width, span, bias=0.0):
        j = np.arange(center - span, center + span + 1)
        w = np.exp(-0.5 * ((j - center - bias) / width) ** 2)
        return j, w / np.linalg.norm(w)

    split = isinstance(design, SplitPorts)
    h, wh = band(
        1024, design.hard_width, design.hard_span, design.source_bias if split else 0
    )
    s, ws = band(
        111, design.soft_width, design.soft_span, design.catch_bias if split else 0
    )
    _, ah = band(
        1024,
        design.converter_hard_width if split else design.hard_width,
        design.hard_span,
        design.bias,
    )
    if split:
        _, soft_a = band(
            111,
            design.converter_soft_width,
            design.soft_span,
            design.converter_soft_bias,
        )
    else:
        soft_a = ws
    j = np.r_[h, -h, s, -s]
    cut = 2 * len(h)
    A = np.zeros((4, len(j)))
    A[0, : len(h)] = A[1, len(h) : cut] = ah
    A[2, cut : cut + len(s)] = A[3, cut + len(s) :] = soft_a
    B = np.zeros((2, len(j)))
    B[0, :cut] = np.tile(wh, 2) / np.sqrt(2)
    B[1, cut:] = np.tile(ws, 2) / np.sqrt(2)
    return j, A, B, cut


def gate(snapshot):
    return bool(
        snapshot["stored"] >= 0.9
        and all(abs(snapshot[k] - 1) <= 0.05 for k in ("A_ratio", "catch_ratio"))
    )


@dataclass(frozen=True)
class Rim:
    """Normal-mode frequencies and couplings replacing the entire soft receiver."""

    omega: np.ndarray
    g: np.ndarray
    real_force: bool = False

    def __post_init__(self):
        if (
            np.iscomplexobj(self.omega)
            or self.omega.ndim != 1
            or self.g.shape != self.omega.shape
            or len(self.g) < 2
            or not np.all(np.isfinite(self.omega) & (self.omega > 0))
            or not np.all(np.isfinite(self.g))
            or np.iscomplexobj(self.g)
            or np.linalg.norm(self.g) == 0
        ):
            raise ValueError("invalid real rim spectrum")


@dataclass(frozen=True)
class Resonator:
    """A complex displacement with two real quadratures and a free mass."""

    omega: float
    direct: np.ndarray
    link: np.ndarray

    def __post_init__(self):
        if (
            not 0 < self.omega < np.inf
            or self.direct.shape != (2, 2)
            or self.link.shape != (2,)
            or np.iscomplexobj(self.direct)
            or np.iscomplexobj(self.link)
            or not np.all(np.isfinite(self.potential()))
            or not np.allclose(self.direct, self.direct.T, atol=1e-12, rtol=0)
            or np.linalg.eigvalsh(self.response(0))[0] < -1e-10
        ):
            raise ValueError("require a real passive resonator")

    def response(self, frequency):
        return self.direct + (
            2 * self.omega / (frequency**2 - self.omega**2)
        ) * np.outer(self.link, self.link)

    def potential(self):
        # The free oscillator supplies the missing omega/2 displacement term.
        return np.block(
            [[self.direct, self.link[:, None]], [self.link[None, :], np.zeros((1, 1))]]
        )


@dataclass(frozen=True)
class ArmState:
    """Physical coordinates ordered by role, converter first and bank second."""

    q: np.ndarray
    p: np.ndarray
    bank: np.ndarray
    field: np.ndarray
    auxiliary: np.ndarray


def evolve(
    row,
    design=Design(),
    steps=16384,
    trace=None,
    dwell=0.05,
    *,
    receiver=None,
    sample=None,
    rim=None,
    source_phase=0.0,
    real_converter=False,
    real_source=False,
    expanding=False,
    field_sample=None,
    resonator=None,
    fixed_arm=False,
    initial=None,
    relative_phase=0.0,
):
    """Exact interaction substeps and midpoint dust drift with opposite kicks."""
    if (expanding or real_converter or real_source) and (
        rim is None or not rim.real_force
    ):
        raise ValueError("expansion and real network require the real rim")
    if fixed_arm and not (real_converter and real_source and resonator is not None):
        raise ValueError("fixed arm requires the passive real network")
    if initial is not None and not (fixed_arm and expanding):
        raise ValueError("initial state requires a fixed expanding arm")
    if relative_phase and (not expanding or initial is not None):
        raise ValueError("relative phase requires a clean expanding precursor")
    j, A, B, cut = basis(design)
    A = A.astype(complex)
    B = B.astype(complex)
    AT, BT = A.T.copy(), B.T.copy()
    # Columns collect the two time-reversed channels.
    ar = np.array([[0, 1], [3, 2]])
    R = design.reflector()
    if rim is None:
        M = design.receiver() if receiver is None else receiver
        lam, V = np.linalg.eigh(M)
        catch = design.catch
    else:
        if receiver is not None:
            raise ValueError("supply only one receiver")
        lam = rim.omega
        catch = np.linalg.norm(rim.g)
        direction = rim.g / catch
    history = cycle.expansion(row["launch"], row["d"], row["birth"])
    start = history[-1].at(np.pi)
    t0 = np.pi
    qa, qb = start.a.x + row["d"], start.b.x
    pa, pb = start.a.p, start.b.p
    _, k, mg = row["launch"]
    hard = (1 - mg) / I
    f = np.zeros(len(j), complex)
    x = np.zeros(1 + len(lam), complex)  # hard source followed by receiver coordinates
    x[0] = np.exp(1j * source_phase)
    if expanding:
        # a denotes the converter and b the active oscillator bank.
        # These roles are played by physical B and A respectively on expansion.
        pre = history[0]
        start = cycle.State(pre.b, pre.a, 0.0)
        t0 = pre.a.t
        qa, qb = pre.b.x + row["d"], pre.a.x
        pa, pb = pre.b.p, pre.a.p
        upper = ((pre.a.m - mg) / I - lam[0]) / (lam[1] - lam[0])
        if not 0 <= upper <= 1:
            raise ValueError("precursor mass outside the fundamental doublet")
        x[1:3] = x[0] * np.sqrt([1 - upper, upper])
        x[2] *= np.exp(1j * relative_phase)
        x[0] = 0
        dt = (np.pi - t0) / steps
    else:
        dt = (row["closure"]["reunion"] - np.pi) / steps
    if fixed_arm:
        dt = (np.pi - row["birth"]) / steps
    free = np.exp(-1j * abs(j) * dt)
    eig, U = np.linalg.eigh(R)
    rot = (U * np.expm1(-0.5j * dt * eig)) @ U.T
    aux = np.zeros(2, complex)
    if resonator is not None:
        if not real_converter:
            raise ValueError("resonator requires a real converter")
        R = resonator.potential()
        aux_drift = np.exp(-1j * dt * resonator.omega)

    def aux_action():
        return np.vdot(aux, aux).real

    coupling = np.array([design.source, catch])
    sn = -1j * np.sin(coupling * dt / 2)
    cm = -2 * np.sin(coupling * dt / 4) ** 2
    kick = work = 0.0
    e0 = (
        cycle.H(t0, pa, 1.0) + cycle.H(t0, pb, start.b.m)
        if expanding
        else np.hypot(pa, 2) + np.hypot(pb, 2)
    )
    err = np.zeros(3)

    def mass():
        soft = M @ x[1:] if rim is None else lam * x[1:]
        return mg + I * (hard * abs(x[0]) ** 2 + np.vdot(x[1:], soft).real)

    def at_b():
        nonlocal pb, kick
        local = phase_b * f
        u = B @ local
        if rim is None:
            delta = BT @ (cm * u + sn * x[:2])
            x[:2] += cm * x[:2] + sn * u
        else:
            pair = np.array([x[0], direction @ x[1:]])
            field_step = cm * u + sn * pair
            port_step = cm * pair + sn * u
            if rim.real_force:
                # H/I = 4 g Re(c) Re(b). Both real parts stay fixed for dt/2.
                field_step[1] = -1j * dt * catch * pair[1].real
                port_step[1] = -1j * dt * catch * u[1].real
            if real_source:
                field_step[0] = -1j * dt * design.source * pair[0].real
                port_step[0] = -1j * dt * design.source * u[0].real
            delta = BT @ field_step
            x[0] += port_step[0]
            x[1:] += direction * port_step[1]
        f[:] += phase_b.conj() * delta
        momentum = j * (2 * (local.conj() * delta).real + abs(delta) ** 2)
        pb -= I * momentum.sum()
        kick -= I * momentum[cut:].sum()

    def at_a():
        nonlocal pa
        local = phase_a * f
        u = A @ local
        if real_converter:
            y = u[ar]
            if resonator is not None:
                y = np.vstack((y, aux))
            change = (-0.5j * dt) * (R @ (y + y[:, ::-1].conj()))
            u[ar] = change[:2]
            if resonator is not None:
                aux[:] += change[2]
        else:
            u[ar] = rot @ u[ar]
        delta = AT @ u
        f[:] += phase_a.conj() * delta
        pa -= I * (j @ (2 * (local.conj() * delta).real + abs(delta) ** 2))

    def inspect(t, initialize=False):
        nonlocal e0
        occ = abs(f) ** 2
        y = (A @ (phase_a * f))[ar]
        ports = x[:2] if rim is None else np.array([x[0], direction @ x[1:]])
        drive = coupling * (B @ (phase_b * f))
        if resonator is not None:
            y = np.vstack((y, aux))
        interact = np.vdot(y, R @ y).real + 2 * np.vdot(ports, drive).real
        if rim is not None and rim.real_force:
            interact += 2 * (ports[1] * drive[1]).real
        if real_source:
            interact += 2 * (ports[0] * drive[0]).real
        if real_converter:
            interact += np.vdot(y, R @ y[:, ::-1].conj()).real
        if resonator is not None:
            interact += resonator.omega * aux_action()
        a = cycle.scale(t)
        E = np.hypot(pa, a) + np.hypot(pb, a * mass()) + I * (abs(j) @ occ + interact)
        if initialize:
            e0 = E
            return
        err[:] = np.maximum(
            err,
            abs(
                np.array(
                    [
                        occ.sum() + np.vdot(x, x).real + aux_action() - 1,
                        pa + pb + I * (j @ occ) - momentum0,
                        E - e0 - work,
                    ]
                )
            ),
        )

    def obs(t):
        bright = abs(x[1]) ** 2
        dark = abs(x[2]) ** 2 if len(x) == 3 else np.vdot(x[2:], x[2:]).real
        extra = {}
        if rim is not None:
            bright = abs(direction @ x[1:]) ** 2
            total = np.vdot(x[1:], x[1:]).real
            dark = total - bright
            low, high = abs(x[1:3]) ** 2
            extra = {
                "low": low,
                "high": high,
                "overtones": total - low - high,
                "action": abs(x[0]) ** 2 + total + np.vdot(f, f).real,
            }
        if resonator is not None:
            extra["auxiliary"] = aux_action()
            extra["action"] += extra["auxiliary"]
        return {
            **extra,
            "eta": t,
            "separation": qa - qb - row["d"],
            "source": abs(x[0]) ** 2,
            "bright": bright,
            "internal": dark,
            "stored": bright + dark,
            "hard": np.vdot(f[:cut], f[:cut]).real,
            "backward": np.vdot(
                f[cut + (len(j) - cut) // 2 :], f[cut + (len(j) - cut) // 2 :]
            ).real,
            "forward": np.vdot(
                f[cut : cut + (len(j) - cut) // 2], f[cut : cut + (len(j) - cut) // 2]
            ).real,
            "A_kick": pa - start.a.p,
            "catch_kick": kick,
            "source_kick": pb - start.b.p - kick,
            "A_ratio": (pa - start.a.p) / (wave.K + k),
            "catch_ratio": -kick / k,
        }

    momentum0 = start.a.p + start.b.p
    if initial is not None:
        qa, qb = initial.q[0] + row["d"], initial.q[1]
        pa, pb = initial.p
        x[:], f[:], aux[:] = initial.bank, initial.field, initial.auxiliary
        momentum0 = pa + pb + I * (j @ abs(f) ** 2)
    phase_a = np.exp(1j * j * qa)
    phase_b = np.exp(1j * j * qb)
    if initial is not None:
        inspect(t0, initialize=True)
    last = obs(t0)
    if trace is not None:
        trace.append(last)
    reunion = None
    crossings = {}
    low = 1.0
    peak = 0.0
    share_min = 1.0
    stop_index = steps + 1 if expanding or fixed_arm else int((np.pi - 1e-6) / dt)
    for i in range(1, stop_index):
        t = t0 + i * dt
        at_b()
        at_a()
        ma = mass()
        a = cycle.scale(t - dt / 2)
        work += sum(
            np.hypot(p, m * cycle.scale(t)) - np.hypot(p, m * cycle.scale(t - dt))
            for p, m in ((pa, 1), (pb, ma))
        )
        qa += dt * pa / np.hypot(pa, a)
        H = np.hypot(pb, a * ma)
        qb += dt * pb / H
        f *= free
        if resonator is not None:
            aux[:] *= aux_drift
        tau = dt * a * a * ma / H
        x[0] *= np.exp(-1j * hard * tau)
        if rim is None:
            x[1:] += V @ (np.expm1(-1j * lam * tau) * (V.T @ x[1:]))
        else:
            x[1:] *= np.exp(-1j * lam * tau)
        phase_a = np.exp(1j * j * qa)
        phase_b = np.exp(1j * j * qb)
        at_a()
        at_b()
        if expanding or fixed_arm:
            if trace is not None and (i % max(1, steps // 1024) == 0 or i == steps):
                trace.append(obs(t))
            if i % 16 == 0 or i == steps:
                inspect(t)
            if i == steps and fixed_arm:
                state = ArmState(
                    np.array([qa - row["d"], qb]), np.array([pa, pb]), x, f, aux
                )
                return state, err.tolist()
            if i == steps:
                return {
                    "steps": steps,
                    "birth_upper": upper,
                    **({"auxiliary": aux_action()} if resonator is not None else {}),
                    "mass": mass(),
                    "x_A": qb,
                    "x_B": qa - row["d"],
                    "p_A": pb,
                    "p_B": pa,
                    "hard_phase": np.angle(x[0]),
                    "hard": abs(x[0]) ** 2,
                    "soft": np.vdot(x[1:], x[1:]).real,
                    "field": np.vdot(f, f).real,
                    "errors": err.tolist(),
                }
            continue
        now = obs(t)
        if sample is not None and i % max(1, steps // 2048) == 0:
            sample(
                now,
                qa,
                qb,
                f[cut + (len(j) - cut) // 2 :],
                V.T @ x[1:] if rim is None else x[1:].copy(),
            )
        if i % 16 == 0:
            inspect(t)
        if trace is not None and i % max(1, steps // 1024) == 0:
            trace.append(now)

        def between(frac, last=last, now=now):
            return {key: v + frac * (now[key] - v) for key, v in last.items()}

        for name, value in (("source", 0.9), ("source", 0.1), ("stored", 0.9)):
            label = name + str(value)
            if (
                label not in crossings
                and (last[name] - value) * (now[name] - value) <= 0
                and now[name] != last[name]
            ):
                crossings[label] = (
                    t - dt + dt * (value - last[name]) / (now[name] - last[name])
                )
        if reunion is None and now["separation"] >= 2 * np.pi:
            reunion = between(
                (2 * np.pi - last["separation"])
                / (now["separation"] - last["separation"])
            )
            if field_sample is not None:
                field_sample(t, pa, phase_a * f)
            low = reunion["stored"]
            share_min = low / reunion.get("action", 1.0)
            peak = max(peak, low)
            inspect(t)
        if reunion is None:
            peak = max(peak, now["stored"])
        else:
            stop = reunion["eta"] + dwell
            if t >= stop:
                if field_sample is not None:
                    field_sample(t, pa, phase_a * f)
                end = between((stop - last["eta"]) / dt)
                low = min(low, end["stored"])
                share_min = min(share_min, end["stored"] / end.get("action", 1.0))
                inspect(t)
                if trace is not None:
                    trace.append(end)
                break
            low = min(low, now["stored"])
            share_min = min(share_min, now["stored"] / now.get("action", 1.0))
        last = now
    else:
        raise ValueError("missing reunion or dwell")
    return dict(
        steps=steps,
        design=asdict(design),
        **({} if not source_phase else {"source_phase": source_phase}),
        **({} if receiver is None else {"receiver_override": M.tolist()}),
        **(
            {}
            if rim is None
            else {
                "rim": {
                    "omega": lam.tolist(),
                    "g": rim.g.tolist(),
                    "real_force": rim.real_force,
                }
            }
        ),
        reunion=reunion,
        after=end,
        dwell_min=low,
        **(
            {}
            if rim is None
            else {
                "share_min": share_min,
                "real_source": real_source,
                "real_converter": real_converter,
            }
        ),
        peak=peak,
        crossings=crossings,
        errors=err.tolist(),
        joint=gate(reunion),
    )


# Separate in-sample sensitivity example. It sacrifices the ideal timing screen.
INTERNAL = Design(
    source=110,
    convert=21,
    hard_shift=-5.3,
    soft_shift=-6.2,
    catch=6.55,
    bright=31.5,
    store=35.25,
    mix=11.4,
    bias=2.25,
)
