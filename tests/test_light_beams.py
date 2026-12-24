"""Light-like beams that fill the handle and keep time with the waves by their own weight.

Simulations here use mouth angles of 0.25 and more. The registered ones are 0.18, 0.21 and 0.24.
"""

import json
import math
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

from experiments.closure_ledger import light_beams_probe as probe
from geometrodynamics.waves import flux_detector as fd
from geometrodynamics.waves import light_beams as lb
from geometrodynamics.waves.antipodal_complex_structure import handle_spectrum


ROOT = Path(probe.__file__).resolve().parents[2]
PROTOCOL = (ROOT / "docs" / "light_beams_prereg.md").read_text()


@pytest.fixture(scope="module")
def wide():
    return lb.plan(0.3)


def table(heading: str) -> dict:
    """Rows of the protocol's table with this first line, by their first cell."""
    lines = PROTOCOL.split(heading)[1].split("\n\n")[0].splitlines()[2:]
    return {cells[0]: cells[1:] for cells in ([c.strip() for c in line.strip("|").split("|")] for line in lines)}


def test_protocol_and_code_state_the_same_limits():
    limits, row = probe.LIMITS, {name: cells[0] for name, cells in table("| | Prediction at all three angles").items()}
    near = f"within {limits['calculation']:g} of the calculat"
    assert all(near in row[name] for name in ("P1", "P4", "P5", "P6"))
    assert f"at least {limits['P1']:g} " in row["P1"] and f"never exceeds {limits['P2']:g}" in row["P2"]
    assert f"within {limits['P3']:g} J" in row["P3"] and f"closes to {limits['P3']:g} " in row["P3"]
    assert f"never passes {limits['P4']:g}." in row["P4"] and f"at least {limits['P5']:g}," in row["P5"]
    assert f"never passes {limits['P6_quarter']:g}, " in row["P6"] and f"never {limits['P6_half']:g}." in row["P6"]
    assert f"within {limits['P7_rate']:.0%}" in row["P7"] and f"exceeds {limits['P7_massless']:g} times" in row["P7"]
    assert (limits["G1"], limits["G2"], limits["G3"]) == (1e-7, 1e-3, 0.005)
    assert "mesh to 10⁻⁷" in PROTOCOL and "agree to 10⁻³" in PROTOCOL and "less\n  than 0.005" in PROTOCOL
    assert f"{probe.RIPPLES} ripples in the loop" in PROTOCOL and probe.TRIPS == 90 and "trips 46 to 90" in PROTOCOL
    assert f"r is {probe.RATIO:g}" in PROTOCOL or f"r = {probe.RATIO:g}" in PROTOCOL
    assert f"r = {probe.KK_RATIO:g}" in PROTOCOL and "√(8/3) = 1.63" in PROTOCOL


def test_protocol_states_the_numbers_of_the_plan():
    rows = table("| a | b | gap | u |")
    assert sorted(float(a) for a in rows) == sorted(probe.ANGLES)
    for a, cells in rows.items():
        p = lb.plan(float(a), ratio=probe.RATIO)
        share = lb.calculated_shares(p, round(p["contacts"]))["share"][-1]
        known = [p["b"], p["gap"], p["energy"], p["weight"], p["strain"], p["angle"], p["contacts"], p["frequency"], share]
        for cell, value in zip(cells, known, strict=True):
            digits = len(cell.rstrip("%").split(".")[1])
            assert cell.rstrip("%") == f"{value * (100 if '%' in cell else 1):.{digits}f}"
        bare = lb.plan(float(a), ratio=probe.RATIO, weightless=True)
        assert str(round(p["contacts"])) in PROTOCOL and str(round(bare["contacts"])) in PROTOCOL
        heavy = lb.plan(float(a), ratio=probe.KK_RATIO, mass=probe.KK_MASS)
        assert f"{lb.ripple_growth(heavy, probe.RIPPLES * math.pi / heavy['L']):.3f}" in PROTOCOL
        assert 1700 < heavy["contacts"] < 7900


def einstein(metric, coordinates):
    """Mixed Einstein tensor ``G^a_b`` of a diagonal metric, from the Christoffel symbols."""
    n, g = len(coordinates), metric
    inverse = [1 / g[i] for i in range(n)]

    def gamma(a, b, c):
        out = 0
        if a == c:
            out += sp.diff(g[a], coordinates[b])
        if a == b:
            out += sp.diff(g[a], coordinates[c])
        if b == c:
            out -= sp.diff(g[b], coordinates[a])
        return inverse[a] * out / 2
    G = [[[gamma(a, b, c) for c in range(n)] for b in range(n)] for a in range(n)]

    def ricci(b, c):
        return sum(sp.diff(G[a][b][c], coordinates[a]) - sp.diff(G[a][b][a], coordinates[c])
                   + sum(G[a][a][d] * G[d][b][c] - G[a][c][d] * G[d][b][a] for d in range(n)) for a in range(n))
    R = {(0, 0): ricci(0, 0), (0, 1): ricci(0, 1), **{(i, i): ricci(i, i) for i in range(1, n)}}
    scalar = sum(inverse[i] * R[i, i] for i in range(n))
    return {(0, 0): inverse[0] * R[0, 0] - scalar / 2, (1, 1): inverse[1] * R[1, 1] - scalar / 2, (0, 1): inverse[0] * R[0, 1]}


@pytest.fixture(scope="module")
def spherical():
    """G^t_t, G^s_s and G^t_s of ``-N^2 dt^2 + A^2 ds^2 + rho^2 dOmega_3`` on the equators of the S^3."""
    t, s, x, y, z = sp.symbols("t s x y z", real=True)
    N, A, rho = sp.Function("N")(t, s), sp.Function("A")(t, s), sp.Function("rho")(s)
    metric = [-N ** 2, A ** 2, rho ** 2, rho ** 2 * sp.sin(x) ** 2, rho ** 2 * sp.sin(x) ** 2 * sp.sin(y) ** 2]
    G = einstein(metric, [t, s, x, y, z])
    return (t, s, N, A, rho), {k: v.subs({x: sp.pi / 2, y: sp.pi / 2}) for k, v in G.items()}


def test_first_order_load_solves_einsteins_equations(spherical):
    """Any E(t, s) of light-like matter whose energy flow is ``-dE/dt``, with the supports of the module."""
    (t, s, N, A, rho), G = spherical
    e, g = sp.symbols("e g", positive=True)
    E, grip = sp.Function("E")(t, s), sp.Function("grip")(s)
    alpha = g * E / (2 * rho ** 2 * rho.diff(s))
    slope = g * (E.diff(s) / (2 * rho ** 2 * rho.diff(s)) + E / rho ** 3
                 - grip * rho.diff(s, 2) * E / (2 * rho ** 2 * rho.diff(s) ** 2))
    lag = 1 + (1 - grip) * rho * rho.diff(s, 2) / (2 * rho.diff(s)) ** 2
    assert sp.simplify(alpha.diff(s) - slope + 2 * g * E * lag / rho ** 3) == 0     # the delay of light
    nu = sp.Function("nu")(t, s)

    def first(expression):
        expression = expression.subs({A: 1 + e * alpha, N: 1 + e * nu}).doit()
        return sp.diff(expression, e).subs(e, 0).doit().subs(nu.diff(s), slope).doit()
    beams = sp.Rational(3, 2) * g * E.diff(s) / rho ** 3
    stretched = 3 * rho.diff(s, 2) / rho * alpha                         # k times the support's change
    assert sp.simplify(-first(G[0, 0]) - beams - stretched) == 0
    assert sp.simplify(first(G[1, 1]) - beams + grip * stretched) == 0
    # G^t_s = k T^t_s, and T^t_s is the energy flow F / rho^3 in the units of ``beams``.
    assert sp.simplify(first(G[0, 1]) + sp.Rational(3, 2) * g * E.diff(t) / rho ** 3) == 0


@pytest.mark.parametrize("layer", [True, False])
def test_full_load_solves_einsteins_equations(spherical, layer):
    """The tt and ss equations inside every element. The mouth between two elements has its own test."""
    (t, s, N, A, rho), G = spherical
    h = lb.handle(0.3, refine=2, layer=layer)
    energy, radius = lb.plan(0.3)["energy"], h["rho"]
    stretch, clock, slope = lb.load(h, energy)
    points = len(h["partial"])
    nodes = np.polynomial.legendre.leggauss(points)[0]

    def rate(f):
        """Derivative along s of a polynomial fit on each element."""
        def derivative(part):
            fit = np.polynomial.legendre.legfit(nodes, part, points - 1)
            return np.polynomial.legendre.legval(nodes, np.polynomial.legendre.legder(fit))
        return np.concatenate([derivative(x) / derivative(y) for x, y in zip(f.reshape(-1, points), h["s"].reshape(-1, points))])
    assert slope == pytest.approx(rate(clock), abs=1e-6 * np.max(slope))
    order = [(rho.diff(s, 2), h["bend"]), (rho.diff(s), h["turn"]), (A.diff(s), rate(stretch)), (N.diff(s), slope),
             (rho, radius), (A, stretch), (N, clock)]
    names = sp.symbols("v0:7")

    def number(expression):
        expression = sp.simplify(expression.subs({N.diff(t): 0, A.diff(t): 0}))
        for (f, _), name in zip(order, names):
            expression = expression.subs(f, name)
        return sp.lambdify(names, expression, "numpy")(*[value for _, value in order])
    l, grip, unit = np.log(stretch), h["grip"], 3 * h["bend"] / radius
    # Work of stretching: d(energy) = -(energy + pressure) dl, integrated in small steps.
    work, steps = np.zeros_like(l), 2000
    for n in range(steps):
        l0, l1 = l * n / steps, l * (n + 0.5) / steps
        half = work + (unit - work + grip * unit * l0 * np.exp(-2 * l0)) * l / steps / 2
        work = work + (unit - half + grip * unit * l1 * np.exp(-2 * l1)) * l / steps
    beams = 3 * lb.KALUZA_KLEIN * energy / clock ** 2 / radius ** 3
    bare = np.where(h["neck"], 0.0, 6.0), np.where(h["neck"], -3 * h["b"] ** 2 / radius ** 4, -3.0)
    density = -number(G[0, 0]) - bare[0] - beams - work
    pressure = number(G[1, 1]) - bare[1] - beams + grip * unit * l * np.exp(-2 * l)
    # What is left is what the volume gave: the same everywhere, with pressure equal to density.
    given = -float(np.median(density))
    assert 0 < given < 0.01 * 6                                          # against the density 6 of the bare space
    assert density == pytest.approx(-given, abs=1e-6 * np.max(beams))
    assert pressure == pytest.approx(-given, abs=1e-6 * np.max(beams))


@pytest.mark.parametrize("a, refine, jump", [(0.26, 1, 0.00415573), (0.26, 3, 0.00415573), (0.18, 1, 0.00088357)])
def test_the_support_has_a_layer_at_the_mouth(a, refine, jump):
    """Israel's conditions from the extrinsic curvature on both sides, with the normal along s.

    The jump of ``K^theta_theta`` is the layer's energy, and here it vanishes. The jump of ``K^t_t`` is then
    ``8 pi G_5`` times its pressure along the sphere.
    """
    p = lb.plan(a, ratio=5.0, refine=refine)
    h = p["handle"]
    A, N, slope = lb.load(h, p["energy"])
    stretch, sphere = (lb.at_mouth(h, f) for f in (np.log(A), h["turn"] / (A * h["rho"])))
    inside, outside = lb.at_mouth(h, slope / (A * N))
    assert stretch[1] == pytest.approx(stretch[0], abs=1e-11) and sphere[1] == pytest.approx(sphere[0], abs=1e-10)
    assert outside - inside == pytest.approx(p["layer"], abs=1e-10) and p["layer"] == pytest.approx(jump, abs=1e-8)
    # The extra pressure along s jumps by 6 l exp(-2 l), and the layer balances it.
    l = stretch[0]
    assert 6 * l * math.exp(-2 * l) == pytest.approx(3 * sphere[0] * p["layer"], rel=1e-10)
    # There is no other layer: dN / ds vanishes at the centre and at the equator.
    points = len(h["partial"])
    ends = np.polynomial.legendre.legfit(np.polynomial.legendre.leggauss(points)[0], slope.reshape(-1, points).T, points - 1)
    assert [(-1.0) ** np.arange(points) @ ends[:, 0], ends[:, -1].sum()] == pytest.approx([0, 0], abs=1e-8 * np.max(slope))


def test_a_support_without_a_layer_changes_little():
    usual, other = (lb.plan(0.24, ratio=5.0, layer=layer) for layer in (True, False))
    A, N, slope = lb.load(other["handle"], other["energy"])
    inside, outside = lb.at_mouth(other["handle"], slope / (A * N))
    assert outside == pytest.approx(inside, abs=1e-10) and other["layer"] == 0
    assert 0.97 < other["energy"] / usual["energy"] < 1 < other["contacts"] / usual["contacts"] < 1.04
    shares = [lb.calculated_shares(p, round(p["contacts"]))["share"][-1] for p in (usual, other)]
    assert shares[1] == pytest.approx(shares[0], abs=0.002)


def test_the_waves_see_the_layer_as_the_limit_of_a_smooth_support():
    """If the extra pressure changes over a width d around the mouth, the frequencies differ by the order of d^2."""
    a, h = 0.26, lb.handle(0.26, refine=4)
    energy, mouth, change = 0.0147, math.sin(a) * math.cos(a), []
    sharp = lb.waves(h, -1, energy)["omega"][:4]
    for width in (0.04, 0.02):
        x = np.clip((h["s"] - mouth + width) / (2 * width), 0, 1)
        edge = h["b"] ** 2 / ((mouth - width) ** 2 + h["b"] ** 2) ** 2
        smooth = np.where((x > 0) & (x < 1), edge - (1 + edge) * x, h["bend"] / h["rho"])
        soft = dict(h, grip=smooth * h["rho"] / h["bend"])
        change.append(np.max(np.abs(lb.waves(soft, -1, energy)["omega"][:4] - sharp)))
    assert change[1] < 0.3 * change[0] < 3e-5


def test_the_unloaded_handle_is_the_known_one():
    h = lb.handle(0.25)
    known = handle_spectrum(0.25, 0, omega_max=12.0, refine=2)
    for parity in (-1, 1):
        reference = np.array([w for w, sign in known if sign == parity])
        assert lb.waves(h, parity)["omega"][:len(reference)] == pytest.approx(reference, rel=1e-8)
    usual, modes = fd.spherical_modes(0.25, -1, 12.0), lb.waves(h, -1)
    assert modes["omega"][:len(usual["omega"])] == pytest.approx(usual["omega"], rel=1e-10)
    gram = (modes["phi"].T * (2 * h["w"] * h["rho"] ** 3)) @ modes["phi"]
    assert gram[:20, :20] == pytest.approx(np.eye(20), abs=1e-8)


@pytest.mark.parametrize("a, layer", [(0.3, True), (0.2, True), (0.3, False)])
def test_two_ways_to_the_delay_of_the_waves_agree(a, layer):
    """The stress tensor of the waves in the beams' field, and the spectrum of the loaded optical geometry."""
    h, small = lb.handle(a, layer=layer), 1e-6
    bare, loaded = lb.waves(h, -1), lb.waves(h, -1, small)
    omega = bare["omega"][:5]
    X, P = lb.pull(h, {k: bare[k][:, :5] for k in ("phi", "slope")})
    E = 2 * h["s"] + lb.neutral_flux(a, h["s"], 2 * h["L"])
    shift = np.einsum("n,nii->i", E, X) / omega + np.einsum("n,nii->i", E, P) * omega
    assert (loaded["omega"][:5] - omega) / small == pytest.approx(shift, rel=1e-3)
    # Light is delayed more than the beat of the two lowest waves. That is why the design works.
    light = 2 * (loaded["dx"].sum() - h["L"]) / small
    beat = [2 * math.pi / (o["omega"][1] - o["omega"][0]) for o in (bare, loaded)]
    assert light > (beat[1] - beat[0]) / small + 0.4


def test_the_plan_closes_the_gap(wide):
    for p in (wide, lb.plan(0.2)):
        omega = p["odd"][0]
        assert 2 * math.pi / (omega[1] - omega[0]) == pytest.approx(p["period"], abs=1e-8)
        assert p["gap"] == pytest.approx(p["a"] ** 3, rel=0.25)
        assert np.sum(p["v"][:2] ** 2) > 0.99999
        assert p["defects"][:2] == pytest.approx([0, 0], abs=1e-6)
        inside = 4 * p["energy"] * np.interp(p["b"], p["handle"]["s"], p["s"])
        assert p["weight"] == pytest.approx(inside / 8 / p["b"] ** 2)
    off = lb.plan(0.3, scale=0.9)
    # Lighter beams come back too early for the second wave, by a tenth of the gap or somewhat more.
    assert -0.4 * wide["gap"] < off["defects"][1] - off["defects"][0] < -0.2 * wide["gap"]
    assert off["frequency"] == wide["frequency"] and off["crest"] == wide["crest"]


def test_forces_are_the_gradient_of_the_energy(wide):
    rng = np.random.default_rng(1)
    system = lb.LightBeams(wide, 1e-4, 0.3, shells=30)
    system.X += rng.normal(0, 0.05, 60) + system.way * 0.7 * wide["L"]
    system.P *= rng.uniform(0.8, 1.2, 60)
    x, p = system.waves[0][2], system.waves[0][3]
    dX, dP, dx, dp = system.gravity_rates(system.X, system.P, x[:system.n], p[:system.n])

    def slope(array, i, step):
        keep, out = array[i], []
        for sign in (1, -1):
            array[i] = keep + sign * step
            energies = system.energies()
            out.append(energies["gravity"] + energies["pull"])
        array[i] = keep
        return (out[0] - out[1]) / (2 * step)
    for i in range(0, 60, 7):
        assert dX[i] == pytest.approx(slope(system.P, i, 1e-7), abs=1e-6 * np.max(np.abs(dX)))
        assert dP[i] == pytest.approx(-slope(system.X, i, 1e-6), abs=1e-5 * np.max(np.abs(dP)))
    for j in range(3):
        assert dx[j] == pytest.approx(slope(p, j, 1e-6), rel=1e-5, abs=1e-12)
        assert dp[j] == pytest.approx(-slope(x, j, 1e-6), rel=1e-5, abs=1e-12)


def test_gravity_balances_the_electric_push_at_twice_the_charge():
    """At the Kaluza-Klein coupling two shells with energy = 2 charge leave each other alone."""
    p = lb.plan(0.3, scale=1e-6)                                         # the handle itself is not loaded
    system = lb.LightBeams(p, shells=60)
    even = np.abs(system.P)
    uneven = even * (1 + 0.3 * np.cos(math.pi * (system.way * system.X + p["L"]) / p["L"]))
    system.P = system.way * uneven
    gravity = system.gravity_rates(system.X, system.P, np.zeros(system.n), np.zeros(system.n))[1]
    fields = []
    for amount in (uneven, even):
        system.charge = system.way * 0 + amount / 2
        flux, shell, node, profile = system.cloud_flux()
        fields.append(np.bincount(shell, (flux * system.density)[node] * profile, len(system.X)))
    electric = uneven / 2 * (fields[0] - fields[1])
    assert electric == pytest.approx(-gravity, abs=1e-5 * np.max(np.abs(gravity)))
    assert np.max(np.abs(gravity)) > 0


def test_one_round_trip_turns_the_detector_by_the_calculated_angle(wide):
    action = wide["b"] ** 2 * wide["angle"] / 8
    for phase in (0.0, math.pi / 2):
        system = lb.LightBeams(wide, action, phase)
        for _ in range(4):
            system.round_trip()
        turned = math.asin(math.sqrt(system.detector_energy() / wide["frequency"] / action))
        assert turned == pytest.approx(4 * wide["angle"], rel=0.01)


def run(p, trips, **options):
    action = p["b"] ** 2 * p["angle"] / 8
    system = lb.LightBeams(p, action, **options)
    first, shares = system.energies(), []
    for _ in range(trips):
        system.round_trip()
        shares.append(system.detector_energy() / p["frequency"] / action)
    return np.array(shares), first, system


def test_transfer_follows_the_trip_by_trip_calculation(wide):
    trips = round(wide["contacts"])
    shares, first, system = run(wide, trips)
    known = lb.calculated_shares(wide, trips)["share"]
    assert np.max(np.abs(shares - known)) < 0.02 and shares[-1] > 0.95
    last = system.energies()
    gain = last["detector"] - first["detector"]
    assert last["total"] == pytest.approx(first["total"], abs=5e-3 * gain)
    action = wide["b"] ** 2 * wide["angle"] / 8
    assert 1 - system.odd_action() / action == pytest.approx(shares[-1], abs=0.005)
    assert system.running() and wide["weight"] < system.weight() < 1.4 * wide["weight"]


def test_without_gravity_the_beams_run_ahead_of_the_waves(wide):
    p = lb.plan(0.3, weightless=True)
    trips = round(p["contacts"])
    shares = run(p, trips)[0]
    known = lb.calculated_shares(p, trips)["share"]
    assert np.max(np.abs(shares - known)) < 0.02
    assert shares.max() < 0.6 < lb.calculated_shares(wide, trips)["share"].max()


@pytest.mark.parametrize("mass", [0.0, math.sqrt(8 / 3)])
def test_ripples_grow_only_with_mass(mass):
    p = lb.plan(0.25, ratio=40.0, mass=mass)
    k, shells, size = 12 * math.pi / p["L"], 192, 1e-6
    system = lb.LightBeams(p, shells=shells, thickness=0.04)
    system.charge, system.still = 0 * system.charge, 0 * system.still
    lead = system.way * system.X
    system.X += system.way * size * np.cos(k * lead)
    seen = []
    for n in range(1, 61):
        system.round_trip()
        moved = (system.way * system.X - lead)[:shells]
        seen.append(abs(np.mean((moved - moved.mean()) * np.exp(-1j * k * lead[:shells]))) * 2 / size)
    if mass:
        rate = np.polyfit(np.arange(30), np.log(seen[30:]), 1)[0]
        assert rate == pytest.approx(lb.ripple_growth(p, k), rel=0.06)
    else:
        assert max(seen) < 1.01 and lb.ripple_growth(p, k) == 0


def test_short_ripples_grow_as_the_closed_form_says():
    p = lb.plan(0.25, ratio=40.0, mass=math.sqrt(8 / 3))
    short = lb.ripple_growth(p, math.inf)
    fine = dict(p, handle=lb.handle(0.25, refine=8))
    assert lb.ripple_growth(fine, math.inf) == pytest.approx(short, rel=1e-10)
    slip = p["period"] / p["gamma"] ** 2
    for k in (90.0, 180.0, 360.0):                                      # resolved, and closer to the limit each time
        assert (lb.ripple_growth(fine, k) / short) ** 2 == pytest.approx(1 - (short / slip / k) ** 2, abs=1e-4)
    assert lb.ripple_growth(p, 8.0) == 0                                # gravity's delay holds long ones together


@pytest.mark.parametrize("a", [0.24, 0.18])
def test_a_ripple_that_the_mesh_does_not_resolve_is_refused(a):
    """The nodes give the integral over sin^2(k s) at k = 3000 wrong by 16 to 22 per cent."""
    p = lb.plan(a, ratio=40.0, mass=math.sqrt(8 / 3))
    h, b, mouth = p["handle"], p["b"], math.sin(a) * math.cos(a)

    def integral(k, nodes):
        out = 0.0
        for left, right in ((0.0, mouth), (mouth, h["L"])):
            s = left + (np.arange(nodes) + 0.5) / nodes * (right - left)
            rho = np.where(s < mouth, np.hypot(s, b), np.sin(a + s - mouth))
            out += np.sum(np.sin(k * s) ** 2 / rho ** 3) * (right - left) / nodes
        return out
    on_nodes = {k: np.sum(h["w"] * np.sin(k * h["s"]) ** 2 / h["rho"] ** 3) for k in (43.0, 3000.0)}
    assert on_nodes[43.0] == pytest.approx(integral(43.0, 20000), rel=1e-5)
    assert abs(on_nodes[3000.0] / integral(3000.0, 100000) - 1) > 0.15
    assert lb.ripple_growth(p, 43.0) > 0
    with pytest.raises(ValueError):
        lb.ripple_growth(p, 3000.0)


def test_a_mass_that_closes_the_gap_alone_is_refused():
    with pytest.raises(ValueError):
        lb.plan(0.25, ratio=6.0, mass=math.sqrt(8 / 3))


def test_the_archived_run_gives_the_numbers_of_the_report():
    run = json.loads(sorted((probe.HERE / "runs").glob("*_light_beams_probe/probe.json"))[-1].read_text())
    assert run["verdict_class"] == "LIGHT_BEAMS_TRANSFER_THE_ACTION_IN_THIS_MODEL" and not run["failed_predictions"]
    assert len(run["tests"]) == 10 and all(t["pass"] for t in run["tests"])
    report = (ROOT / "docs" / "light_beams.md").read_text()

    def row(start):
        cells = report.split(f"\n| {start}")[1].split("\n")[0].split("|")[1:4]
        return [[float(x) for x in cell.replace("**", "").replace("−", "-").replace("→", "/").split("/")] for cell in cells]
    for i, a in enumerate(("0.24", "0.21", "0.18")):
        data = run["by_mouth_angle"][a]
        main, change = data["main"][0], data["main"][0]["change_over_gain"]
        rest = change["total"] - sum(change[x] for x in ("odd", "detector", "clouds", "gravity"))
        for start, values in (
                ("Neck radius b", [data["b"]]),
                ("r²/b² of the energy inside the neck, start → most", [data["weight"], main["largest_weight"]]),
                ("Round trips M\\*", [data["contacts"]]),
                ("**P1, P2.** Detector's share at M\\*", [main["share"]]),
                ("— calculated beforehand", [main["calculated"]]),
                ("**P4.** Without the beams' gravity: best share", [data["weightless"]["best_share"]]),
                ("**P5.** 10% too little / too much energy: best share",
                 [data["energy"][x]["best_share"] for x in ("0.9", "1.1")]),
                ("**P6.** Packet a quarter / half a round trip late: best share",
                 [data["late"][x]["best_share"] for x in ("0.25", "0.5")]),
                ("**P7.** Ripples with Kaluza–Klein mass: growth over calculation",
                 [data["ripple"]["rate"] / data["ripple"]["calculated"]]),
                ("Packet |", [change["odd"]]), ("Beams |", [change["clouds"]]),
                ("Gravity of the uneven beams |", [change["gravity"]]),
                ("Even waves, and electric energy without the detector's own |", [rest])):
            places = 0 if "Round trips" in start else 4 if "radius" in start else 3
            shown = row(start.rstrip("|").rstrip())[i]
            assert shown == pytest.approx(values, abs=0.51 * 10.0 ** -places), (a, start)
        assert abs(change["total"]) < 4e-4
