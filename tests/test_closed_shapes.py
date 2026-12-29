"""Small changes of the closed space with two fluxes: the equations, the false modes, and what grows."""

import math

import numpy as np
import pytest
from scipy.linalg import expm

from experiments.closure_ledger.second_flux_vortex_probe import radial_changes
from geometrodynamics.bulk import closed_shapes as cs
from geometrodynamics.bulk import neck_shapes as ns
from geometrodynamics.bulk import two_flux_space as space

HERE = np.array([0.2, 0.3, 0.45, 0.21, -0.13, 0.32])       # z, theta, l, and three coordinates u of the sphere
STEP, SIZE = 4e-3, 1e-3


def slopes(f, X):
    """All first derivatives, to fourth order"""
    return np.array([(f(X - 2 * s) - 8 * f(X - s) + 8 * f(X + s) - f(X + 2 * s)) / (12 * STEP)
                     for s in STEP * np.eye(6)])


class Anywhere:
    """A space with any N, W, R and chi. It is not at rest, so every term of the equations is tested by itself."""
    q, p, wound, Lambda = 0.17, 0.23, 2.3, 0.7

    @staticmethod
    def shape(l):
        """N, W, R, chi, each with two derivatives"""
        return ((0.8 + 0.3 * l ** 2, 0.6 * l, 0.6),
                (np.sin(l) + 0.1 * l ** 3, np.cos(l) + 0.3 * l ** 2, -np.sin(l) + 0.6 * l),
                (0.7 + 0.2 * np.sin(2 * l), 0.4 * np.cos(2 * l), -0.8 * np.sin(2 * l)),
                (0.4 + 0.5 * l + 0.2 * l * l, 0.5 + 0.4 * l, 0.4))

    def fields(self, l):
        out = dict(wound=self.wound, Lambda=self.Lambda)
        for name, values in zip(("N", "W", "R", "chi"), self.shape(l)):
            out.update({d + name: np.atleast_1d(value) for d, value in zip(("", "d", "dd"), values)})
        return dict(out, H=math.sqrt(8) * self.q / out["R"] ** 3, B=self.p / (out["N"] * out["R"] ** 3))

    def frame(self, X):
        """On the sphere it is left-invariant, with U = sqrt(1 - u^2) - i u.sigma"""
        (N, *_), (W, *_), (R, *_), _ = self.shape(X[2])
        u = X[3:]
        w = math.sqrt(1 - u @ u)
        e = np.diag([N, W, 1.0, 0, 0, 0])
        e[3:, 3:] = R * (w * np.eye(3) + np.outer(u, u) / w - np.einsum("ljm,l->mj", ns.EPSILON, u))
        return e

    def n(self, X, change=np.zeros(4)):
        """The field n, moved by ``change`` along chi and along the frame of the sphere, and still with n^2 = 1"""
        (chi, *_), u = self.shape(X[2])[3], X[3:]
        point = np.append(math.sqrt(1 - u @ u), u)
        along = np.vstack([-u / point[0], np.eye(3)]) @ np.linalg.inv(self.frame(X)[3:, 3:] / self.shape(X[2])[2][0])
        n = np.append(np.cos(chi), np.sin(chi) * point).astype(complex)
        n = n + change[0] * np.append(-np.sin(chi), np.cos(chi) * point) + np.append(0, along @ change[1:])
        return n / np.sqrt(n @ n)


class WithVortex(Anywhere):
    """The same with a complex field phi = g(l) exp(i theta), as two real components"""
    mass, v = 1.7, 0.9

    @staticmethod
    def strength(l):
        """g with two derivatives"""
        return 0.4 + 0.3 * l + 0.5 * l ** 2, 0.3 + l, 1.0

    def potential(self, square):
        """U(|phi|) and the number that multiplies phi in its gradient"""
        return (self.mass ** 2 * (square - self.v ** 2) ** 2 / (8 * self.v ** 2),
                self.mass ** 2 * (square - self.v ** 2) / (2 * self.v ** 2))

    def fields(self, l):
        g, dg, ddg = map(np.atleast_1d, self.strength(l))
        U, pull = self.potential(g ** 2)
        return dict(super().fields(l), g=g, dg=dg, ddg=ddg, U=U, dU=g * pull,
                    ddU=(pull + (self.mass * g / self.v) ** 2, pull))

    def phi(self, X, change=np.zeros(2)):
        """The field, moved by ``change`` along phi and along its phase"""
        along = np.array([np.cos(X[1]), np.sin(X[1])])
        return (self.strength(X[2])[0] + change[0]) * along + change[1] * np.array([-along[1], along[0]])


def disturbance(X, k, m, q, profile, basis):
    """h_ab, B_ab, a_a, x and y in this frame, for a function of degree k and any profile along l"""
    u, d = X[3:], X[2] - HERE[2]
    s = math.sqrt(u @ u)
    Y = expm(-2j * math.asin(s) / s * np.einsum("i,iab->ab", u, ns._spin(k / 2)))[0]
    v = (basis @ (profile[0] + profile[1] * d + profile[2] * d * d / 2)).reshape(-1, k + 1) @ Y
    v = v * np.exp(1j * (q * X[0] + m * X[1]))
    t = np.einsum("p,pab->ab", v[:36], ns.TENSORS)
    return (t + t.T) / 2, (t - t.T) / 2, v[36:42], v[42:46], v[46:]


def by_hand(background, k, m, q, gauge, profile, basis, size):
    """All equations of the full theory with their gauge terms, for a disturbance of this size, as 46 or 48 components"""
    vortex = isinstance(background, WithVortex)

    def parts(X):
        return [size * part for part in disturbance(X, k, m, q, profile, basis)]

    def rest(X):
        return background.frame(X).T @ background.frame(X)

    def g(X):
        return background.frame(X).T @ (np.eye(6) + parts(X)[0]) @ background.frame(X)

    def B(X):
        return background.frame(X).T @ parts(X)[1] @ background.frame(X)

    def a(X):
        return background.frame(X).T @ parts(X)[2]

    def n(X):
        return background.n(X, parts(X)[3] / math.sqrt(background.wound))

    def phi(X):
        return background.phi(X, parts(X)[4]) if vortex else np.zeros(2)

    def H(X):
        d = slopes(B, X)
        out = (d + np.einsum("abc->cab", d) + np.einsum("abc->bca", d)).astype(complex)
        sphere = background.frame(X)[3:, 3:]
        out[3:, 3:, 3:] += background.fields(X[2])["H"][0] * np.linalg.det(sphere) * ns.EPSILON
        return out

    def F(X):
        d, e = slopes(a, X), background.frame(X)
        return d - d.T + background.fields(X[2])["B"][0] * e.T @ cs.SECOND @ e

    def connection(X, g):
        d = slopes(g, X)
        return np.einsum("ad,bdc->abc", np.linalg.inv(g(X)), d + d.transpose(2, 1, 0) - d.transpose(1, 0, 2)) / 2

    def wanted(X):                                          # w_a = c (x . d_a n + y . d_a phi)
        now = background.n(X, parts(X)[3] / math.sqrt(background.wound)) - background.n(X)
        out = gauge * background.wound * slopes(background.n, X) @ now
        return out + gauge * slopes(background.phi, X) @ (phi(X) - background.phi(X)) if vortex else out

    def W(X):
        return g(X) @ np.einsum("abc,bc->a", connection(X, g) - connection(X, rest), np.linalg.inv(g(X))) - wanted(X)

    def root(X):
        return np.sqrt(np.linalg.det(g(X)))

    def three_up(X):
        up = np.linalg.inv(g(X))
        return root(X) * np.einsum("def,da,eb,fc->abc", H(X), up, up, up)

    def two_up(X):
        up = np.linalg.inv(g(X))
        return root(X) * up @ F(X) @ up.T

    def n_up(X):
        return root(X) * np.linalg.inv(g(X)) @ slopes(n, X)

    def phi_up(X):
        return root(X) * np.linalg.inv(g(X)) @ slopes(phi, X)

    def divergence(X):
        G, d, b = connection(X, rest), slopes(B, X), B(X)
        d = d - np.einsum("dca,db->cab", G, b) - np.einsum("dcb,ad->cab", G, b)
        return np.einsum("ca,cab->b", np.linalg.inv(rest(X)), d)

    def source(X):
        d = slopes(a, X) - np.einsum("dca,d->ca", connection(X, rest), a(X))
        return np.sum(np.linalg.inv(rest(X)) * d)

    G, dG = connection(HERE, g), slopes(lambda X: connection(X, g), HERE)
    ricci = (np.einsum("aabc->bc", dG) - np.einsum("caba->bc", dG) + np.einsum("aae,ebc->bc", G, G)
             - np.einsum("ace,eba->bc", G, G))
    up, metric, three, two, dn = np.linalg.inv(g(HERE)), g(HERE), H(HERE), F(HERE), slopes(n, HERE)
    square = np.einsum("acd,bef,ce,df->ab", three, three, up, up)
    maxwell = two @ up @ two.T
    fields = (background.Lambda * metric / 2 + (square - metric * np.sum(up * square) / 6) / 4
              + maxwell - metric * np.sum(up * maxwell) / 8 + background.wound * dn @ dn.T)
    if vortex:
        dphi = slopes(phi, HERE)
        U, pull = background.potential(np.sum(phi(HERE) ** 2))
        fields = fields + dphi @ dphi.T + metric * U / 2
    gauge_terms = slopes(W, HERE) - np.einsum("abc,a->bc", G, W(HERE))
    e = background.frame(HERE)
    back, volume, curl = np.linalg.inv(e), np.linalg.det(e), slopes(divergence, HERE)
    einstein = back.T @ (ricci - fields - (gauge_terms + gauge_terms.T) / 2) @ back
    form = rest(HERE) @ np.einsum("ccab->ab", slopes(three_up, HERE)) @ rest(HERE) / volume + curl - curl.T
    form = -back.T @ form @ back / 2
    light = rest(HERE) @ np.einsum("cca->a", slopes(two_up, HERE)) / volume + slopes(source, HERE)
    here = n(HERE)
    wave = (np.einsum("aai->i", slopes(n_up, HERE)) / root(HERE) + np.sum(up * (dn @ dn.T)) * here
            + W(HERE) @ up @ dn)
    step = 1e-6                                             # directions of the target at rest
    target = [(background.n(HERE, step * d) - background.n(HERE, -step * d)).real / (2 * step) for d in np.eye(4)]
    tensors = np.einsum("ab,pab->p", einstein, ns.TENSORS) + np.einsum("ab,pab->p", form, ns.TENSORS)
    out = [tensors, -back.T @ light / 2, -math.sqrt(background.wound) * np.array(target) @ wave / 2]
    if vortex:
        wave = np.einsum("aai->i", slopes(phi_up, HERE)) / root(HERE) - pull * phi(HERE) + W(HERE) @ up @ dphi
        along = background.phi(HERE) / background.strength(HERE[2])[0]
        out.append(-np.array([along, [-along[1], along[0]]]) @ wave / 2)
    return np.concatenate(out)


@pytest.mark.parametrize("k, two_J, m, gauge, vortex", [
    (0, 0, 1, 0.0, False), (1, 1, 0, 1.0, False), (2, 2, 1, 3.0, False), (3, 1, 2, 1.0, False), (4, 0, 1, 1.0, False),
    (0, 0, 1, 1.0, True), (1, 1, 2, 3.0, True), (2, 0, 1, 0.0, True)])
def test_the_equations_are_those_of_the_full_theory(k, two_J, m, gauge, vortex):
    """For arbitrary fields in an arbitrary space, not only for solutions. The two sides share no algebra."""
    q, rng, background = 0.7, np.random.default_rng(k), WithVortex() if vortex else Anywhere()
    g = background.fields(HERE[2])
    for part in cs.sector(k, two_J, vortex=vortex):
        n = part["size"]
        f = rng.normal(size=(3, n)) + 1j * rng.normal(size=(3, n))
        scale = (1j * q) ** part["odd"]
        zero, first, second = (c[0] for c in cs.equations(part, g, m, q, gauge))
        value = scale * (zero @ f[0] + first @ f[1] + second @ f[2])
        t, form, *others = disturbance(HERE, k, m, q, [value, 0 * value, 0 * value], part["basis"])
        module = np.concatenate([np.einsum("ab,pab->p", t + form, ns.TENSORS), *others])
        up, down = (by_hand(background, k, m, q, gauge, scale * f, part["basis"], size) for size in (SIZE, -SIZE))
        assert np.abs((up - down) / (2 * SIZE) - module).max() < 1e-4 * np.abs(module).max()


def radial_modes(p, mirror):
    """The changes that keep sphere and circle, derived separately and in another gauge"""
    return radial_changes(lambda l: space.fields(p, l), p["b"], p["end"], mirror)


@pytest.mark.parametrize("neck, mirror", [
    ((0.105, 0.55), 1), ((0.105, 0.55), -1), ((0.105, 0.2), 1), ((0.075, 0.5), 1)])
def test_two_separate_derivations_agree(neck, mirror):
    """Every growing change that keeps sphere and circle has the same rate in both"""
    p = space.static_space(*neck)
    q = np.sqrt(radial_modes(p, mirror).astype(complex))
    separate = q[(q.real > 0.01) & (np.abs(q.imag) < 12)]    # as in ``growing``: faster ones are not resolved here
    module = [q for _, q in cs.growing(p, 0, 0, mirror)["shapes"]]

    def ordered(q):
        return sorted(q, key=lambda z: (round(z.real, 4), z.imag))

    assert len(module) == len(separate) > 0
    assert ordered(module) == pytest.approx(ordered(separate), rel=1e-4)


def test_true_modes_do_not_depend_on_the_gauge_and_false_ones_do():
    p = space.static_space(0.105, 0.55)
    part, = (x for x in cs.sector(0, 0) if x["size"] > 3)
    coordinates, = cs.sector(0, 0, 1)

    def largest(part, c):
        return float(cs.modes(part, p, 0, -1, gauge=c).real.max())

    assert largest(part, 0.0) == pytest.approx(largest(coordinates, 0.0), rel=1e-5) == pytest.approx(2.0108, abs=1e-4)
    assert largest(coordinates, 1.0) < -0.9 and largest(coordinates, 2.0) < -3.9
    for c in (1.0, 2.0, 3.0):
        assert largest(part, c) == pytest.approx(0.11654, abs=1e-5)


def test_a_violation_of_the_gauge_shows_the_coordinates_for_c_2():
    """This pair is in the list for every c, but it is the violation of the gauge condition, and no real change"""
    p, pair = space.static_space(0.105, 0.55), -3.92212 + 0.04462j
    part, = (x for x in cs.sector(0, 0) if x["size"] > 3)
    coordinates, = cs.sector(0, 0, 1)
    for c in (0.0, 1.0, 3.0):
        assert np.abs(cs.modes(part, p, 0, -1, gauge=c) - pair).min() < 1e-4
        assert np.abs(cs.modes(coordinates, p, 0, -1, gauge=c) - pair).min() > 0.01
    assert np.abs(cs.modes(coordinates, p, 0, -1, gauge=2.0) - pair).min() < 1e-4
    assert np.abs(radial_modes(p, -1) - pair).min() > 0.01


def test_the_exact_space_of_two_spheres():
    """R x S^2 x S^3: one growing change with a known rate, and tensor shapes of S^3 with known frequencies"""
    b, L = 0.25, 0.5
    p, rate = space.product_space(b, L), max(np.roots([1, 1 / L ** 2 + 2 / b ** 2, -4 / (b * L) ** 2]).real)
    for k, m, mirror in ((0, 0, 1), (0, 0, -1), (1, 0, 1), (2, 1, -1), (4, 0, 1)):
        out = cs.growing(p, k, m, mirror, least=0.02)
        assert out["unmatched"] == 0 and len(out["shapes"]) == ((k, m, mirror) == (0, 0, 1))
        if out["shapes"]:
            assert out["shapes"][0][1] ** 2 == pytest.approx(rate, rel=1e-9)
    tensor, = cs.sector(5, 1)
    found = np.sort(cs.modes(tensor, p, 1, 1).real)[::-1][:3]                 # momentum 1 on S^2: degrees 1, 3, 5
    assert found == pytest.approx([-15 / b ** 2 - n * (n + 1) / L ** 2 for n in (1, 3, 5)], rel=1e-9)


def test_bams_rule_leaves_one_growing_change():
    """On a neck that I had seen before the protocol. Without the rule five more grow: one for k = 0, four for k = 1."""
    p = space.static_space(0.105, 0.55)
    for k, m, mirror, rates in ((0, 0, 1, [0.04275]), (1, 0, -1, []), (2, 0, 1, []), (0, 1, 1, []), (1, 1, 1, []),
                                (0, 0, -1, [0.34138]), (1, 0, 1, [0.09866])):
        out = cs.growing(p, k, m, mirror)
        assert out["unmatched"] == 0 and [q.real for _, q in out["shapes"]] == pytest.approx(rates, abs=2e-5)


def test_the_rule_excludes_the_same_changes_if_the_map_turns_the_circle_round():
    """None of the growing changes turns over if the circle and the second flux are both turned round. So a map that
    turns the circle round, and leaves the second flux as it is, gives them the same signs."""
    p = space.static_space(0.105, 0.55)
    turn = np.where(np.arange(6) == ns.CIRCLE, -1.0, 1.0)
    signs = np.concatenate([np.einsum("pab,a,b,pab->p", ns.TENSORS, turn, turn, ns.TENSORS), -turn, np.ones(4)])
    for k, mirror, rate in ((0, 1, 0.04275), (0, -1, 0.34138), (1, 1, 0.09866)):
        found = 0
        for part in cs.sector(k, k):
            values, _, equator = cs.modes(part, p, 0, mirror, vectors=True)
            for mode in equator[np.abs(np.sqrt(values.astype(complex)) - rate) < 2e-5]:
                change = np.abs(part["basis"] @ mode).reshape(46, k + 1)
                assert change.max() > 1e-4 and change[signs < 0].max() < 1e-6 * change.max()
                found += 1
        assert found == 1


def test_the_wound_field_can_turn_against_the_necks():
    """The action does not change if n is turned as a whole. This gives four real changes with q = 0, and BAM's rule
    allows them. They have k = 1 and are odd, and no other change with k = 1 is that slow."""
    p = space.static_space(0.105, 0.55)
    for mirror, slowest in ((-1, 0.0), (1, 0.09866 ** 2)):
        values = np.concatenate([cs.modes(part, p, 0, mirror, points=56) for part in cs.sector(1, 1)])
        assert values[np.abs(values) < 0.5] == pytest.approx([slowest], abs=1e-6)
        for c in (1.0, 2.0):                                 # so it is no false change
            assert all(np.abs(cs.modes(part, p, 0, mirror, gauge=c)).min() > 0.5 for part in cs.sector(1, 1, 1))


def test_the_growing_change_is_that_of_one_neck_in_flat_space():
    """For small necks two numbers of one neck give both slow rates, and how much of them is the circle"""
    one = space.two_numbers(0.7)
    rates, circles = space.slow_motion(one["Lambda"], one["firmness"])
    errors = []
    for b in (0.03, 0.06):
        slow = cs.what_moves(space.static_space(b, 0.7))
        assert len(slow) == 2
        errors.append([abs(x["rate2"] / b ** 2 / rate - 1) for x, rate in zip(slow, rates)]
                      + [abs(x["circle"] / circle - 1) for x, circle in zip(slow, circles)])
        errors[-1] = np.array(errors[-1]) / (b ** 2 * math.log(1 / b))
    assert np.max(errors) < 2.5 and errors[0] == pytest.approx(errors[1], rel=0.08)     # the error is ~ b^2 ln(1 / b)
