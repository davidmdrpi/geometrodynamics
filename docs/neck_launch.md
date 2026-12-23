# The wave returning to the neck can supply the detector's second quadrature

22 December 2026. [Protocol](neck_launch_prereg.md) ·
[module](../geometrodynamics/waves/neck_launch.py) ·
[tests](../tests/test_neck_launch.py) ·
[previous step](neck_detector.md)

**Result.** A detector that stays in the neck of BAM's handle can read both quadratures of the bulk
field. It touches the field, waits half a period, and touches the wave that the closed universe has
sent back. Its coupling is not chosen by hand. It is the change of the field's action when the throat
radius breathes while a flux threads the neck. The response follows the one-particle weight
|⟨v, f⟩|² with a worst-case error of 0.042 to 0.066, where the largest possible response is 0.5.

This replaces one supplied ingredient of the [antipodal detector](antipodal_detector.md): nothing
has to be carried from x to −x. Others remain, and one of them is essential. **Without a
counterterm that keeps the detector's frequency fixed while it is coupled, the flux case fails**
(error 0.56).

**What the derivation contributes is oddness.** A hand-picked odd packet does equally well. The
earlier packets failed mainly because they were even.

Three of the four registered predictions passed. L3 failed.

## Why the detector can stay in the neck

The antipodal map takes the neck to itself, s to −s. If the coupling h is even or odd, reading the
neck after half a period is reading the antipode, up to the sign P of h. The detector itself must
then obey exp(−iπ w_d) = iP, so w_d is 3/2 for even and 5/2 for odd couplings, modulo 2.

## The derived coupling

Let the throat radius change, b → b + q, at fixed mouth radius. In a background φ₀ the conformal
scalar action changes by q⟨h, φ⟩ with h = −(∂K/∂b) φ₀. In the neck, with S its half-length and
r² = s² + b²,

$$\langle h,\phi\rangle=-\int_{-S}^{S} r^3\Big[\frac{3b}{r^2}\Big(1-\frac{s^2}{S^2}\Big)+\frac{b}{S^2}\Big]\phi_0'\,\phi'\,ds+\frac{9}{8}\frac{b\sin a}{S}\sum_{\pm}\phi_0\phi\big|_{\pm S}.$$

The last term comes from the curvature at the two joins, which bend when b changes alone. For a flux
background φ₀′ = 1/r³ the coupling is odd. For a uniform background only the joins act, and the
coupling is even.

## Registered test

Predictions and thresholds were committed in `756ed23`, before any run. Three contacts at 0, π and 2π,
each with a Gaussian time profile of width τ. E is the worst response error and B the worst mismatch
of detector gain and field loss, over all unit-norm field states.

| Prediction | Threshold | Outcome |
|---|---|---|
| L1. Flux coupling works, τ = 2b | E < 0.15, B < 0.05 | **passed**: E = 0.042, 0.051, 0.066; B = 0.041, 0.035, 0.029 at a = 0.06, 0.08, 0.1 |
| L2. Flux beats uniform | smaller E at all a | **passed**: uniform has E = 0.119, 0.110, 0.108 |
| L3. Longer contacts do better, a = 0.06 | E falls along τ = b, 2b, 4b | **failed**: 0.084, 0.042, 0.062 |
| L4. Controls fail, a = 0.1 | instantaneous Gaussian E > 0.3; wrong frequency B > 0.5 | **passed**: 0.50 and 1.45 |

Gates: coupling against a numerical derivative of the action, 1e-8; mesh, cutoff and time step,
0.4%; symplectic, 9e-14.

The protocol says that if L1 and L4 pass, the returning wave supplies the second quadrature for this
coupling. Both passed.

**Why L3 failed** *(corrected after merging; exploratory).* The counterterm was set for a very slow
contact. A pulse of finite length needs a different one. To second order in the coupling, a Gaussian
pulse of width τ needs the counterterm multiplied by

$$M=\frac{\sum_j (h_j^2/\omega_j)\,D(\omega_j\tau)}{\sum_j (h_j^2/\omega_j)\,/(2\omega_j\tau)},$$

where D is the Dawson function. M tends to 1 for long contacts, and nothing in it is fitted. At
a = 0.06, with 80 time steps per pulse width:

| τ | M | E at M = 1 | E at calculated M |
|---:|---:|---:|---:|
| b | 0.955 | 0.084 | 0.084 |
| 2b | 1.071 | 0.043 | 0.044 |
| 4b | 1.051 | 0.067 | 0.039 |

With the calculated value E falls along b, 2b, 4b, though only slightly in the last step. L3 still
failed as registered. The registered run used 20 steps, too few at 4b: its 0.062 becomes 0.067 at
80 and at 160 steps. The gate had checked the time step only at 2b.

The first version of this page blamed the whole error at 4b on the detector turning while it is
coupled. That was wrong. With frequencies moved by hand to obey the rule exactly, the error at 4b is
0.066 at M = 1 and 0.038 at the calculated M, so the counterterm causes about 40% of it. The formula
is not reliable at τ = b, where the M that minimises frequency mixing is about 1.17. Repeating the
last column needs the counterterm multiplier in davidmdrpi/geometrodynamics#419.

The action balance improves steadily even at M = 1: 0.112, 0.041, 0.012.

## Checks added after the run

*Exploratory, a = 0.1, τ = 2b unless stated.*

**The Gaussian control in L4 was not a fair comparison,** because it was instantaneous and the flux
contact was not. At equal duration:

| Coupling | E | B |
|---|---:|---:|
| flux (derived, odd) | 0.066 | 0.029 |
| s·exp(−(s/b)²) (chosen, odd) | 0.064 | 0.029 |
| uniform (derived, even) | 0.108 | 0.064 |
| exp(−(s/b)²) (chosen, even) | 0.283 | 0.365 |

The even Gaussian still fails, so duration alone does not explain the result. The odd one works as
well as the flux coupling. Odd fields vanish at the neck centre and keep the half-period rule to
higher frequency.

**The returning wave is needed, on time.** The neck radius is b = 0.01 here.

| Time between contacts | E | B |
|---:|---:|---:|
| π/2, neck nearly empty | 0.64 | 0.64 |
| 3.10 | 0.47 | 1.24 |
| π − b | 0.21 | 0.41 |
| **π** | **0.066** | **0.029** |
| π + b | 0.14 | 0.29 |
| 3.18 | 0.48 | 1.08 |

**The detector frequency must be right, but not finely tuned.** Between 2.4 and 2.6, E is about
0.10 or less. At 2.3 it is 0.15. The value 1/2, equivalent to 5/2 modulo 2, gives 0.035.

**The counterterm matters.** While the coupling is on, fast field modes follow the detector and soften
it. The counterterm cancels the static softening. It is the usual prescription for an oscillator
coupled to a field, but here it is supplied and must be switched with the coupling. Without it
E is 0.56.

## What is derived and what is supplied

| Ingredient | Status |
|---|---|
| Second quadrature | From the returning wave |
| No transport from x to −x | From the symmetry of the neck |
| Launch profile | From the action, given the flux |
| Flux through the neck | Supplied. BAM's trapped flux is electric; this is a scalar stand-in |
| Detector frequency 5/2 (modulo 2) | Supplied |
| Times, strengths and duration of the contacts | Supplied. The contact must arrive on time to a fraction of b |
| Counterterm | Supplied |
| Conformal coupling, the handle, zonal sector k = 0 | Assumed, as before |
| Discrete events, probabilities, ħ | **Not addressed.** The system is linear |

The contacts are switched, so the detector is still driven. Its state v lives in the neck and
has frequencies up to about 1/τ. It is not a detector of particles at a point in ordinary space.

## Next test

The [breathing action probe](neck_restoring.md) now computes the scalar
contribution and measures the radius weight of the low modes. With a [gauge holonomy](holonomy_detector.md) as the detector,
gauge invariance fixes the counterterm, at a value that finite pulses do not quite want.

The breathing radius is a dynamical variable in its own right. Its action fixes its frequency, its
coupling strength and the q² term that the counterterm stands for. The next question is whether that
action gives them the values used here. If the frequency comes out near 1/b, far from 5/2, the
mechanism needs a separate reason for a slow throat mode.

## Reproduce

```bash
python -m experiments.closure_ledger.neck_launch_probe
```

```bash
python -m pytest -q tests/test_neck_launch.py
```
