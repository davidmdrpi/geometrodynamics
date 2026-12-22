# Protocol: does an antipodal detector absorb with the one-particle norm on the finite handle?

Registered 22 December 2026, before any detector calculation on the handle.

## What is already derived, and is not a prediction

On static R x S^4 the free conformal scalar has the complex structure `J = P U(pi)`
([result](antipodal_complex_structure.md)). A detector is a single oscillator of
frequency w_d coupled to the smeared field `Q = int h phi`. It is kicked by
`g Q q` at x and again by `g Q q` at the antipode half a period later. The second
kick acts on `J phi`, so a pair of kicks sees both quadratures of the field at x.

Let `v` be the one-particle vector with components `h_j / sqrt(w_j)`. For m pairs with total
angle `Theta = m g |v| / sqrt(w_d)` held fixed, and w_d = 3/2 so that the detector itself
obeys `A = i`, the action it absorbs from a state f tends to

    sin^2(Theta) |<v, f>|^2 / <v, v>.

This follows from the first-order generator commuting with J. It was checked on round S^4
before this protocol was written: at Theta = pi/4 the worst-case error over all unit-norm
states is 0.0015 at m = 8 and falls as 1/m^2. Two controls fail there by order one: no
antipode, and w_d = 1/2.

## Question

On the finite handle A is only approximately J. Phase errors add up over the m pairs,
while the kick error falls with m. How small can the error be made?

## Model

- The handle, field, modes and units of
  [the first protocol](antipodal_complex_structure_prereg.md), sector k = 0.
- Detector profile: `h(chi) = exp(-((chi - 1)/s)^2)` on the S^4 exterior and zero in the neck,
  with s = 0.35 unless stated. Modes up to frequency 40.
- One-particle vectors use the handle's true positive-frequency modes. Q is the quadratic form
  on field states that gives the detector's action after m pairs.
- `E(m, a)` is the largest absolute eigenvalue of
  `Q - sin^2(Theta) v v^T / |v|^2`, with Theta = pi/4 and unit-norm states.
- `E*(a)` is the minimum of E over m = 1, 2, ..., 400.

## Registered predictions

The exponents in D1 and D2 come from balancing two errors, and were checked only on round S^4
with artificial phase errors added by hand.

- **D1.** `E*` scales as `a^(8/3)`. Fixed-mode phase errors go as a^4 and add up as m a^4;
  the kick error goes as 1/m^2. Pass: the fitted exponent over a = 0.04, 0.06, 0.09, 0.135 is
  between 2.4 and 2.95.
- **D2.** The best m scales as `a^(-4/3)`. Pass: fitted exponent between -1.6 and -1.05.
- **D3.** Smaller detectors do worse, because they couple to higher frequencies. Pass: at
  a = 0.135, `E*` increases strictly along s = 0.35, 0.25, 0.18, 0.13.
- **D4.** The antipode is still needed. Pass: at a = 0.09 the same detector kicked twice at x has
  E > 0.3 for every m from 1 to 400.

## Numerical gates

- G1: with the neck replaced by the missing cap, E(8) and the couplings h_j match the
  round S^4 harmonic calculation to 1e-6.
- G2: E* at a = 0.04, 0.135 changes by less than 1% when the mesh is bisected, and by less than 1%
  when the frequency cutoff goes from 40 to 60.
- G3: the evolution is symplectic to 1e-8.

If a gate fails, the predictions are reported as unresolved. All outcomes are reported,
including failures. No threshold is changed after the run.

## What a pass would not show

A pass means that a classical linear detector takes up action in proportion to a squared
one-particle amplitude. It is a continuous transfer. It does not give discrete clicks,
probabilities, a value of hbar, or one outcome per run.
