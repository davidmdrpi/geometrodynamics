# Protocol: can charges that move by themselves work the flux detector?

23 December 2026, before any run at the registered mouth angles. [Module](../geometrodynamics/waves/charge_clock.py),
[probe](../experiments/closure_ledger/charge_clock_probe.py), [tests](../tests/test_charge_clock.py).

## Question

The [flux detector](flux_detector.md) moves a finite share of a wave's action into the throat's holonomy. It needs
charges that move on a prescribed schedule, and whatever moves them supplies or takes 1.7 to 28 times the detector's
energy gain. Can the charges move by their own equation of motion instead? Do they return in time for the next
contact, and does the energy balance close?

## Model

A rigid handle, everything S³-symmetric, Z(φ) = exp(gφ) and a neutral conformal scalar:

$$H=\sum_i\sqrt{m_i^2+P_i^2}+\frac12\oint\frac{(\Pi+\Phi)^2e^{-g\phi}}{\rho^3}\,ds+H_\phi+\frac12K\theta^2,\qquad
\partial_s\Phi=\text{charge}.$$

Two clouds of equal charge q run round the handle in opposite directions, almost at the speed of light. A charge
−2q at rest, spread evenly over the volume, makes the total zero. The clouds meet in the neck once per round trip.
Only then is there an odd flux in the neck, and that is the contact.

After the start nothing is prescribed: waves of both parities, Π, θ and every shell of charge follow from H. The
source that PR 424 added to balance the scalar equation is gone. With gφ as the variable, g drops out. All energies
and actions are given in units of 1/g².

Why the clouds could keep time: for light-like charges H = |P| + …, so their position is a clock that no field can
disturb, and their momentum takes up all the work. A round trip lasts 2L = π − (4/3)a³. Every odd wave refocuses
after π, multiplied by the same factor −i, which is the antipodal complex structure. The detector turns by −i too.
So one contact reads the packet's position, the next its momentum, and so on.

Still supplied: Z, the detector's restoring force, the charges and their start in step with the packet, the rigid handle.

## Fixed beforehand

q = b/4 per cloud, Gaussian width 0.25, γ = 100, 100 shells per cloud. The packet has the shape v that one passage
reads. The rest is calculated from the static handle, and nothing is searched:

- the angle κ per contact, and M* = π/2κ contacts for a full transfer;
- the detector's own frequency w. Flux Φ = ns in the neck softens the detector by 1 + (3/4 − π²/16)(n/b)², so w lies
  above 5/2 by what one passage costs;
- the starting energy per unit charge: twice what the worst-placed shell loses to the clouds' own field in M* contacts;
- the share by contact, if every passage were an exchange by κ, with the waves' phase errors and the detector's
  shift −w²J/16b² by its own flux.

| a | b | κ | M* | w | round trip − π | energy per charge | calculated share at M* |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0.12 | 0.01433 | 0.02005 | 78.3 | 2.5129 | −0.0021 | 23.2 | 0.983 |
| 0.10 | 0.00997 | 0.01426 | 110.2 | 2.5136 | −0.0012 | 25.7 | 0.989 |
| 0.08 | 0.00639 | 0.00930 | 168.9 | 2.5140 | −0.0005 | 28.9 | 0.994 |

I chose the design on practice handles with a = 0.14 to 0.25. At the three angles above these static numbers are
known, and one run of the detector alone at a = 0.10, without charges or a packet, that checked the shift formula. Shares are averages over the packet phases 0 and π/2. J is the packet's action.

## Gates

- **G1.** Odd and even frequencies below 12 agree with `handle_spectrum` on a bisected mesh to 10⁻⁷.
- **G2.** At a = 0.08, half the time step, twice the shells and a bisected mesh each change the share at M* by less
  than 0.005, for J = 0.03b³ and b³.
- **G3.** At a = 0.12, a uniform-grid leapfrog without modes agrees within 0.005 at every contact (light-like clouds, J = b³).
- **G4.** Without a packet, total energy is conserved to 10⁻⁴ of the clouds' energy.

If a gate fails, the verdict is unresolved.

## Predictions

| | Prediction at all three angles | At a = 0.25, 0.20, 0.16 |
|---|---|---|
| P1 | For J = 0.03b³ the detector holds at least 0.95 of the action after M* contacts, and within 0.02 of the calculated share | 0.924, 0.953, 0.968 |
| P2 | For J = b³ at M*: the odd waves lose what the detector gains (0.01). Total energy closes to 10⁻³ of the detector's gain. The clouds gain ω̄/w − 1 times as much as the detector, within 5% | off by 13%, 7%, 3% |
| P3 | For J/b³ = 0.03, 0.3, 1, 3, 10 the best share is within 0.02 of the calculated one | largest error 0.015, 0.013, 0.008 |
| P4 | With a quarter of that energy (half the calculated loss) the first shell falls below 0.71c within 15% of contact M*/2 | +4%, −1%, +7% |
| P5 | Slow heavy clouds (γ = 5, ten times the energy) never pass 0.1 | 0.35, 0.19, 0.09 |
| P6 | A packet a quarter of a return out of step never passes 0.01 | 0.0007, 0.0002, 0.0001 |
| P7 | For light-like clouds the share at M* is at least 0.95, and at 2M* at most 0.05 is left | 0.001, 0.008, 0.010 left |

ω̄ is the mean frequency of the packet, weighted by v². The predicted ratios are 1.27, 1.29 and 1.30.

P1 is the physics test: do self-moving charges stay in step for 78 to 169 returns? P2 answers the energy question.
P3 tests a limit on the packet's size. P4 to P6 are controls that should fail for the calculated reason. P7 registers
a limit: nothing in this model keeps the action in the detector.

| P1 | P2 | Reading |
|---|---|---|
| Passes | Passes | A closed classical system makes the transfer, and the charges take the energy difference. |
| Fails | Passes | The books balance, but the clouds or the detector lose step. |
| Passes | Fails | The transfer works with an error in the energy accounting. The result cannot be used. |
| Fails | Fails | The design does not survive small necks. |

## What a success would not show

- It is a coherent, reversible transfer in classical field theory. It has no discrete events, probabilities or ħ.
- The clouds carry thousands of times the energy that they transfer. Whether a neck of radius b could hold them
  without collapsing is a separate question. I will estimate it, but gravity is not in the model.
- Launching the clouds in step with the packet is an input.
