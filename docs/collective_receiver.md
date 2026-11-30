# What does an antipodal return deliver to a passive receiver?

**Ledger verdict: CONFIRMED for the registered rotating-frame linear checks.** The barrier experiment uses an ideal sequential handoff.

In this model a matched receiver takes the full redshifted energy of the incident mode, shared equally among its mouths. The antipodal pullback changes which pulse area achieves matching. Complete capture also occurs with an identity pullback at a different area. The incident action remains continuous throughout the experiment.

[Pre-run protocol](collective_receiver_protocol.md) · [Solver](../experiments/closure_ledger/antipodal_network/collective_receiver.py) · [Linear results, 864 cases](../experiments/closure_ledger/runs/20261130_collective_receiver/linear.csv) · [Barrier results, 36 cases](../experiments/closure_ledger/runs/20261130_collective_receiver/barriers.csv)

## What the two-time boundary fixes

On a prescribed closed FRW background take one conformally coupled scalar harmonic of degree 7 on the unit spatial three-sphere. Its rescaled coordinate satisfies $q''+k^2q=0$ in conformal time, with $k=8$. The scale factor grows from 1 to $1+z$, stays constant throughout the receiver contact, and returns to 1 at the seam at conformal time π. Both ends therefore have the same local frequency. The code measures the receiver frequency from the carrier phase over an independently integrated comoving proper-time interval. The receiver frequencies are tuned to local resonance in each run. Here $z$ labels the scale-factor ratio across the first leg.

The free return has phase $e^{-ik\pi}$. Pulling a degree-seven harmonic back through the spatial antipode supplies another factor of −1. The combined return factor $h$ is −1 for the antipodal case and +1 for the identity control. The same source drives both. On the temporal cut the unknown incident circulating amplitude $x$ obeys

$$
x=t s+\rho h c x,\qquad o=-\rho s+t h c x,
\qquad t=\sqrt{1-\rho^2},\quad \rho=1/2 .
$$

Here $s$ is the source with $|s|^2=J$, $o$ is the free escape port, and $c$ is the field amplitude remaining after unit input traverses the contact. The numerical calculation solves this complex boundary equation using the integrated return phase and contact response. Since $|\rho c|<1$, the history is unique. There is no prescribed final receiver amplitude or independently powered advanced input. This is a temporal identification of a single classical mode. It supplies neither a spatially localized pulse nor a dynamical throat geometry.

## Receiver work

In the rotating frame the contact is a Hermitian coupling of the field to each of N identical oscillators. During a pulse of unit rescaled duration the per-mouth strength is $2g_i\sin^2(\pi s')$. Neighbors have a conservative ring coupling proportional to the periodic discrete Laplacian. Equal illumination excites the uniform mode, on which that Laplacian vanishes. The solver evolves all N mouths, integrates the rate of change of the receiver Hamiltonian during the pulse, and compares it with the final stored energy including the ring term. The pulse turns off before readout. The initial receiver is empty. Switching does zero net work in this symmetric resonant solution, where the interaction expectation vanishes. Individual coupling strengths and the seam reflectivity are effective inputs.

The number-conserving rotating-frame Hamiltonian is an input. At $k=8$ the original contact takes only two carrier cycles. For area $2\pi/3$ its peak collective coupling reaches one third of the carrier frequency. Keeping the counter-rotating position–position terms allows phase-dependent action changes and work by the switching agent. Exact capture and source-to-receiver action equality in this report apply to the specified rotating-frame model. The full-coupling comparison in the follow-up varies the contact duration at fixed area.

Let θ be the area seen by the uniform mode. An independent rotating-mode solution gives $c=\cos\theta$ and the captured fraction

$$
\frac{W_{\rm tot}}{J\omega_{\rm obs}}=
\frac{(1-\rho^2)\sin^2\theta}{|1-\rho h\cos\theta|^2}.
$$

With the seam removed, a single pass gives $\sin^2\theta$. Below are the captured fractions at fixed collective coupling. All four mouth counts, four redshifts and three input actions agree at the precision shown.

| Collective pulse area | Open single pass | Identity return | Antipodal return |
|---|---:|---:|---:|
| π/3 | 0.75 | 1.00 | 0.36 |
| π/2 | 1.00 | 0.75 | 0.75 |
| 2π/3 | 0.75 | 0.36 | 1.00 |

Matching requires $h\cos\theta=\rho$ for these real return phases. The identity control shows what the antipodal sign contributes. Varying N with $g_i\propto1/\sqrt N$ holds θ fixed by construction. At fixed individual coupling, $\theta=\sqrt{N}\,g_i$. For $g_i=\pi/2$, open capture falls from 1 at N=1 to numerical zero at N=4. Thus N-invariance requires a coupling law or a matched apparatus.

At $z=3$, $J=1$, N=4 and $\theta=2\pi/3$, the emitter supplies 8 energy units and the receiver gains 2, or 0.5 per mouth. The computed escape action is below $10^{-24}$. Integrating $-k(a'/a^2)|x_{\rm leg}|^2$ along both free legs gives −6 for the background contribution to the field energy. The post-contact leg uses the remaining field action. In general $W_{\rm tot}+k|o|^2=kJ+W_{\rm background}$. The source and escape are measured at the seam. This integral accounts for the field on a prescribed evolving background, which has no evolved gravitational energy variable.

All 864 linear cases passed the registered $10^{-8}$ tolerance. The largest absolute discrepancy in capture fraction was $3.06\times10^{-13}$, the largest normalized disagreement between integrated and stored receiver work was $3.67\times10^{-13}$, and the largest source-normalized energy residual was $2.84\times10^{-13}$. Large and small input actions follow the same linear scaling. Conservation of action is built into this class of oscillator couplings.

## What a click selects

After the linear checks passed, an ideal handoff assigned the captured energy to the [#367 compact barrier](antipodal_two_time.md), either at one collective pointer or split equally over N independent pointers. Each barrier has a fixed proper energy of 2. The readout is eventual crossing of the barrier. An outgoing transmitted pointer retains its incident energy. In a reflected case the energy stays with the reflected pointer. Equal energy is a separatrix. These classical pointers have no additional energy supply or dissipative reset.

At $z=3$ the collective pointer has a separatrix at $J=1$. It clicks once at both $J=2$ and $J=4$, transmitting actions 2 and 4 respectively. At $z=0$, four independent pointers give four clicks at $J=2$ with the same assembly. The threshold for the collective pointer is $J_b=2/\omega_{\rm obs}$, so it changes with redshift. This sequential barrier distinguishes crossing from reflection. It supplies neither a universal action unit nor single-record exclusivity for independent pointers. Reciprocal backreaction of the pointer on the two-time solution remains open.

## Replay

Run from the repository root with NumPy and SciPy.

```sh
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.antipodal_network.collective_receiver
python -m unittest discover -s tests -p 'test_collective_receiver.py'
```
