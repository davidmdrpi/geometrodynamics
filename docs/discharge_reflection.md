# Source discharge and receiver reflection on the finite strip

**B can meet the source target transiently. #393's original aperture excludes #391's elastic return.** With A disconnected and $g_B=96$, B has released 99.42% of its initial action at #391's emission event and its impulse is −0.024866 (target −0.025). With B removed and the *entire* incident action supplied to A, #393's original A puts only $1.11\times10^{-8}$ of it into backward modes by reunion. The second figure uses a different, deliberately prepared initial condition. Multiplying these results would not predict the coupled cycle.

**Source gate: transient pass at supplied coupling 96. Receiver gate: 13.88% reversed with supplied frequency matching and a soft band, below the 90% requirement.** At first 90% release the isolated source's original bandwidth excludes a 95%-of-full kick. For the receiver the elastic outgoing momentum lies outside the original aperture. These spectral restrictions precede any dynamical test. In the modified receiver the impulse +0.003755 is close to the reversed share times the ideal full impulse (0.13875 × 0.026377 ≈ 0.00366).

## B alone: the deadline and the denominator

Retain the #393 Hamiltonian, preparations and strip spectrum; set $g_A=0$. At the common 16,384-step resolution and the old reflection time, removing A changes B's released fraction from 0.200831 to 0.200861 and its impulse from −0.00501879 to −0.00501956. Thus A's response contributes negligibly to B's original early shortfall at $g_B=24$.

| $g_B$ | Released at emission, η=4.91581 | Released at reflection, η=4.92473 | B impulse at reflection | Released at reunion, η=5.23599 |
|---:|---:|---:|---:|---:|
| 12 | 3.14% | 4.74% | −0.001184 | 8.68% |
| 24 | 13.47% | 20.09% | −0.005020 | 27.42% |
| 48 | 57.45% | 55.38% | −0.013838 | 62.33% |
| 72 | 76.74% | 91.86% | −0.022971 | 83.49% |
| 96 | 99.42% | 87.23% | −0.021810 | 94.01% |

At exactly 90% depletion the isolated source can have at most $0.9(1048/1024)K=0.921094K$ in net field momentum, even if every occupied mode is positive. Thus the full-kick ±5% criterion at *first* 90% is kinematically unattainable for this source band. The meaningful measurements are the impulse per released share at that crossing, and whether both inequalities are satisfied simultaneously at **any later time** by the deadline. For $g_B=72,96$ the signed efficiency $-\Delta p_B/(0.9K)$ at first 90% is 1.00019 and 0.99999 respectively. Only 96 meets the simultaneous ≥90% release and ±5% full-kick gate in the scan. The first sampled hit is at 4.89409, before emission. By the nominal reflection time partial reabsorption has brought it back outside the gate. This is an ungated reversible discharge; sustained availability or delivery at A has to be measured separately. The stronger coupling is an input.

## A alone: measure the reversed field

Start at turnaround with B disconnected and empty, A empty and moving on its #391 branch. Prepare the axial $n=0$ field modes with positive $j$, Gaussian width eight about 1024, total action $I_0=K/1024$ and momentum $+K$. Set their phases so the free packet is centered on A's free position at the registered reflection time. Then let A move, load and reradiate through the same canonical interaction as in #393. This independently normalizes the input, avoids source-generated negative modes, and deliberately favors interception. It does not reconstruct B's multimode pulse or establish a sharp arrival time.

Record $R=\sum_{j<0,n}|f_{nj}|^2/I_0$, the magnitude of the negative-sector momentum, the impulse on A, and the action stored in A. The free-packet control gives identically zero reverse action and zero A impulse. Consequently the reported reverse population is A-generated. A finite-time sector occupation can include overlapping radiation near the port. A supplementary spatial check integrates the negative-sector envelope norm over the trailing arc from $q_A-\pi$ to $q_A-0.375$ at reunion (normal coordinate integrated out). The number measures the fraction of the original action in backward modes in that region.

| A and aperture | $R$ at nominal reflection | Peak $R$ by reunion | $R$ at reunion | A impulse at reunion |
|---|---:|---:|---:|---:|
| A off | 0 | 0 | 0 | 0 |
| #393 original | $2.61\times10^{-9}$ | $1.11\times10^{-8}$ | $1.11\times10^{-8}$ | +0.00000265 |
| Add soft band only | 0.00200% | 0.0123% | 0.0106% | +0.00000571 |
| Tune A only | 0.00111% | 0.00135% | 0.00112% | +0.004404 |
| Tune A and add soft band | 9.51% | 16.10% | 13.88% | +0.003755 |

Tuning A alone allows it to hold as much as 19.81% of the incident action while generating almost no backward wave. With both changes, 13.32% of the incident action is in backward modes on the trailing arc at reunion. A then holds only 0.155%. Its negative-sector momentum magnitude is 0.00018776; its positive recoil is well below the elastic target +0.02637664. Neither the stored population nor the recoil by itself is a reflection measurement.

## Why the two receiver changes matter

At the intended reflection let $H=\sqrt{a^2+p_A^2}$, $v_A=p_A/H$. On an axial incident ray the driving phase rate along A is $j_0(1-v_A)=108.405$. The initially empty #393 oscillator has conformal phase rate $\omega_A a^2/H=2043.91$. Matching the input here requires a different proper frequency, 306.73 instead of 5783.21. The diagnostic tunes to this value once; the oscillator and mouth then evolve freely.

For the finite-mass axial mirror of #391 the ideal returned momentum magnitude is $h=K(H-p_A)/(H+p_A+2K)=0.00137664$. With the prescribed incident action that corresponds to mean outgoing $j=-h/I_0=-56.39$. The original negative band is −1048 to −1000. Returning 90% of the action in that band would already carry at least $0.9(1000/1024)K=0.02197$ of momentum magnitude, incompatible with the target. The added reciprocal bands center on ±56 with the original Gaussian width. Their addition leaves all original port matrix elements unchanged. Almost all of the 13.88% backward population in the combined diagnostic is in the new negative $n=0$ band. The full reflection gate (≥90% reversed action, correct return momentum and A impulse at the same time) fails in all receiver runs. This points to the need for a receiver interaction that converts the incident frequency into the soft backward channel efficiently during one pass. The tuned frequency and added aperture are supplied controls.

## Numerical checks and replay

The primary source, stronger near-threshold sources, original receiver and combined receiver control were run at 16,384 and 32,768 steps. For $g_B=96$ the first joint source hit shifts by $8.0\times10^{-5}$ in conformal time; the released fraction at the emission deadline changes by less than $10^{-5}$. For the combined receiver the final reversed fraction changes from 0.138750 to 0.138754. All maximum sampled relative-action and absolute angular-momentum residuals are below $3.6\times10^{-12}$ and $3.2\times10^{-14}$ respectively. The receiver-only study varies A's coupling independently of B. No run establishes a reshot six-vertex history.

~~~sh
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.antipodal_network.discharge_reflection
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -p test_discharge_reflection.py
~~~

[Frozen criteria](discharge_reflection_protocol.md) · [All cases and deadlines](../experiments/closure_ledger/runs/20261203_discharge_reflection/result.json) · [Original A trace](../experiments/closure_ledger/runs/20261203_discharge_reflection/original.csv) · [Tuned two-band trace](../experiments/closure_ledger/runs/20261203_discharge_reflection/both.csv)
