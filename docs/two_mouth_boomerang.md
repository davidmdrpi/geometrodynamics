# A closed two-mouth recoil cycle across turnaround

A two-mouth history with nonzero kicks, reflections, catches and reunion exists in this effective optical model. Its primary run starts at a single event at $\eta=\pi/3$ and reunites at the exterior antipode at $5\pi/3$. Both contracting kicks and their event times are obtained by forward flight and local collision kinematics. The source channel, shortcut optics, internal transition and expanding launch state have been specified. This is a sufficient construction for a selected history. It leaves open the selection of that state by a single geometric field action.

The bare-exterior time bound below and the existence of admissible expanding shoots in three geometries are the substantive results. Once the shoot reaches a J-symmetric midpoint, the conjugate port rules, time-reversible collisions and reciprocal resonance make the J image a solution on contraction. Uniqueness on the specified event branch then fixes the contracting history. The numerical coincidences check this covariance.

The primary cycle uses mouth rest masses 1, 0.859171 (A just after the split, B after the final catch) and 0.858808 (the lower level). The largest optical impulse, 0.026377, is 1.65% of the split momentum 1.602308. Separation and reunion are predominantly ballistic.

![Signed exterior worldlines and packet momentum](../experiments/closure_ledger/runs/20261202_two_mouth_boomerang/cycle.svg)

The upper panel unwraps one exterior great circle. Its final coordinates $+\pi$ and $-\pi$ are the same point. The lower panel gives the signed momentum on the active optical channel. There are two conjugate packet excursions on the cover, separated by an interval without a traveling packet. Absorption at A on expansion and later emission at B on contraction are distinct local events.

## Why the bare exterior fails for this cycle

In $ds^2=a(\eta)^2(-d\eta^2+d\Omega_3^2)$ a freely propagating ray from a common split event has spatial geodesic distance $\Delta\eta$ from the event for $0<\Delta\eta\leq\pi$. Every massive descendant has strictly smaller distance at that time because the length of its spatial path is less than $\Delta\eta$. Consequently no such descendant can reflect that ray until **more than $\pi$** of conformal time has elapsed. Apply the same argument backward from a common reunion and catch. The last reflection of the returning free leg has to occur **more than $\pi$ before reunion**. If the first and last reflections are ordered (including a single shared reflection), the cycle requires more than $2\pi$. The regular closed dust cover has $0<\eta<2\pi$.

This bound assumes free exterior null first and last legs, timelike descendants, and common split and catch/reunion events. It covers an intervening storage interval when the two reflected excursions are ordered. A field prepared earlier, an extra scatterer away from the mouths, a different conformal duration, or separate split/catch locations changes the time budget.

## What is supplied to the short-path model?

The exterior clock and involution are $a=1-\cos\eta$ and $J:(\eta,\chi,A)\mapsto(2\pi-\eta,\chi+\pi,B)$. The mouths use the exact massive point-particle action on its great circle. Between contact events $p$ is constant, $H=\sqrt{p^2+a^2m^2}$ is conformal energy and $\dot\chi=p/H$. Each optical arm is an auxiliary unit circle with free null propagation $\dot y=\pm1$. On the first circle the port maps are $y_A=\chi_A$, $y_B=\chi_B+d$ modulo $2\pi$; on the conjugate circle exchange A and B. A common rotation shifts both ports together, with unit derivative. This fixes the conversion between signed ray momentum and the mouths' angular momenta. The offsets specify a reciprocal shortcut. No Einstein equation for the arms was solved.

Use the oriented branch with the following allowed vertices. A parent initially at rest splits into two counter-moving mouths; A emits on expansion, B reflects elastically, and A captures. The inverse port channel allows B to emit on contraction, A to reflect and B to capture. A fixed-mass parent can form at reunion if both mouths and the caught packet close the local four-momentum budget. The split, fusion and internal transitions are ideal interaction rules with unit efficiency when used. There is no derived cross section, quantized mass spectrum, or proof that an unprepared pair chooses this branch.

Four-momentum is conserved locally, including the internal mass in emission and capture. In a common conformal frame, physical energy and axial momentum are $H/a$ and $p/a$. For an incoming $+k$ and a reflector $(H,p)$, the outgoing ray carries $-h$ with
$$h=k\frac{H-p}{H+p+2k},\qquad p_{\rm mirror}'=p+k+h.$$
For a unit-mass B with momentum $p_B$, emission into a lower mass $m_g$ allows a positive outgoing momentum
$$k_{\rm allowed}(\eta)=\tfrac12(1-m_g^2)[H_B(\eta)+p_B].$$
A permitted contraction-side release occurs when this equals the fixed comoving mode $K$. It decreases monotonically on the contracting leg for a free unit-mass mouth. Its unique crossing in this example gives the emission time. $K$ and the oriented internal transition are inputs. No copy of the early kick, expanding catch time or partner trajectory enters that calculation.

## Closure conditions and events

On expansion, solve for the precursor momentum magnitude $P$, the emitted $k$ and the lower mass $m_g$. Require the reflected magnitude to equal $K$, the caught A mass to equal B's unit mass, and the two ballistic worldlines to be antipodal at turnaround. Total axial momentum zero then makes their turnaround momenta opposite; the arms are empty then. These conditions make the free midpoint state compatible with $J$. This is shooting for the expanding state. In particular, most of the separation velocity comes from the parent split: the first optical kick alone could not launch this orbit from comoving test mouths.

For $d=0.60$, $K=0.025$ the solution gives $P=1.60230809$, $k=0.00137664337$ and $m_g=0.85880847$. The conformal impulses measured by differences across each vertex are:

| Event | $\eta$ | $\Delta p_A$ | $\Delta p_B$ |
|---|---:|---:|---:|
| A emits at split | 1.047198 | −0.00137664 | 0 |
| B reflects | 1.358453 | 0 | +0.02637664 |
| A catches | 1.367375 | −0.02500000 | 0 |
| B emits at resonance | 4.915811 | 0 | −0.02500000 |
| A reflects | 4.924733 | +0.02637664 | 0 |
| B catches at reunion | 5.235988 | 0 | −0.00137664 |

For $J$-paired mouths the velocities have opposite signs at reflected times, while the signed impulses have the **same** sign across exchanged vertices. All three nonzero impulse pairs meet that requirement to $2.3\times10^{-16}$; the impulse gain is +1. Comparing impulses matters because the much larger ballistic velocities agree closely even in some failed controls. Free flight treats the redshift via $a(\eta)$, without imposing a conserved total physical energy across epochs.

The independently located catch and reunion agree within $3.6\times10^{-12}$ of conformal time. Mutual separation at catch is below $7.0\times10^{-12}$ rad. The initial parent has mass 6.67480871 in unit-reflector masses. At reunion the post-catch pair passes the mass-shell check and is replaced by a rest parent of that mass. The event code distinguishes numerical coincidence tolerance from an unfinished packet at reunion. Peak sampled/vertex-side mouth speed is below 0.966 in the primary case.

| Geometry or control | Outcome |
|---|---|
| $(d,K)=(0.45,0.0125)$ or $(0.75,0.05)$ | Six vertices and on-shell reunion in both, after independently solving their expanding data. |
| Contracting $K$ increased by 2% | The mirror is already behind the releasing port on the selected arc. The ray cannot reach its next forward image in time. It still carries +0.0255 at reunion. |
| Contracting arm offset increased by 0.05 | The ray cannot reach the receding reflector before reunion and still carries +0.025. |
| Contracting emission disabled | Mouths still meet, but miss the antipode by 0.00281 rad. The inverse optical sequence and parent cycle do not close. |

The registered positive cases pass the $10^{-8}$ coincidence and ledger gates. An independent ODE integration checks the primary free trajectories, and an independent center-of-momentum calculation checks both reflections. All event records, mass levels, unresolved controls and alternate-launch-guess differences are archived. In the closest-to-threshold optical ordering, the contracting target is only 0.0009534 rad ahead at emission. The misses under detuning are a sensitivity of this witness; no general stability basin was measured.

## Bearing on the field-selection question

The experiment replaces #390's one-sided prescribed drive with a reciprocal **source and absorber** channel. The contracting force comes from the state-dependent resonance, a real traveling pulse in the effective arm, and the opposite mouth's scattering. With the prepared turnaround state, this supplies the required distributional force relation $\dot p_A(\eta)=\dot p_B(2\pi-\eta)$. The effective theory still assumes the reciprocal coupling, the rest levels, the active branch and the comoving resonance. In particular there is a stored internal excitation and a second release; no single exterior photon survives the interval between catches and emissions. A geometric derivation would have to supply those ingredients and the initial-state selection independently.

## Replay

~~~sh
python -m experiments.closure_ledger.antipodal_network.two_mouth_boomerang
python -m unittest discover -s tests -p test_two_mouth_boomerang.py
MPLBACKEND=Agg python -m experiments.closure_ledger.antipodal_network.plot_two_mouth_boomerang
~~~

[Frozen protocol](two_mouth_boomerang_protocol.md) · [All six runs](../experiments/closure_ledger/runs/20261202_two_mouth_boomerang/result.json) · [Primary vertices](../experiments/closure_ledger/runs/20261202_two_mouth_boomerang/vertices.csv) · [Exterior trajectory](../experiments/closure_ledger/runs/20261202_two_mouth_boomerang/trajectory.csv)
