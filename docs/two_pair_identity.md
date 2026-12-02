# Two conjugate mouth pairs through expansion and contraction

Four freely falling test mouths preserve a prescribed spacetime pairing across maximum expansion. A flash from one mouth can nevertheless refocus on the negative mouth of the other pair. The model tracks both questions event by event. The nine registered checks pass.

![Worldlines and antipodal flashes across turnaround](../experiments/closure_ledger/runs/20261202_two_pair_identity/two_pairs.svg)

The figure shows the deliberately crossed configuration. Blue-green and rust denote pairs A and B. Solid and dashed curves are their positive and negative lifts. Dotted lines are null rays from the two marked emissions. The vertical coordinate is angular distance from their common emission location. Intersections in the middle of this one-dimensional projection can occur at different points of S³. The marked endpoints are verified using all four embedding coordinates.

## What counts as the same mouth?

On the cover use the closed FRW metric and comoving clock

$$
ds^2=a^2(-d\eta^2+d\Omega_3^2),\qquad a=1-\cos\eta,\qquad t=\eta-\sin\eta .
$$

The universe turns around at $\eta=\pi$. The run starts at $\pi/6$ and ends at $11\pi/6$, avoiding the singular endpoints of this dust background. We choose the involution $J(\eta,X,q)=(2\pi-\eta,-X,-q)$. Reflection preserves the scale factor. Antipodal inversion preserves the round metric. Thus J is an isometry, and applying it twice returns the original event and orientation tag. On the cover A+, A−, B+, B− have separate trajectories. The quotient interprets the two lifts of each pair as a single history. J acts freely since no point of the unit sphere satisfies X = −X. The quotient is smooth and reverses time orientation around the identified loop. Charge conjugation and the choice of J are inputs.

For conserved momentum per unit rest mass $P$, the comoving observer measures speed $v=P/\sqrt{a^2+P^2}$. On the unit three-sphere in four embedding coordinates the evolution is

$$
X'=vT,\qquad T'=-vX,\qquad \tau'=a^2/\sqrt{a^2+P^2}.
$$

Here $T$ is a unit great-circle tangent and prime denotes conformal time. These equations follow from $P=a v/\sqrt{1-v^2}$ and unit-speed spatial great-circle motion. At turnaround prescribe opposite positions and equal future-oriented embedding tangents for the two members of each pair. Both signs in $X_-(\eta)=-X_+(2\pi-\eta)$ cancel upon differentiation. Using scalar quadrature of $v$ gives initial data on the expanding slice. All four initial-value problems then evolve forward independently through turnaround. The geodesic equations and uniqueness explain why the prescribed pairing persists. A force law that creates this pairing remains an open physical question.

At each slice the tracker receives the four positions and orientation signs. It minimizes the sum of chord distances between the reflected antipodes of the two positive mouths and the two negative mouths, testing both assignments. Pair names are used only to score its result. The two generic positive trajectories lie on distinct great circles. A rotated and reordered copy checks coordinate and input-order dependence.

| Test | Result over 241 slices |
|---|---:|
| Generic, correct reflected-time pairing | 241/241 |
| Smallest cost gap to the alternate generic assignment | 1.75941 (unit-sphere chords) |
| Largest generic error at the reflected time | 2.00 × 10⁻¹¹ rad |
| Largest generic error if compared at the same time | 2.94510 rad |
| Largest reflected-time error after reversing only B−'s tangent | 2.94510 rad |

The last two rows coincide by construction. For the reversed B− tangent, the reflected-time distance equals the same-time distance of the correctly paired B trajectory. In the broken control the nearest assignment still returns the original names on all slices. Its absolute residual rejects that pairing. A tracker reporting only the nearest name would have missed this failure.

## Which mouth lies at the first null focus?

A spherical null front from $(\eta_e,X_e)$ first refocuses at $(\eta_e+\pi,-X_e)$. Three independently integrated great-circle directions per event check the target. The partner image is at $(2\pi-\eta_e,-X_e)$. These are the same event only when $\eta_e=\pi/2$. Earlier emissions have more than π of conformal time to their J image, so those two events are timelike related on the cover. Later expanding-phase emissions have less than π and the events are spacelike separated. A comoving partner occupies the spatial focus for every emission tested, even when those event times differ.

For generic moving data, each of the two positive mouths illuminates its own negative mouth at first focus for one of the four registered emissions, $\eta_e=\pi/2$. At the other three, both negative mouths miss the 0.02-rad aperture. In the crossed control we chose B+'s trajectory to pass through A+'s earlier emission location. The resulting two encounters are conjugate null paths. Applying J to one path and reversing its time order gives the other.

| Emission | First focus | Mouth at focus | Distance to emitter's own negative mouth | Comoving frequency ratio |
|---|---|---|---:|---:|
| A+ at π/3 | 4π/3 | B− | 0.41336 rad | 1/3 |
| B+ at 2π/3 | 5π/3 | A− | 0.61740 rad | 3 |

Both crossed arrivals lie within $4\times10^{-12}$ rad of the indicated mouth. The two ratios follow from $\omega_r/\omega_e=a_e/a_r$ for comoving measurements. They are reciprocal because J reverses the scale-factor history. The conformal scalar field test in [#383](https://github.com/davidmdrpi/geometrodynamics/pull/383) measures the corresponding comoving energy ratios. A particular moving mouth's frequency also depends on the ray direction through Doppler factors. The crossed geometry was chosen as a positive control. These worldlines and null rays establish incidence only. They supply no absorption probability, mouth recoil, energy exchange or traversable-throat solution.

## Reproduce

The JSON and two CSV files reproduce byte-for-byte in the reviewed replay. The archived SVG was rendered with Matplotlib 3.10.8 and its paths vary with the rendering version.

[Pre-run protocol](two_pair_identity_protocol.md) · [Inputs and diagnostics](../experiments/closure_ledger/runs/20261202_two_pair_identity/summary.json) · [Every flash and both candidate distances](../experiments/closure_ledger/runs/20261202_two_pair_identity/flashes.csv) · [Worldline samples](../experiments/closure_ledger/runs/20261202_two_pair_identity/worldlines.csv)

~~~sh
python -m experiments.closure_ledger.antipodal_network.two_pair_identity
MPLBACKEND=Agg python -m experiments.closure_ledger.antipodal_network.plot_two_pair_identity
python -m unittest discover -s tests -p 'test_two_pair_identity.py'
~~~
