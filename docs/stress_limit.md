# Why the throat loses tension at strong drive

**The original material law has a genuine short-wave instability beyond $|X|=2$. The pulse calculations do not establish that the continuum reaches it.** The free and fixed waist conditions select different signs of the limiting stress on the higher angular grids. Analytically the square-root characteristics stay hyperbolic for spacelike gradients and impose a timelike speed bound. The numerical comparisons cover only short common intervals. Its apparent early failures move or disappear under timestep refinement. Neither result establishes pinch-off.

[Protocol committed before the runs](https://github.com/davidmdrpi/geometrodynamics/commit/39d7c3a9ad9b291ec4a411c68af040e323457924) · [Action and integrator](../experiments/closure_ledger/antipodal_network/quadrupole_step.cpp) · [48 registered runs and 22 follow-ups](../experiments/closure_ledger/runs/20261219_stress_limit/stress.json)

![Squared normal wave speeds for the two laws and running extrema of X in both original sectors](../experiments/closure_ledger/runs/20261219_stress_limit/stress.png)

The upper plot uses a locally orthonormal frame in which the scalar gradient has only a time or only a space component. At zero it shows the zero-gradient limit. The bottom panels use the original law with five harmonics per field and 128 axial panels per piece at nominal level one. The shading marks the applied force. Crosses are rejected Runge–Kutta stages, excluded from the running extrema.

## What the guard measures

Keep the [supported neck](quadrupole.md), induced metric $h$ with signature $(-,+,+)$ and one real scalar $\Phi$. Write $v^a=h^{ab}\Phi_b$, $X=v^a\Phi_a$. For a local action density $-\sqrt{-h} F(X)$, varying the metric gives a normal equation $N^{ab}K_{ab}=0$ in the interior. Varying the scalar gives $\nabla_a(2F'v^a)=0$. Their principal forms are

$$
N^{ab}=F h^{ab}-2F'v^av^b,\qquad
S^{ab}=2F'h^{ab}+4F''v^av^b .
$$

A normal displacement changes the metric to first order by curvature times displacement, without a derivative of that displacement. Thus metric variations in the scalar equation and scalar variations in the normal equation contribute at most first derivatives. The principal part separates in normal gauge even though the radial graph has a coupled velocity Hessian.

For the original $F=1+X/2$, the scalar always propagates on $h$. Set $s=|X|/2$. The two possible non-null normal forms are

| Gradient | Diagonal of N in the adapted frame | Directions that lose stiffness |
|---|---|---|
| Timelike | $(-1-s,1-s,1-s)$ | Both |
| Spacelike along axis 1 | $(-1-s,1-s,1+s)$ | Along axis 1 |

In the slow direction the dispersion relation is $\omega^2=k^2(1-s)/(1+s)$. At $s=1$ the restoring term vanishes. For $s>1$ an arbitrarily short perturbation grows as $\exp(|k|t\sqrt{(s-1)/(1+s)})$. This follows even on an exact planar solution with constant gradient and zero curvature. For a spacelike gradient the perpendicular direction still propagates, but the equation cannot share the original time evolution with the scalar. A nonzero null gradient has no rest frame. At $X=0$ the rank-one update remains Lorentzian with unchanged determinant.

This is a property of the parent material equation. A finite Fourier truncation can suppress the unstable directions. Positive kinetic pivots and a regular chart alone are insufficient safeguards.

## Can changing the material law remove the limit?

There is an obstruction for **any** twice differentiable single-field $F(X)$ connected to the same vacuum, $F(0)=1$, $F'(0)=1/2$. On the timelike branch, require positive kinetic and gradient terms and scalar propagation no faster than the induced light cone. Then

$$
0<c_S^2=\frac{F'}{F'+2XF''}\le1
\quad\Longrightarrow\quad F''\le0
\quad\Longrightarrow\quad F(X)\le 1+X/2 .
$$

Normal stability needs $F>0$ there. Such a regular causal law cannot extend a stable timelike branch through $X=-2$. It can instead make large timelike gradients dynamically inaccessible. This argument leaves open extra degrees of freedom, derivative terms and changes in the assumed symmetries.

For a parameter-free comparison, **assume the two propagation cones coincide** at all gradients. Proportionality of N and S gives $F F''=-(F')^2$. Integrating $(FF')'=0$ with the same normalization uniquely selects the positive branch

$$
F=\sqrt{1+X},\qquad X>-1,\qquad
N=F(h+d\Phi\otimes d\Phi)^{-1}=F^2 S .
$$

By the determinant identity this is the area action with $\Phi$ as one extra spacelike embedding coordinate. This interpretation adds a physical hypothesis. The antipodal identification alone does not select it. The slow squared speed becomes $1+X$ for timelike gradients and $1/(1+X)$ for spacelike gradients. Every finite spacelike gradient is admissible.

Use the [previous graph variables](quadrupole.md#reciprocal-nonlinear-evolution). The new momenta are $p=2rd F'(W-JU)$ and $P=rFU/d-Jp$. Both the force and the velocity Hessian come from the same action. Keep the original linear scalar band as the exterior on both runs. Its shared rim coordinates receive the changed neck flux. This choice isolates a neck material change and may also change reflection at the interface. The incident four-cycle force, initial state and supports are identical within each pair. The applied force is calibrated by the original frozen **linear** work in units of $\Delta=0.08872724$. Actual work is integrated separately.

### Why a rejected square-root stage needs special care

Set $L=1+|A|^2$ and $V=|B|^2-(A\cdot B)^2/L\ge0$. Then $X=V-d^2(W-JU)^2/L$. Before the discrete rest subtraction, the square-root energy is

$$
\mathcal H=UP+Wp+rdF=\frac{rL(1+V)}{d\sqrt{1+X}}\ge r\sqrt L .
$$

The enclosed-area bound therefore survives. At positive radius this energy density diverges as $X\downarrow-1$. At **fixed finite quadrature**, every node has positive weight. An exact finite-energy evolution with bounded coordinates, regular chart and radius bounded away from zero cannot reach this boundary at a node. The linear rest correction stays bounded under those assumptions. An explicit stage can overshoot it. In the continuum the weight of a single point vanishes, so the argument does not rule out energy concentration.

## Where the original action fails

**No continuum failure time is assigned.** The first rejected stage in N at level one moves from 7.797 to 8.928 on the last axial doubling.

We kept radial harmonics $0,2,\dots,2K-2$ and scalar harmonics $1,3,\dots,2K-1$. N imposes a free scalar at the waist and D fixes its value to zero. The radial waist is free in both. For K = 5 every original strong-drive stop occurred at the waist along the polarization, with radius still above 0.65 and $d^2>0$. The table gives **first rejected stage times**. The signed values come from the 128-panel runs.

| Sector | Level | 64 panels | 128 panels | 256 panels | X at rejection | $d^2$ |
|---|---:|---:|---:|---:|---:|---:|
| N | 1 | 7.805 | 7.797 | 8.928 | −2.002 | 0.925 |
| D | 1 | 7.788 | 7.776 | 7.775 | +2.006 | 0.875 |
| N | 2 | 4.589 | 4.593 | 4.592 | −2.012 | 0.900 |
| D | 2 | 2.526 | 2.528 | 2.528 | +2.004 | 0.892 |

At the symmetry axis both angular derivatives vanish. A smooth even reflection at a free waist also gives $r_Z=\Phi_Z=0$, so $X=-W^2/(1-U^2)$. At a fixed scalar waist $W=0$ and the even radial reflection gives $X=\Phi_Z^2$. Thus the two signs follow from reflection **if** the critical point is there. N loses both restoring directions. D loses the axial one. The code uses actual one-sided element slopes, without setting them to their continuum limits.

At K = 2 the D level-one case instead stops with **negative** X near $Z/h=0.953$ on 128 panels and 0.266 on 64 panels. Here h denotes the axial half-length. Even at K = 5 the N level-one time shifts by 1.13 under the last axial doubling. We cannot assign a continuum failure time or extrapolate to unrestricted angular motion. The 24 overlapping controls reproduce the previous last output times and work in barrier units to within $8\times10^{-15}$ on this build.

## Paired response and numerical uncertainty

The registered comparison uses the same force within each pair. Here are the K = 5, 128-panel minima up to the last **common** output time. The work columns give integrated forcing work in barrier units.

| Sector | Level | Through | Original minimum | Square-root minimum | Original work | Square-root work |
|---|---:|---:|---:|---:|---:|---:|
| N | 1 | 4.75 | 0.661913 | 0.659312 | 1.0001 | 0.9918 |
| D | 1 | 4.90 | 0.666839 | 0.663204 | 1.0008 | 1.0109 |
| N | 2 | 2.70 | 0.630597 | 0.626588 | 1.9996 | 1.9521 |
| D | 2 | 2.52 | 0.621990 | 0.617264 | 2.0021 | 2.0584 |

The original runs above have maximum sampled absolute energy imbalance below $4\times10^{-8}$ of delivered work. The square-root runs reach up to $8.2\times10^{-4}$ before stopping. All four square-root rejections have $X\le-1$, at the waist in N and about 16–18% of the way to the rim in D. None indicates a compressive spacelike instability.

The registered K = 2 square-root runs all reach time 25 at the quadrature nodes. At level two with 128 panels their balance errors reach **7.1% in N and 6.0% in D**. An extra check on eight times as many angular panels every 0.01 finds $X<-1$ in N at 22.48. The check only reads the projected solution. We exclude this sample and everything after it from physical comparisons. A completed integration alone is poor evidence of regularity.

### Follow-up resolution checks

At level one and K = 5, reducing the timestep by a factor of four or eight lets **both** sectors reach 25 at the integration nodes. On 128 panels the eightfold refinement reduces peak relative balance errors to $4.03\times10^{-6}$ in N and $4.36\times10^{-6}$ in D. Yet both refinements first fail the finer angular check in N at **16.86**. With the smaller step the minimum X over all integration stages is −0.999679, while the denser output grid finds −1.027490. Small global energy error can coexist with an inadmissible local reconstruction.

| Axial panels | Angular panels per quadrant | N minimum | D minimum | First dense check failure |
|---:|---:|---:|---:|---|
| 64 | 10 | 0.646130 | 0.651170 | None sampled |
| 64 | 20 | 0.645487 | 0.651275 | None sampled |
| 128 | 10 | 0.640662 | 0.652939 | N at 16.86 |

These are square-root runs at eightfold time refinement. The final N minimum uses samples through 16.85 only. Other entries run to 25. This table diagnoses sensitivity and cannot be read as a converged comparison. Even on the 64-panel grid, doubling angular quadrature changes the closest approach to the speed limit in D from $1+X=3.54\times10^{-4}$ to $4.35\times10^{-5}$. No finite sampling excludes earlier violations between nodes, output times or axial endpoints.

### Cross-checks and next calculation

The [metric variation tests](../tests/test_quadrupole.py) differentiate the extended determinant directly and recover the projected accelerations including the interface. The [stress tests](../tests/test_stress_limit.py) check the energy identity, reconstruct rejected X from the full inverse metric, replay a stop, and reverse a weak trajectory. Halving the drive from 0.04 to 0.02 to 0.01 reduces the difference between laws in the first rim harmonic about eightfold each time and the difference in the waist quadrupole about sixteenfold. The leading wave and quadratic squeeze agree. The cubic scalar response depends on the action.

The next useful calculation is to evolve **canonical momenta** on the square-root branch and solve for admissible velocities with angular refinement. For a local scalar momentum p, the exact algebraic relation

$$
1+X=\frac{1+V}{1+p^2/(r^2 L)}
$$

keeps the speed bound explicit. In the projected solver the momenta are integrated over angles and adjacent elements, so this local inversion cannot be applied independently to the Fourier coefficients. Check convergence of peak energy density and the energy in shrinking neighborhoods of the waist before interpreting concentration as a collapse mechanism.

The [archive](../experiments/closure_ledger/runs/20261219_stress_limit/stress.json) separates the registered grid from follow-ups. Each event records the first offending element endpoint in loop order at a rejected stage. Stage zero denotes output evaluation. Running extrema include intermediate successful RK stages up to each stored time. The CSV suffix gives the timestep refinement factor. Roughness is the norm of successive differences of axial scalar slopes divided by twice the slope norm, summed in quadrature across modes. It is a resolution diagnostic. The detailed traces include the numerical tail after any dense check failure to allow inspection.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.stress_limit
python -m experiments.closure_ledger.antipodal_network.plot_stress_limit
python -m pytest -q tests/test_quadrupole.py tests/test_stress_limit.py
~~~
