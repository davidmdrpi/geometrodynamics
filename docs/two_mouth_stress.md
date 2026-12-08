# Can passive throat stress preserve the antipodal pairing after a recoil?

A longitudinal stress channel connecting two free mouths reduces the maximum reflected-time drift by 50.2%, 60.2% and 74.8% at the three prescribed impedances. All three miss the registered identity threshold of $10^{-8}$ rad. The second mouth starts moving only after a signal can arrive. This timing gives a direct obstruction to exact pairing with the comoving past in this initial-value experiment.

## One action, two tractions

Use the unit-radius closed dust cover, $a=1-\cos\eta$, with equal endpoint rest masses set to one. Let $q_+,q_-$ be signed displacements relative to the original antipodal positions along the same global spatial rotation. Positive displacement at the two antipodes points in opposite directions in the ambient embedding. Represent the throat's *mechanical* channel by a longitudinal displacement $u(s,\eta)$ on $0\leq s\leq L=0.25$, in units where its conformal propagation speed is one. Attach the free endpoints by $u(0)=q_+$ and $u(L)=q_-$. The effective action is

$$
S=\int d\eta\left[-a\sum_{i=\pm}\sqrt{1-\dot q_i^2}
+\frac{Z}{2}\int_0^L(\dot u^2-u_s^2)\,ds+F_{\rm ext}q_+\right].
$$

A dot denotes a conformal time derivative. Take $F_{\rm ext}$ from the full fixed-assembly load checked on the sphere and shell in #388, normalized to one conformal flash energy per endpoint mass. The exterior solution stays fixed as the endpoints respond. The axis, linear strain response, conformal line parameters and direct assignment of the exterior load are modeling assumptions. In particular, the azimuthally symmetric neck of #348 supplies no such tangential projection. This line represents stress integrated over a throat section; its impedance and orientation have yet to be derived from a gravitational mouth geometry. The delayed **energy** terminal of #387 provides no additional prescribed mechanical kick here.

Varying the fields gives $u_{\eta\eta}=u_{ss}$ and

$$
p_i=\frac{a\dot q_i}{\sqrt{1-\dot q_i^2}},\qquad
\dot p_+=F_{\rm ext}+Z u_s(0),\qquad \dot p_-=-Z u_s(L).
$$

Both stress signs follow from the boundary term of the same action. Instantaneous tractions need not be equal and opposite because the channel can hold momentum. The common shift symmetry gives $d(p_++p_-+Z\int\dot u\,ds)/d\eta=F_{\rm ext}$. Initially the line has zero strain and velocity and both mouths are comoving. There is no applied force on A− or on either B mouth.

## Trajectories and momentum

| $Z/m$ | Maximum reflected-time distance (rad) | Final $q_+$ (rad) | Final $q_-$ (rad) |
|---:|---:|---:|---:|
| 0 | 0.001586720 | 0.001586720 | 0 |
| 0.25 | 0.000790268 | 0.000670076 | 0.000790268 |
| 1 | 0.000630822 | 0.000630822 | 0.000565963 |
| 4 | 0.000399228 | 0.000342021 | 0.000399228 |
| 1, no flash | 0 | 0 | 0 |

The maximum uses the two possible pair assignments on all 241 of #386's slices. All five cases return the correct labels on every slice. The no-link result differs from #388's matched-port drift by $2.4\times10^{-10}$ rad. At unit impedance the final exterior impulse is 0.0004636826. A+ carries 0.0002083936, A− carries 0.0000257709 and the line carries 0.0002295182. The integrated mechanical traction on A+ is −0.0002552891. A comparison of endpoint momenta alone misses nearly half of the total here.

**Why exact pairing fails in this history.** In the common angular coordinate, exact conjugacy requires $q_+(\eta)=q_-(2\pi-\eta)$. Both mouths are at rest throughout the expanding half. First contact at A+ occurs at $\eta=2.7+0.92=3.62>\pi$, whose reflected event is at $\eta\simeq2.6632$ on the still-comoving partner. Any subsequent nonzero displacement on the contracting half is tested against a partner that was stationary on the expanding half. The remote mouth first feels the signal at $\eta=3.87$. Faster momentum sharing after contact cannot change the earlier partner history. This argument applies to the chosen initial data and event ordering. An incoming wave prepared before turnaround or a genuinely two-time boundary condition changes its premise.

## Numerical checks

The main solver propagates right- and left-moving characteristics across the finite line, with RK4 for the relativistic endpoints. An incoming endpoint velocity wave is the opposite endpoint's outgoing wave one transit time earlier. With incoming amplitude $b$, the outgoing wave is $\dot q-b$ and the traction is $Z(2b-\dot q)$. Retarded traces and the external drive use linear interpolation between samples. Line momentum and energy are integrated from the traveling profiles still in transit.

For the energy check set $H_i=\sqrt{a^2+p_i^2}$, $K_i=H_i-a$. The rate of change of $\sum K_i+Z\int(\dot u^2+u_s^2)ds/2$ is $F_{\rm ext}\dot q_++a'\sum(a/H_i-1)$. Including the second term accounts for the changing scale factor; a constant global physical energy would give a different test. Over both grids the largest momentum and energy residuals are $1.61\times10^{-9}$ and $4.51\times10^{-12}$ respectively, in endpoint mass units. Remote momentum before the causal arrival was zero. Halving the time step from 0.001 to 0.0005 and doubling angular quadrature from 40 to 80 nodes changed the worst tracker result by $1.33\times10^{-9}$ rad.

A second solver varies the spatially discretized line with half-cell masses at the endpoints and computes both forces directly from boundary strain. At unit impedance, over both endpoints and the full sampled interval, the maximum angular difference from the characteristic solver decreases from $1.58\times10^{-7}$ rad at 32 cells to $4.95\times10^{-8}$ at 64. An independent rerun of the main solver reproduced both numerical artifacts byte for byte.

## Replay

Use the #386 tracker as in #388. From the root of this branch:

~~~sh
git fetch origin pull/386/head
git worktree add --detach ../stress-tracker f710e1ded629d00228dc0fbf06ff544d1aed597c
export PYTHONPATH=../stress-tracker/experiments/closure_ledger/antipodal_network
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.antipodal_network.two_mouth_stress
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -p test_two_mouth_stress.py
~~~

[Frozen protocol](two_mouth_stress_protocol.md) · [Both grids, endpoint and line budgets](../experiments/closure_ledger/runs/20261202_two_mouth_stress/result.json) · [Unit-impedance trajectory on the tracker slices](../experiments/closure_ledger/runs/20261202_two_mouth_stress/unit_trace.csv)
