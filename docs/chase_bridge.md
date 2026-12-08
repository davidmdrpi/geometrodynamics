# An inward precursor and a retarded forward shadow on S³

An observer enclosing M can distinguish an independently prepared inward shell from a passive mouth driven only by E. Before any part of E's front reaches the observer sphere, the chase carries one flash energy inward through it. The initially quiescent bridge carries zero. Both an absorbing bridge and a lossless reflector subsequently reduce the forward flux. Measuring the energy that enters the link distinguishes those two responses.

![Local signed flux and the forward interference term](../experiments/closure_ledger/runs/20261202_chase_bridge/flux.svg)

[Pre-run protocol](chase_bridge_protocol.md) · [Numerical results](../experiments/closure_ledger/runs/20261202_chase_bridge/result.json) · [Signed flux traces](../experiments/closure_ledger/runs/20261202_chase_bridge/flux.csv)

## When an antipodal return is possible

In a unit-curvature closed FRW metric a radial null ray travels one unit of angle per unit of conformal time. A finite-time first focus requires the remaining conformal distance at emission, $\int_{t_e}^{t_f}dt/a(t)$, to exceed π. At equality the focus is at the endpoint. A finite future conformal ceiling rules out sufficiently late antipodal returns. Its finiteness alone gives no upper bound of π on the distance remaining at an arbitrary earlier emission. Recollapse alone also does not fix the conformal duration or supply a time-reflection isometry. The specific dust model of [#386](https://github.com/davidmdrpi/geometrodynamics/pull/386) has $a=1-\cos\eta$, total conformal duration $2\pi$, and the isometry $\eta\mapsto2\pi-\eta$. This probe uses those properties as inputs.

## Local wave model

Write $t=\eta-2.7$ for elapsed **conformal** time in the computation. Use the real, conformally rescaled massless scalar on the unit Einstein cylinder. Away from the mouth it satisfies $\psi_{tt}-\Delta_{S^3}\psi+\psi=0$. Its canonical outward energy flux density is $-\psi_t\partial_r\psi$. All tabulated energies are conformal and normalized by the energy of one free compact flash. The sign gives inward versus outward transport. Neither a Maxwell polarization nor a moving-mouth calorimeter is simulated.

For a radial solution $u=\sin r\,\psi$ obeys the one-dimensional wave equation with odd reflection at each pole. A regular pulse around a focal event at $T$ is
$$
\psi_T(t,r)=\frac{F(t-T-r)-F(t-T+r)}{\sin r},\qquad
\psi_T(t,0)=-2F'(t-T).
$$
Use $F(s)=\sin^4(\pi s/0.14)$ on $0<s<0.14$ and zero elsewhere. This expression and its periodic images give a free closed-sphere solution. Within each sampled neighborhood and time window, the displayed image suffices. The earlier antipodal launch of the chase begins at $\eta=2.7+0.8-\pi\simeq0.3584$, before the sampled #386 tracker interval begins at $\pi/6$. The dust scale factor there is about 0.0635, so the physical energy of a freely propagating conformal flash is roughly 16 times its energy at $a=1$. The prescribed E pulse is one radian from the chase center. Its outgoing part is the only E image reaching the probes. The incoming chase is independent initial data, and the probe does not derive its amplitude from a future absorber.

A thin spherical mouth of angular radius $b=0.08$ acts on the angular mean velocity $D$ on its surface. For the matched load $j=2D$, and the outgoing radial field obeys $u_{tt}-u_{rr}=-\sin b\,j(t)\delta(r-b)$. Before a second exterior wrap, direct retarded integration at the shell gives
$$
D(t)=D_{\rm incident}(t)-\tfrac12[j(t)-j(t-2b)] .
$$
This determines the amplitude and sign of the secondary wave. The matched line accepts power $4\pi\sin^2 b\,jD$ and delivers it after a prescribed delay of 0.25. The code also tracks energy in transit. The lossless comparison imposes $D=0$ with a nonzero scattered field. The off comparison sets $j=0$. This effective monopole averages over the surface at one conformal time. Strict pre-contact silence here means before E reaches *any* point of the mouth. Pointwise causal response across a resolved extended mouth would require its surface dynamics.

## What each observer measures

On the radius-0.25 observer sphere E's direct front first arrives at $t=0.75$. The port first sees E at 0.92. A secondary from the centered port reaches the observer sphere from 1.09, and the remote terminal first receives energy from 1.17. The integrated bridge flux and port work before 0.74 both vanish. In the chase run the pre-0.74 flux integrates to −1 in free-flash units. That additional energy was incident in the prepared shell.

Move the active mouth 0.45 rad along the great circle away from E, keeping the chase pulse fixed. In the isolated moved-mouth control, 0.99835 flash energies cross inward at the old observer sphere in the early window and 0.99830 cross outward over 1.05–1.19. The peak field at the old center is 58.276, versus 58.297 for free passage. The displaced port accepts 0.001532 flash energies over the full run. The two short flux windows are not a closed energy budget. The complete budgets around the original and shifted mouths include the final enclosed field energy and the load only when inside the surface.

For E alone, integrate through $t=3.1$ in the forward cap with direction cosine below −0.5 relative to the direction toward E. The incident-only cap flux is 0.01412594. The change is the sum of the scattered-only flux and the interference term.

| Mouth | Scattered only | Interference | Change in forward flux | Work into link |
|---|---:|---:|---:|---:|
| Off | 0 | 0 | 0 | 0 |
| Matched bridge | 0.00006391 | −0.00052107 | −0.00045716 | 0.00020451 |
| Lossless reflector | 0.00015338 | −0.00073539 | −0.00058201 | 0 |

This is a finite-radius scalar flux comparison. The forward cap deficit includes angular redistribution. The lossless reflector has the deeper shadow in this configuration. Attributing the shadow solely to absorption would assign energy to a terminal receiving none.

All eight registered checks passed in the seven configurations. The largest full-sphere energy residual was below $1.84\times10^{-8}$ of one flash energy. The largest change in the registered integrated outputs under joint time/angular refinement was $4.08\times10^{-5}$. The figure is drawn from the 0.01-spaced archive samples; the reported integrals use the full 0.0005 grid.

The JSON and CSV reproduce byte-for-byte in the reviewed replay. The archived SVG was rendered with Matplotlib 3.10.8 and its paths vary with the rendering version.

The line models an initially empty, one-way, matched transfer to a future terminal. Its delay, lack of reflection and coupling are inputs. Here E contacts M after turnaround, so identifying that future terminal with the #386 time-reflected image of the contact would even give the wrong time ordering. The #386 tangent reversal was a control on prescribed trajectories. A recoil test would need freely moving mouths, directional stress and local four-momentum balance at both vertices. This calculation supplies no evidence for passage through the inner horizon studied in #380.

~~~sh
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.antipodal_network.chase_bridge
MPLBACKEND=Agg python -m experiments.closure_ledger.antipodal_network.plot_chase_bridge
python -m unittest discover -s tests -p 'test_chase_bridge.py'
~~~
