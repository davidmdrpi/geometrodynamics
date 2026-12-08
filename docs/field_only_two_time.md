# Can a two-time condition on the throat field supply the partner recoil?

**A precursor appears, but its contact-window velocity has the wrong signed projection and the mouths miss antipodal identity.** A comparison with #389's retarded solution is possible because the endpoint action, masses, impedance, transit time, exterior drive and initial mouth states are unchanged. The new input is a matching condition on four interior field moments at the initial and final time cuts.

## Which data are being matched?

Use the longitudinal line and free relativistic mouths of [#389](https://github.com/davidmdrpi/geometrodynamics/pull/389). The exterior force from [#388](https://github.com/davidmdrpi/geometrodynamics/pull/388) acts only on A+. Let $x=s/L-1/2$, $L=1/4$. On $|x|<3/8$ take $b=\cos^6(4\pi x/3)$ and $xb$; both are zero elsewhere. Normalize each to unit RMS over the line. They have spatial reflection parities $+1$ and $-1$. The profile and its derivative vanish in neighborhoods of both mouths.

On the initial time cut allow $u/L$ and $\dot u$ to contain these profiles, with four unknown coefficients. Initialize both mouths at rest at their usual antipodal locations. On the final cut let all field modes and both mouth states evolve freely, subject only to

$$
\langle b_j,u_f/L\rangle=\epsilon_j \langle b_j,u_i/L\rangle,\qquad
\langle b_j,\dot u_f\rangle=-\epsilon_j \langle b_j,\dot u_i\rangle .
$$

Here $\epsilon_j$ is the profile's spatial parity. The inner products integrate only the supported interior region. The time boundary condition is an explicit hypothesis. The bulk action supplies the endpoint tractions. Position, terminal velocity, impulse, and tracker error at the mouths are absent from the shooting objective. A linearized shooting matrix seeds the relativistic solve, followed by a residual correction. The data establish the root reached from the small-amplitude linear solution; other nonlinear branches were not searched.

## What the mouths did

The registered results at 256 cells are below. Peak early speed means the maximum $|\dot q_-|$ before turnaround. The gain is the projection of the observed early velocity on the required early velocity, evaluated across the reflected duration of the exterior contact, rather than over the entire history.

| Temporal condition | Peak early speed at A− | Signed gain | Maximum tracker distance (rad) |
|---|---:|---:|---:|
| Retarded, quiet initial field | 0 | 0 | 0.000630823 |
| Even profile only | 0.001541 | −0.167 | 0.000318548 |
| Even and odd, spatially reflected | 0.001451 | −0.139 | 0.000317235 |
| Even and odd, no spatial flip | 0.001531 | −0.179 | 0.000319045 |
| Reflected, zero drive | 0 | undefined | 0 |

The positive precursor occurs with, and also without, the spatial flip. The retarded control recovers #389's unit-impedance maximum distance to within $6\times10^{-10}$ rad. Each run retains the expected assignment on all 241 tracker slices. The absolute partner distance remains far above the $10^{-8}$ rad identity gate in every driven run.

For exact identity the global angles obey $q_+(\eta)=q_-(2\pi-\eta)$, so the required early velocity is $-\dot q_+(\eta)$. We compared this with $\dot q_-(2\pi-\eta)$ for $3.62\leq\eta\leq3.92$ (partner times approximately 2.363 to 2.663). A perfect waveform has gain +1 and relative RMS error zero. A quiet partner has gain 0 and relative RMS error 1. The independent characteristic calculation gives **−0.125 and 1.225**. Thus fitting the two field cuts reduced the peak positional residual but made the velocity mismatch in this particular window larger than the silent-partner benchmark.

**Registered ledger status: UNRESOLVED_NUMERICALLY.** The characteristic refinement below is a post hoc check.

## Resolution and physical accounting

Over more than twenty line transits, dispersion of the spatial grid matters for the field selected by the two cuts. The registered primary distances on 64, 128 and 256 cells were 0.000583973, 0.000352385 and 0.000317235 rad. The last change, $3.52\times10^{-5}$ rad, exceeds the $10^{-6}$ refinement trigger. Numerical closure of the four projections alone would give a misleading impression of accuracy.

After the registered run we independently propagated the left- and right-moving waves along their characteristics, including the initial spatial strain and velocity, and shot the same four cut moments. This avoids dispersive propagation on a spatial lattice. The final field is reconstructed from the waves still in transit. At 128, 256 and 512 time steps per transit the primary distances were 0.000307437, 0.000307236 and 0.000307171 rad. The last change is $6.42\times10^{-8}$ rad; the finest spatial-grid distance is about 3.3% higher than the finest characteristic result. The characteristic check was added after seeing the grid sensitivity and covers the primary condition only.

At finest characteristic resolution the largest pre-turnaround A− speed is 0.001355 and its maximum pre-turnaround displacement is 0.00013187 rad. The field residual is $1.8\times10^{-16}$ and the linear shooting condition number is about 17.6. At the final cut the independent reconstruction of the remote position from the traveling waves differs by $3.2\times10^{-10}$ rad. The registered grids' maximum total angular momentum error is below $8\times10^{-17}$ in the chosen units.

The selected initial data already carry **$3.09\times10^{-6}$ of field energy per unit mouth mass and $-1.227\times10^{-4}$ of signed momentum**, against a later applied impulse of $+4.637\times10^{-4}$. Both mouths start at rest. The boundary condition selects an incoming internal history with a momentum bias. Given those initial data, ordinary forward evolution produces the precursor. This experiment provides no independent preparation mechanism for that history.

The pairing-specific signed gain is −0.125 against the required +1. The initial negative line momentum offsets part of the applied impulse, so a smaller maximum displacement alone cannot establish improved pairing. The narrower physical requirement is equality of the two total endpoint forces at reflected times: differentiating the velocity relation in canonical momenta gives $\dot p_+(\eta)=\dot p_-(2\pi-\eta)$. How a throat or a dynamical exterior source could supply this relation remains open.

## Replay

The original same-environment replay was byte-identical. The review reproduced the CSV exactly on NumPy 2.5.3 and SciPy 1.18.1, with last-digit changes in the JSON diagnostics.

From the root of this branch, make #386's original tracker importable:

~~~sh
git fetch origin pull/386/head
git worktree add --detach ../cut-tracker f710e1ded629d00228dc0fbf06ff544d1aed597c
export PYTHONPATH=../cut-tracker/experiments/closure_ledger/antipodal_network
export OPENBLAS_NUM_THREADS=1
python -m experiments.closure_ledger.antipodal_network.field_only_two_time
python -m experiments.closure_ledger.antipodal_network.field_cut_characteristics
python -m unittest discover -s tests -p test_field_only_two_time.py
~~~

[Frozen protocol](field_only_two_time_protocol.md) · [All registered cases](../experiments/closure_ledger/runs/20261202_field_only_two_time/result.json) · [241-slice spatial-grid trajectory](../experiments/closure_ledger/runs/20261202_field_only_two_time/reflected_track.csv) · [Independent characteristic results](../experiments/closure_ledger/runs/20261202_field_only_two_time/characteristics.json)
