# Reversing the history identifies the missing birth data

**The two soft modes need different phases to reproduce the strongest transfers found here.** With their masses and occupations fixed, using the two phases inferred from the primary reversed history raises the hard mode’s share of current action at turnaround from 15.24% to **81.07%**. Giving both modes the closest common phase reaches 21.06%. The separate phases also reduce the antipodal miss from 0.03974 to 0.00223 rad, inside the 0.005 tolerance. The residual field still prevents a clean turnaround.

An exploratory calculation finds a **self-consistent phase of the projected model** near 1.85517 rad. It reproduces the phase within 0.000003 rad under independent integration. It leaves 0.20919 units of other action at turnaround against a maximum of 0.005. A complete closed solution must match the entire state.

[Protocol frozen first](https://github.com/davidmdrpi/geometrodynamics/commit/95e5beeedabcd09d1c9e3afd6311c639eaa1495f) · [Inverse and forward solver](../experiments/closure_ledger/antipodal_network/reverse_preparation.py) · [Phase calculation](../experiments/closure_ledger/antipodal_network/projected_phase.py) · [Numerical archive](../experiments/closure_ledger/runs/20261218_reverse_preparation/)

![Current action during expansion, the inverse birth mismatch and hard occupation at turnaround](../experiments/closure_ledger/runs/20261218_reverse_preparation/reverse_preparation.png)

## Invert the target before trying to prepare it

Keep the [passive converter](passive_converter.md) at the exploratory pole of four times the design frequency, the 0.802 orbit, 64 radial modes per sector and all three real contacts. Take a unit hard oscillator of phase $\phi$ at $\eta=\pi$ with the assumed mechanical data and all other amplitudes zero. Evolve to the reflected birth time $2\pi-\eta_b=5\pi/3$. The first positional reunion occurs slightly earlier. Stopping there would give the wrong phase for a fixed-time boundary condition.

Use role order throughout, converter then oscillator bank. They are physical A and B on contraction, B and A on expansion. Time reversal and antipodal translation give the expanding birth state

$$
(q_c,q_b)\mapsto(q_c-\pi,q_b+\pi),\qquad p\mapsto-p,\qquad
x\mapsto\bar x,\qquad f_j\mapsto(-1)^j\bar f_{-j},\qquad
(z_+,z_-)\mapsto(\bar z_-,\bar z_+).
$$

Here q denotes physical mouth positions, x the local bank, f the exterior signed modes and z the auxiliary pair. The offset d stays on the converter. The index swap and conjugation reverse the field velocity while preserving displacement at translated positions. The scale factor satisfies $a(2\pi-\eta)=a(\eta)$. Each real interaction kick and the free drift reverse in this convention.

Replaying **all** the resulting data to π reproduces each clean target with maximum component error below $6\times10^{-12}$ at 65,536 steps. This checks reversibility of the discrete evolution. It supplies incoming waves and nonzero internal excitations at birth.

| Required birth data in initial action units | Primary 1.915199 | Comparison 3π/8 |
|---|---:|---:|
| Lower fundamental | 0.58415 | 0.67546 |
| Upper fundamental | 0.26176 | 0.30009 |
| Other bank modes, including hard | 0.01888 | 0.01818 |
| Hard field | 0.02843 | 0.02738 |
| Soft field | 0.14866 | 0.04328 |
| Converter mass | 0.00656 | 0.00639 |
| **Total outside allowed pair** | **0.20253** | **0.09523** |
| Squared distance to allowed amplitudes | 0.24319 | 0.13289 |

The mechanical corrections at birth are small. Each position differs from zero by less than 0.00060 rad and each momentum differs from the prescribed one by less than 0.00042. The inferred bank masses are 0.93880 and 0.93889 versus 0.93788 prescribed. The large difference is in the wave data.

A specified exact final state has only one preimage under the regular finite-dimensional flow. Thus a different pair of birth phases alone cannot yield either **exact** clean target if the required preimage contains these other modes. The numbers provide numerical evidence of that incompatibility. They do not bound the distance to an approximate solution at turnaround. In a follow-up survey of $\phi=i\pi/16$ for $i=0,\ldots,15$ at 16,384 steps, both distance measures have their sampled minima at $3\pi/8$. Refining this point gives the second column. The survey leaves angles between samples open.

## Restore the allowed birth state

The precursor mass and unit initial action fix the two magnitudes $r_1,r_2$, with $r_2^2=0.497684$ to six decimals. Let $w_1,w_2$ be the complex fundamentals of the full inverse solution. The squared oscillator distance to an allowed birth is

$$
D^2=N_{\rm outside}+\sum_{i=1}^2|r_i e^{i\theta_i}-w_i|^2 .
$$

It is minimized by $\theta_i=\arg w_i$ independently. A shared phase must instead equal $\arg(r_1 w_1+r_2 w_2)$ at its optimum. These are projections at birth. Neither minimizes the eventual error by definition. Set all other amplitudes to zero, restore the prescribed initial positions and momenta, then let the coupled equations evolve freely. For the primary target the angles from 65,536 steps are 1.165625 and −3.130993 rad. Their relative phase is 1.98657 rad modulo $2\pi$.

| Birth preparation | Hard / current | Hard action | Other action | Mass | Antipode miss (rad) |
|---|---:|---:|---:|---:|---:|
| Equal real | 15.24% | 0.16754 | 0.93180 | 0.94808 | 0.03974 |
| Primary, common | 21.06% | 0.29906 | 1.12092 | 0.95616 | 0.03316 |
| Primary, separate | **81.07%** | 0.94739 | 0.22117 | **0.99675** | **0.00223** |
| Comparison, common | 23.15% | 0.20609 | 0.68430 | 0.95045 | 0.03815 |
| Comparison, separate | **86.18%** | 0.81256 | 0.13033 | 0.98823 | 0.00884 |

All five fail the midpoint screen. For the primary separate phases the two momentum errors are 0.00013 and 0.00019. Those, mass and separation pass. Hard action misses one by 0.05261. The remaining 0.22117 includes 0.07392 in the soft bank, 0.14694 in the field and 0.00031 in the converter. Total action is 1.16856, so quoting 94.74% as the share would overstate the result. The implied B phase is 3.01698 rad, missing the primary target by 1.10178 rad.

The recorded trajectories show when the transfer occurs. With the primary separate phases, positive soft field action peaks near $\eta=1.677$, hard field action near 1.775, and the hard bank holds 0.873 units by 1.857. With a common phase the positive soft field peaks earlier near 1.464. These are sampled band occupations in extended modes. They do not establish a detached ray or a local arrival time.

## A fixed point for the phase alone

This follow-up was added after observing the projected transfers. For a trial $\phi$, invert the target, project to separate birth phases, then expand from the allowed state. Call the resulting complex hard amplitude $h_\pi(\phi)$. Solve the scalar condition

$$
\arg\{\overline{h_\pi(\phi)}e^{-i\phi}\}=0.
$$

The search uses the full phase, even though a simultaneous sign flip leaves the quadratic diagnostics unchanged. This is a boundary condition on the chosen projection. The two phases at birth still depend on the target and on the assumed converter. Antipodal identification alone does not prescribe them.

A local search bracketed a root between 1.85 and 1.86 rad. Extrapolate each inferred birth angle on two grids, holding the extrapolated angles fixed when extrapolating the forward phase. Use the wrapped difference of fine and coarse angles divided by three for the second-order split map. The first grid pair has 16,384 and 32,768 steps. Three slope corrections with doubled grids give a candidate of 1.85516656 rad. The slope used for refinement is about 21 rad of phase error per rad of trial phase. This also makes the result sensitive to numerical errors in the inverse data.

The independent DOP853 calculation in the bank frame redoes **both** integrations, including the projection. At relative tolerances $10^{-10}$ and $10^{-11}$ the absolute phase discrepancies are $5.87\times10^{-5}$ and $2.29\times10^{-6}$ rad. The latter is a measured residual at the stated candidate. It carries no rigorous root error bound.

The tighter run gives birth angles 1.225719 and −3.079362 rad, hard action 0.94110, current hard share **81.81%** and antipodal miss 0.00257 rad. The exact inverse would require 0.19251 action outside the pair at birth. After projection the forward solution still has 0.14065 in the field, 0.06821 in the soft bank and 0.00033 in the converter at π. Joining to a clean contraction would discard those components. A useful next boundary test would carry the residual field across π and require each signed mode to satisfy the same time reversal and translation as the mouths.

## Numerical checks and reproduction

The registered birth angles are taken from the 65,536-step run and held fixed through each forward refinement. Their values change by less than 0.012 rad between inverse grids, so the precision of a forward phase at fixed input is distinct from the precision of the combined map. The fixed-point calculation handles this separately. The forward runs start at 32,768 and 65,536 steps and refine until the final change including hard phase is below 0.005. All fine momentum errors are below $10^{-8}$ and work-corrected energy errors below $2\times10^{-5}$. The continuous primary run at the same two birth angles gives hard action 0.947399 and conjugated phase 3.018337 versus 0.947390 and 3.016980 in the split solver. The CSVs retain one sample per 1/256 of the arm.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.reverse_preparation
python -m experiments.closure_ledger.antipodal_network.projected_phase
python -m experiments.closure_ledger.antipodal_network.plot_reverse_preparation
python -m pytest -q tests/test_reverse_preparation.py tests/test_passive_converter.py tests/test_launch_phase.py
~~~

The default phase calculation verifies the quoted candidate. To repeat the slower search from the bracket run the following command.

~~~sh
python -c 'from experiments.closure_ledger.antipodal_network.projected_phase import shoot; print(shoot())'
~~~
