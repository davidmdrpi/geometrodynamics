# Does the retarded bridge give an initially comoving mouth a kick?

The centered matched port receives a net axial impulse of **0.00046368262** in units of incident conformal flash energy, directed away from E. A lossless reflector receives **0.00062769791** with zero terminal work. Both are loads on the fixed assembly. To measure their kinematic consequence we give the entire impulse to one test mouth and let its partner coast.

## Measurement on the observer sphere

Use the canonical stress tensor of the conformally rescaled real scalar in #387, in units with curvature radius and light speed equal to one. The round spatial metric has a Killing generator $K$ of great-circle rotations with unit norm at M and direction away from E there. For $u=\cos\theta$ measured toward E, its orthonormal radial and polar components are $(-u,\cos r\sqrt{1-u^2})$. This specifies the axis at all surface elements without comparing vectors in different tangent spaces by hand.

With $D_K\psi=K\cdot\nabla\psi$, use the spatial charge density $p_K=-\psi_t D_K\psi$ and traction
$$
T^r{}_K=\psi_rD_K\psi+\tfrac{K_r}{2}(\psi_t^2-|\nabla\psi|^2-\psi^2).
$$
The delivered impulse is minus the integrated outward traction through the full sphere of radius 0.25 minus the change in enclosed field momentum. Both measurements use the difference from the incident-only field. On the shell of radius $b=0.08$, integrating its scalar source gives the independently evaluated reaction $F_K=-\sin^2 b\,j\int D_K\psi_{\rm inc}\,d\Omega_2$. The spherical secondary has zero integrated axial self-force. The time-integrated shell reaction supplies the continuous kick history.

At $t=1.05$ the secondary has yet to reach the observer sphere. The matched port has already received 0.00031385 impulse and the excess field inside carries −0.00031384. Omitting field storage would give zero recoil at that time. At $t=3.1$ the excess axial field momentum is negligible. The biggest surface-to-shell discrepancy at the five fine-grid checkpoints is $1.53\times10^{-8}$ flash units. The final discrepancy is below $9.0\times10^{-12}$ in both active cases. Doubling the time and angular resolution changes either final surface measurement by less than $5.1\times10^{-11}$.

## What the tracker measures

Use the comoving four-mouth case from #386. For A+ prescribe $P(\eta)=\lambda I_K(\eta)/E_{\rm flash}$, where $\lambda=E_{\rm flash}/m$ in the unit-radius conformal normalization. Evolve its angle using $s'=P/\sqrt{a^2+P^2}$ and its proper time with the same scale factor as #386. The source is located so that the positive A+ tangent points away from E. All three other paths use the original free tracker. Each entry below gives the maximum geodesic distance between a mouth and its partner's reflected antipode on the 241 original slices.

| Port | Signed final exterior impulse / flash energy | Drift at λ = 0.25 (rad) | Drift at λ = 1 (rad) |
|---|---:|---:|---:|
| Off | 0 | 0 | 0 |
| Matched | +0.00046368262 | 0.00039668 | 0.00158672 |
| Reflecting | +0.00062769791 | 0.00054148 | 0.00216593 |

At zero loading all drifts vanish. Every case retains the original partner assignments on 241 of 241 slices. The distance within the assigned pair detects the drift. #386's 2.94510 rad was a separate prescribed-tangent control. The flash-to-mass ratios here are diagnostic choices. The field was evaluated at a fixed center, so these are one-way forcing results. The partition of impulse between moving mouth, mechanical support and throat remains open.

A throat model can now supply its own signed traction and time profile at each mouth. Compare the combined forcing with the reflected partner trajectories. Canceling the final momentum alone can leave a displacement accrued earlier.

## Replay

This PR stacks on #387. For the tracker use its exact source at #386 `24f1341`. From this repository's root, with that commit fetched locally, run

~~~sh
git worktree add --detach ../recoil-tracker 24f13410c79941a14b2ef8a5378c3d043af7d9e4
export PYTHONPATH=../recoil-tracker/experiments/closure_ledger/antipodal_network
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.antipodal_network.bridge_exterior_recoil /tmp/bridge-recoil.json
cmp /tmp/bridge-recoil.json experiments/closure_ledger/runs/20261202_bridge_exterior_recoil/result.json
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -p test_bridge_exterior_recoil.py
~~~

[Protocol](bridge_exterior_recoil_protocol.md) · [Both resolutions and all tracker results](../experiments/closure_ledger/runs/20261202_bridge_exterior_recoil/result.json)
