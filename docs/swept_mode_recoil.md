# Can the modes overtaken by A supply its reflection kick?

At #391's archived reflection event an elastic collision with fixed transverse mode gives **negative** impulse to A for all three excited hard bands. Converting the dominant excited band to a backward ground mode permits a positive impulse. For an isolated, initially and finally unexcited mouth the outgoing wavenumber then lies between −151.46 and −149.35. The required −56.39 return lies outside that interval. This is a local energy and momentum exclusion for the specified vertex.

A time-dependent two-mouth calculation tests how much transfer a conservative interaction can nevertheless build up. With A coupled to excited hard modes and a soft ground band, A acquires a positive impulse of **0.0005005** by reunion, about **1.90%** of the target. With all hard modes available the primary interaction reaches **0.003958**, about **15.0%**. No tested case meets the joint recoil and returned-action criterion. These transfers are upper estimates for the desired band: the receiver retains only the supplied ±56 soft lobes and omits the kinematically allowed −150 conversion and the +1514 specular output, so no competing exit drains the incident action.

## Local collision

Freeze the scale factor at the #391 reflection time. Work in conformal units with mouth energy H, momentum p, and conformal mass M = a. A packet with action s has momentum sj and energy sΩ, with Ω² = j² + (nπ/L)². Treat the packet as a single collinear projectile and conserve its action. For reflection within the same channel, transform to the center-of-momentum frame, reverse the projectile momentum and transform back. For conversion to a backward ground mode with momentum −h, impose the final mouth mass shell. Conservation gives

$$
h/s=\frac{H\Omega-pj+s(n\pi/L)^2/2}{H+p+s(\Omega+j)},\qquad \Delta p_A=sj+h.
$$

| Incident n at j = 1024 | Same-channel impulse | Converted outgoing j | Converted impulse |
| ---: | ---: | ---: | ---: |
| 0 | +0.026377 | −56.39 | +0.026377 |
| 1 | −0.011954 | −149.89 | +0.028659 |
| 2 | −0.096378 | −371.02 | +0.034058 |
| 3 | −0.191069 | −647.13 | +0.040799 |

Each row uses the same whole reference action. They are alternative collisions and cannot be summed. Scanning every retained incident j and both endpoints of the action interval from zero (limiting value) to the initial action suffices because h/s is a ratio of affine functions of s. The respective ranges of |outgoing j| are 55.08–58.58, 149.35–151.46, 367.71–375.81 and 641.85–654.47. Only the ground-to-ground conversion overlaps the specified backward band, −80 through −32.

This gives a quantitative requirement for an inelastic rescue. Holding the n=1 carrier, whole reference action and #391's desired outgoing momentum fixed requires a final proper mouth mass of 1.01236, from initial mass 1. This follows by evaluating the invariant mass of the remaining energy and momentum after the outgoing ray is removed. An internal mouth excitation could carry the difference if it can store the energy at the encounter and release it consistently on the catch leg. Its dynamics remain open.

## Moving receiver driven by B

The computation starts with the loaded B and empty strip of #396. The model supplies a reciprocal reactive interaction for A with Hamiltonian λ times the squared modulus of its local port amplitude. The port is a normalized separable superposition of the original incident spectrum and equal Gaussian lobes about j = ±56 in the ground mode. The two groups receive equal squared weight. Both mouths move. Each interaction step evolves the field unitarily and integrates the force from the position derivative of the same Hamiltonian. The receiver contains no sink, clock switch or assigned kick. Removing hard channels keeps the surviving matrix elements fixed. Interference and source feedback make the two restricted runs nonadditive.

| Receiver | Backward soft action at reflection | A impulse at reflection | Backward soft action at reunion | A impulse at reunion |
| --- | ---: | ---: | ---: | ---: |
| Off | 0% | 0 | 0% | 0 |
| All, λ=24 | 0.104% | +0.0000250 | 2.429% | +0.0006161 |
| All, λ=96, fine | 2.067% | +0.0005734 | 13.383% | +0.0039578 |
| Hard ground only, λ=96 | 3.511% | +0.0010758 | 8.630% | +0.0023513 |
| Hard excited only, λ=96 | 0.384% | +0.0001010 | 1.665% | +0.0005005 |
| All, λ=384, original resolution | 29.930% | +0.0103973 | 31.874% | +0.0099446 |

Fractions are net field occupations relative to B's initial action, so they can decrease. The nominal reflection epoch is 4.924733. Each reunion uses that run's evolved exterior positional crossing. The refined λ=384 control gives 32.115% returned action and impulse +0.0100273 at reunion. The goal requires at least 90% returned action and impulse within 5% of +0.026377 together at the measured deadline. In the excited-only control the kick is within 2e-8 of zero at 4.78. After that time A's speed exceeds 0.8606 while every retained excited hard mode has angular speed at most 0.8577. The positive *net* kick therefore builds during the swept encounter. This finite-duration result includes continuing source exchange and interaction energy. It measures a different process from an isolated on-shell conversion at one event. With no ±150 channel retained, this positive transfer into the ±56 band would be reduced by any competing exit; a control with an equal-weight ±150 ground band has not been run.

Doubling primary resolution changes reunion action by 0.00303 percentage points and impulse by 0.000000635. The fine primary maximum residuals are 4.3e-12 in normalized action, 7.7e-14 in canonical momentum and 3.7e-6 in conformal energy after background work. Tests independently compare the integrated force to the field momentum change and verify both outgoing mass shells and vertex momentum conservation. Additional diagnostics after the frozen protocol include the wavenumber interval, the 4.78 checkpoint and a refined strong-coupling control.

The port weights, coupling and retained soft continuum approximation are supplied inputs. In particular the truncated receiver omits the allowed −150 conversion and the fast positive specular output near +1514 of the first excited band. It measures transfer into the desired band in this model. An efficiency for a physical throat would require couplings to all competing channels and a directional aperture derived from geometry. The returned occupation also leaves propagation to B, capture and antipodal recombination unverified.

[Protocol](swept_mode_recoil_protocol.md) · [Numerical archive](../experiments/closure_ledger/runs/20261204_swept_mode_recoil/result.json)

Run from the repository root with `OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.antipodal_network.swept_mode_recoil`. Run the vertex and force checks with `python -m unittest discover -s tests -p test_swept_mode_recoil.py`.
