# A patterned aperture restores backward conversion, but B re-emits most of its catch

**The joint return test failed.** At v = 0.802 a passive 29-strip reflector supplied a net 90.846% of initial action to the backward soft band by reunion. Only 65.943% was still in that band. B removed a net 24.903%, put 22.467% into the forward soft band and retained 2.436%. A received 89.67% of the desired impulse and B's catcher received 55.71%. Neither impulse came within 5% of its target. The strongest storage on this orbit was 6.91% with a point reflector.

[Protocol](phase_matched_aperture_protocol.md) · [Parent model](closed_itinerary_exits.md) · [Registered runs](../experiments/closure_ledger/runs/20261208_phase_matched_aperture/result.json) · [Exploratory runs](../experiments/closure_ledger/runs/20261208_phase_matched_aperture/duty.json)

## A fixed pattern carried by A

The previously exploratory #400 orbit at 0.802 was fixed before this experiment. The Hamiltonian, initial data, both signs of each band, K = 0.025, hard and soft couplings 192, reflector strength 384, mass response and first positional reunion rule are unchanged. Only the distribution of translated ports on A changes. For normalized nonnegative weight ρ and mode weights w, the angular interaction matrix is

$$
M_{jl}=w_j w_l e^{i(l-j)q_A}\,\widehat\rho(l-j),
\qquad \widehat\rho(d)=\int \rho(x)e^{idx}\,dx.
$$

This is a positive semidefinite average of rank-one matrices with trace one. Each pattern travels rigidly with A in the optical coordinate. The pattern provides no independent time drive or prescribed impulse. The solver applies the Hermitian exponential and assigns A the opposite change of field momentum. Changing the local density at fixed integrated strength allows higher local peaks. It does not hold the peak response fixed.

The carrier change +1024 → −111 needs harmonic Q = 1135. The uniform aperture gives sinc(QW), with W = 0.08 and sinc(x) = sin(x)/x. The cosine profile weights the aperture by 1+cos(Qx+φ), normalized by its integral. The array places equal rectangular strips at x = 2πn/Q for n = −14,…,14, each a quarter period wide. At Q the center phases agree exactly. The normalized coefficient is sinc(π/4) = 0.900316 regardless of the number of complete strips. The matrix element alone cannot predict transfer across a finite packet.

## Registered comparison

All action entries use the initial action as denominator. Net A counts signed changes of backward soft occupation during A's substeps. Peak backward is a maximum instantaneous occupation. The last two columns divide the final impulses by their signed targets +0.02770851 and −0.00270851. The catcher target excludes the kick from B's original emission.

| Profile at 0.802 | Carrier magnitude | Net A into backward | Peak backward | Peak stored | Stored at reunion | A impulse | B catch impulse |
|---|---:|---:|---:|---:|---:|---:|---:|
| Uniform | 0.00332 | 0.02264% | 0.02357% | 0.00516% | 0.000194% | 1.85% | 0.0062% |
| Cosine, centered | 0.50008 | 55.798% | 50.644% | 6.648% | 0.397% | 57.05% | 27.57% |
| Cosine, phase π/2 | 0.50159 | 57.113% | 51.575% | 6.724% | 0.423% | 57.57% | 28.12% |
| Cosine, phase π | 0.49675 | 56.317% | 51.081% | 6.675% | 0.372% | 57.09% | 28.18% |
| Cosine, phase 3π/2 | 0.50159 | 55.411% | 50.498% | 6.651% | 0.391% | 56.82% | 27.51% |
| Q−79 | 0.00449 | 1.121% | 1.338% | 0.168% | 0.00670% | 14.77% | 0.293% |
| Q+79 | 0.00477 | 2.139% | 2.559% | 0.402% | 0.02253% | 7.09% | 0.861% |
| Forward match 913 | 0.02043 | 0.242% | 0.353% | 0.202% | 0.00451% | 9.25% | 0.290% |
| 29 strips | 0.90032 | 90.846% | 66.174% | 9.933% | 2.436% | 89.67% | 55.71% |
| Point | 1 | 55.829% | 40.442% | 32.306% | 6.911% | 37.71% | 69.10% |

Centered cosine, array and point use 32768 steps per nominal contraction. Other entries use 16384. The matched cosine beats both detunings and the forward control in net backward conversion at every tested phase. The point couples strongly to both directions. Its higher storage comes with much smaller A recoil than the array. No profile meets the joint 90% storage and two impulse requirements.

With B's catcher disabled, the uniform, cosine and array runs leave 0.0422%, 33.04% and 63.75% in the backward band at reunion. A can generate a substantial backward field without the catcher. Enabling the catcher also changes A's net conversion through the coupled dynamics. Setting A's strength to zero eliminates the soft signal altogether.

At half speed the target is −336, hence Q = 1360 and 35 strips fit. Uniform, cosine and array give net A contributions of 0.0283%, 16.10% and 38.16% and final storage of 0.00673%, 4.69% and 8.44%. This comparison orbit still fails #400's separate stationary transmission screen.

## What B actually does

For the refined quarter-duty array, the initial backward and forward soft occupations vanish. We accumulate the backward change caused by A, infer B's backward contribution by subtracting A's contribution from occupation, and independently sum the forward change at B's soft rotations. B's soft oscillator exchanges only with these two bands. Its two signed changes plus storage must sum to zero. The worst discrepancy across all archived snapshots is below 3 × 10⁻¹³.

| Snapshot | η | Net A into backward | Net B out of backward | Net B into forward | B stored | A kick | Catch kick |
|---|---:|---:|---:|---:|---:|---:|---:|
| #400 impulsive reflection time | 4.543636 | 80.832% | 22.780% | 14.027% | 8.753% | +0.022207 | −0.001012 |
| B center crosses A's nominal far edge | 4.548034 | 81.848% | 28.454% | 18.530% | 9.924% | +0.022683 | −0.001293 |
| Evolved reunion | 5.235227 | 90.846% | 24.903% | 22.467% | 2.436% | +0.024847 | −0.001509 |

The middle snapshot was added after the first run. It uses q_A−q_B−2π = W, the edge of the design interval. The outermost strip ends slightly inside it. **After this crossing B is a net source into both signs**, supplying 3.55 percentage points backward and 3.94 forward while its storage falls by 7.49 points. The finite Fourier bands have spatial tails. This timing comparison cannot identify a clean detached pulse completing a round trip. Net exchange also differs from cumulative positive flux. The 90.846% figure is neither a single-pass reflection probability nor storage efficiency.

## Exploratory strip widths and count

After the registered scan, the same orbit was run with 29, 21 and 13 centered strips and duty fractions 1/4, 1/8 and 1/16 at fixed Q and integrated strength. The width in this archive is the actual outer edge of the last strip. The best A impulse, refined at 29 strips and 1/8 duty, was 90.83% of target with 92.07% net conversion, 60.81% of the B kick and 2.742% stored. The highest coarse storage in this extra grid was 5.27% at 21 strips and 1/16 duty. Increasing the harmonic coefficient alone did not close the cycle.

## Scope and checks

The experiment supplies an angular pattern, a reciprocal optical offset and B's matched soft line. It does not derive a throat metric, solve moving Ellis scattering, or demonstrate fusion in the field evolution. The small change on halving the step tests time discretization within fixed angular bands. It gives no continuum guarantee. An informative next comparison would isolate whether B can retain an arriving negative-band packet with the same bandwidth and recoil when A is absent, then reconnect the two mouths.

Independent quadrature checks both real and complex profiles. The uniform run reproduces #400. On the three registered refinements, final storage, both impulses and A's net backward contribution change by less than 0.5% relative. Across the registered rows, sampled normalized action and momentum errors stay below 3.1 × 10⁻¹² and 5.1 × 10⁻¹⁴ respectively. The maximum work-corrected energy residual falls from 1.33 × 10⁻⁵ to 3.35 × 10⁻⁶ on primary refinement. As in #400 these errors are sampled every 16 steps.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.closure_ledger.antipodal_network.phase_matched_aperture
python -m experiments.closure_ledger.antipodal_network.aperture_duty
python -m unittest discover -s tests -p 'test_phase_matched_aperture.py'
python -m unittest discover -s tests -p 'test_itinerary_exits.py'
python -m unittest discover -s tests -p 'test_two_mouth_boomerang.py'
~~~
