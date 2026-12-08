# Ground-mode emission and interception

**Registered result: FAILED.** At the inherited coupling 96 the uniform width-40 source puts 39.54% of B's initial action through point A and 78.24% into the finite aperture by reunion, below both 90% gates. **Exploratory, after registration:** aperture drainage reaches 90.44% by reunion at supplied coupling 192, but only 14.15% by the archived reflection deadline; it falls to 75.18% with a 0.2-cosine depth imperfection.

A depth-uniform source excites only the transverse ground mode on the Neumann strip. That uniformity is an imposed source profile: realizing it with a localized mouth requires a mechanism for coherent coupling across the strip depth. At the inherited coupling 96, broadening the angular amplitude width to 40 delivers **39.54%** of B's initial action through the moving point A by reunion. The finite aperture collects **78.24%** in its separate loaded evolution. A prepared pulse with the same bandwidth and phases chosen to focus on A crosses the point at **90.488%**. The registered 90% criteria fail for B's dynamical emission at the inherited coupling.

| Source profile and angular width | Positive ground action at emission | Ground action crossing point A by reunion | Finite aperture collection by reunion |
| --- | ---: | ---: | ---: |
| Original transverse weights, 8 | 17.52% | 1.15% | 7.17% |
| Uniform, 8 | 18.27% | 6.89% | 48.04% |
| Uniform, 40, fine grid | 24.77% | 39.54% | 78.24% |
| Uniform plus 0.2 cosine, 8 | 18.79% | 6.42% | 44.45% |
| Uniform plus 0.2 cosine, 40 | 25.93% | 36.04% | 72.85% |

All fractions use B's initial action. The first two measurements use a transparent A. The last uses #396's rate-32, outer-quarter aperture and includes all overtaking modes. The distributed load can act before a packet crosses its center and alters the field feeding back on B. Each run uses its own evolved exterior reunion.

## Selection and timing

The overlaps of a depth profile 1 + ε cos(πz/L) with the orthonormal Neumann eigenfunctions, in measure dz/L, are 1, ε/√2, 0, 0 for n = 0 through 3. For ε = 0.2 the first excited mode takes 1.96% of the squared port weight. The occupation during resonant evolution can differ from that weight. The uniform actuator spans the full depth. Realizing it with a localized mouth requires a mechanism for coherent coupling across the strip.

The source starts with #393's loaded oscillator, equal real angular weights about ±1024 and an empty field. Field phases, release time and B recoil evolve. On B's initially loaded free trajectory, the bare n = 0 carrier resonance occurs at 4.94678, after the nominal emission at 4.91581. Radiation begins before resonance. This late bare resonance is the origin of the reflection-deadline shortfall that #399 examines. At the old emission time the fine uniform width-40 run has released 24.86%, compared with 99.42% for the original mixed source. By transparent reunion it has released 84.29%.

The transparent ground-mode current through A equals (1−v_A) times the squared magnitude of the coherent positive ground-mode Fourier sum at A, divided by 2π and initial action. The time integral counts crossing of A's trajectory while the extended source is active. The separate load integrates irreversible removal once. For a freely prepared ground pulse, independent spatial and current integrals agree within 3e-15. They give 60.302% at width 8 and 90.488% at width 40 by archived reunion. Only 1.18% of the actual width-40 source action crosses the point by the nominal reflection time.

At the original Ellis radius and reflection epoch, bare rest-frame reflectance exceeds 98.66% throughout the broader three-width ground band. Weighting by the positive ground spectrum at reflection gives 98.91% for the fine uniform run. This preserves #395's stationary diagonal scattering response. Computing a returned pulse and catch at B requires a time-dependent reflecting boundary with recoil.

## Source-strength follow-up

After the registered cases, vary B's coupling while keeping the uniform width-40 source, A's load and the original barrier radius fixed. The two measurements use separate evolutions.

| B coupling | Transparent ground current integrated by reunion | Finite-aperture capture by reunion |
| ---: | ---: | ---: |
| 48 | 16.55% | 48.41% |
| 96 | 39.54% | 78.24% |
| 144 | 38.50% | 89.86% |
| 192 | 31.08% | **90.44%** |
| 288 | 7.06% | 64.57% |

The distributed receiver crosses 90% for a supplied source coupling of 192. Capture at the archived reflection deadline there is only 14.15%. Coupling strength changes the timing and phase of emission, so increased late depletion alone cannot guarantee improved interception. The finite load removes the field over a region of nonzero extent and feeds back on B. Applying its cumulative capture percentage as an Ellis reflected fraction would require an explicit distributed conservative scattering calculation.

The post-scan candidate gives **90.427% capture** with twice the time resolution and **90.392%** with a four-width cutoff at the original resolution. B releases 99.882% and takes impulse −0.025929 at the fine loaded reunion (3.72% from the source target −0.025). Thus source discharge, source recoil and receiver drainage coexist by reunion in this example. The same 0.2-cosine imperfection reduces capture to **75.177%** at coupling 192. The narrow pass depends on transverse uniformity. The developing field under load can itself scatter between admitted transverse modes. Exact suppression by a uniform B describes the direct source term.

## Offset and numerical checks

An exploratory calculation integrates the transparent point current at 1,024 constant angular offsets, with fixed source, A velocity and reunion cutoff. At width 40, the maximum sampled fluence occurs at A's original position. The fluence is a trigonometric polynomial of degree at most 240. Its Fourier coefficients bound its second derivative. Half that bound times (π/1024)² bounds the possible increase between samples. Even allowing continuous offset, the maximum is **below 40.03%** for this time-discretized primary field. At width 8 the corresponding bound is 7.06%. A constant angular shift alone cannot close the deficit in this diagnostic.

Halving the time step changes the uniform width-40 point and aperture fractions by less than 0.003 percentage points each. Extending from three to four spectral widths changes the point fraction by about 0.10 percentage points and the aperture fraction by less than 0.003 percentage points. The maximum normalized action-balance error in the registered runs is below 4.6e-12.

[Protocol](ground_port_protocol.md) · [Numerical archive](../experiments/closure_ledger/runs/20261205_ground_port/)

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.closure_ledger.antipodal_network.ground_port
python -m experiments.closure_ledger.antipodal_network.ground_port_registration
python -m experiments.closure_ledger.antipodal_network.ground_port_strength
python -m unittest discover -s tests -p test_ground_port.py
~~~
