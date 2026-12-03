# Where B's emitted field meets A

In the four-transverse-mode scalar strip, the strong source discharges at the right place and time to put a field maximum at the edge of A's angular aperture. Most of the action moves too slowly in angle to overtake A. The primary moving load collects **7.168%** of the initial action by positional reunion. The pre-registered 90% gate fails for both source couplings.

![Strong-source spacetime profile](../experiments/closure_ledger/runs/20261203_emitted_packet_profile/g96_profile.svg)

The plot integrates positive angular modes over the full strip depth. Zero angle is A's optical position. The cyan strip marks its angular width and the dashed curve tracks B's strip port. The two vertical lines mark the archived reflection time and the evolved exterior reunion. The port-coordinate offset in #391 means optical alignment and exterior reunion are different events.

## Position and time

All percentages below use B's initial action as denominator. The first five measurements in each row use a transparent A at source coupling 96. The last column uses a separate evolution with the primary load active.

| Event | Conformal time (transparent run) | Field action | Full-depth positive-mode peak relative to A | Action in the entire finite aperture | Overtaking sector, whole strip | Cumulative primary collection |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Archived emission | 4.915811 | 99.418% | +0.080 rad | 8.009% | 17.518% | 1.387% |
| Archived reflection | 4.924733 | 87.226% | +0.092 rad | 4.293% | 11.835% | 1.942% |
| Evolved exterior reunion | 5.235570 | 94.016% | +0.049 rad | 2.825% | 11.667% | 7.168% |

B's optical center passes A at 4.914254. Primary collection peaks at 4.915138 at 0.740 initial actions per conformal time. By emission, 99.410% of the initial action has positive angular wavenumber. The four positive transverse sectors carry 17.518%, 48.982%, 28.736% and 4.174%. At that time A moves at 0.892 in conformal strip units. At the central angular wavenumber 1024 the transverse ground mode moves at 1, while the first excited mode moves at about 0.852. Only the ground band can overtake A at these three events. A positive phase winding therefore does not specify which side of a moving aperture receives a packet.

The position peak lies at the angular edge to within the grid resolution. The finite window covers only the outer quarter of the strip. At emission the overtaking field by itself has 2.603% of the initial action in that window. Projected and unprojected window densities include different interference terms and need not be ordered. The peak offsets and window overlaps use event snapshots within one time step. The collected fractions use interpolation to the deadlines and, in the loaded run, its own reunion at 5.235563.

## Receiver controls

| Source or load | Collected by nominal reflection | Collected by evolved reunion |
| --- | ---: | ---: |
| Actual B, coupling 24, primary | 0.092% | 6.441% |
| Actual B, coupling 96, primary | 1.942% | 7.168% |
| Rate 8 / 128, coupling 96 | 0.520% / 6.013% | 3.298% / 9.773% |
| Angular half-width 0.04 / 0.16, coupling 96 | 1.071% / 3.053% | 4.839% / 10.579% |
| Full strip depth, coupling 96 | 6.011% | 9.771% |
| Admit all lab-positive modes, coupling 96 | 15.729% | 52.326% |
| Prepared ground-mode packet, B off | 76.850% | 85.979% |
| Empty source and strip | 0% | 0% |

The strong primary first reaches 1% at 4.910399. Neither primary reaches 10%. Admitting positive modes that A can overtake substantially increases collection. That change tests the receiver's direction of incidence. Even the intentionally focused calibration pulse falls short of 90% at this rate and aperture. Its 85.979% finite-load collection and #395's 60.302% free point crossing are distinct observables. A 90% failure for B alone would be inconclusive about the best possible collector.

## Model and verification

The source, both signs of angular wavenumber, recoil on B, modal weights and background come from #393. Initial field phases arise from emission. The free A trajectory and stored action at B come from #391. The reconstructed density is the squared Fourier sum at each angle, summed over orthogonal normal modes for the full-depth plot. For the finite aperture, the Fourier and Neumann window matrices retain cross terms. In A's angular frame the matched load evolves the projected field with generator −κ P M P / 2. Here M is the rectangular window compressed to the retained basis and P admits modes with j/Ω greater than A's angular velocity. Removed action accumulates at κ times the expectation of P M P. Angular direction selection is a spectral assumption. This strip load has a prescribed trajectory and supplies neither reflected radiation nor a force on A.

Using 16,384 and 32,768 steps per original #393 interval changes the strong primary reunion collection by 0.000159 percentage points and the reunion time by less than 0.00000046. Both time grids put the event peaks in the same 1,024-bin angular cells. Changing angular sampling from 256 to 1,024 shifts the reported strong-source peaks by at most 0.00614 rad. The largest normalized action-balance error across all runs is below 4.4e-12. The fine transparent field action, lab-positive action and B recoil reproduce #394's three archived deadlines to within 5.8e-12. Tests also compare the aperture to spatial quadrature and the density to a direct Fourier sum. These checks establish time and diagnostic convergence for the inherited finite spectrum. Transverse-band convergence and a self-consistent scattering/recoil trajectory remain open.

## Reproduction and archive

Run the following from the repository root with NumPy, SciPy and Matplotlib available.

```bash
MPLBACKEND=Agg OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.antipodal_network.emitted_packet_profile
python -m unittest discover -s tests -p 'test_emitted_packet_profile.py'
```

The archive includes the two spacetime maps, six angular cuts (each header gives its map time), four fine-grid time traces, and the event snapshots and controls. [Archive](../experiments/closure_ledger/runs/20261203_emitted_packet_profile/) · [Frozen protocol](emitted_packet_profile_protocol.md)
