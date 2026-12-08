# Cold standing shell at 99.9% of the electrovac turnaround clock

The cold standing shell still contracts at 99.9% of the electrovac turnaround time. Its center mass shows no resolved growth between 99% and 99.9%. Only the fixed sphere passes the pre-registered finite-interval decay test. The late transmitted slopes depend strongly on resolution as the extraction ray enters the last radial grid interval. The horizon exponent and the eventual fate of the loaded neck remain open.

Ledger label `REGISTERED_FINITE_CLOCK_TRANSMISSION`. The original 99% archive and its window drift were known when [the extension protocol](cold_transmitted_flux_protocol.md) was committed at `1178b51`. We evaluate the loaded observer at the proper time corresponding to each fraction of the vacuum turnaround time. The table gives the center mass gain and its signed areal velocity $U=dr/d\tau$.

## Proper-clock checkpoints

| Exterior cells | Clock fraction | Matched $v_R$ | $U$ | $U-U_{vac}$ | Center mass gain |
|---:|---:|---:|---:|---:|---:|
| 768 | 0.990 | 795.9705 | -1.005190211e-04 | +6.935255e-07 | 2.58978594e-08 |
| 768 | 0.995 | 912.3172 | -4.975569138e-05 | +8.570153e-07 | 2.58978898e-08 |
| 768 | 0.999 | 1271.7921 | -9.135297374e-06 | +9.876557e-07 | 2.58978427e-08 |
| 1,536 | 0.990 | 795.9832 | -1.004214622e-04 | +7.910844e-07 | 2.67638677e-08 |
| 1,536 | 0.995 | 912.7448 | -4.965264505e-05 | +9.600616e-07 | 2.67638827e-08 |
| 1,536 | 0.999 | 1279.7732 | -9.027882137e-06 | +1.095071e-06 | 2.67638792e-08 |
| 3,072 | 0.990 | 795.9272 | -1.004098547e-04 | +8.026919e-07 | 2.68181743e-08 |
| 3,072 | 0.995 | 912.7202 | -4.964069081e-05 | +9.720158e-07 | 2.68181713e-08 |
| 3,072 | 0.999 | 1280.3440 | -9.015654168e-06 | +1.107299e-06 | 2.68181742e-08 |

At 99.9%, the 3,072-cell event is at $\tau=1.5594622675$, $r=0.6292801022$ and extraction label 1337.7446. The exact vacuum speed is -1.012295309e-05. The load offsets 10.94% of the vacuum contraction. At 1,536 cells the no-load run differs from the exact velocity by 5.09e-10 and has mass gain 0.00e+00.

The 1,536-to-3,072-cell difference at 99.9% is 0.202% in center mass and 1.1% in the velocity correction. Doubling the interior replay spacing from 0.32 to 0.64 at 3,072 cells changes these by 1.02e-05% and 0.138%, respectively. Grid differences are sensitivity measures.

On the fine grid the mass changes by -8.189e-17 from 99% to 99.9%. At 99.9% the radial and time-flux mass integrals give 2.6818174458e-08 and 2.6818005488e-08, compared with the primary 2.6818174250e-08. These paths share the exterior feed. The center mass shows no resolved growth over this interval.

## Decay on matched ingoing cones

The sphere time is the originating time of each cone. On the extraction ray and on the reflection orbit we evaluate the incoming scalar partial $\theta/(r^{3/2}dv_R/dp)$. The sphere records the derivative at fixed radius. Reflection makes the total derivative along the center a different observable. Over the fit interval the fine-grid clock Jacobian ranges from 0.995755 to 0.999804. The denominator of all reported slopes is $\kappa_-=0.006484830$ and $\kappa_+=0.006356178$.

| Sphere-time window | Sphere β (1,536 / 3,072) | Ray β (1,536 / 3,072) | Center β (1,536 / 3,072) |
|---|---:|---:|---:|
| 880–1000 | 1.00456 / 1.00457 | 1.03285 / 0.99584 | 1.00636 / 0.99123 |
| 1000–1120 | 0.99508 / 0.99509 | 0.89921 / 1.01567 | 0.95571 / 1.00361 |
| 1120–1240 | 0.99070 / 0.99071 | 0.56967 / 0.79869 | 0.80107 / 0.91454 |
| 1240–1360 | 0.98868 / 0.98869 | 0.15242 / 0.22351 | 0.50386 / 0.60192 |

![Cold matched-cone scalar traces and decay rates](../experiments/closure_ledger/runs/20261130_cold_transmission/extended/transmitted_flux.svg)

The plot uses interpolated data every two sphere-time units for display. Fits in the tables use the original samples. The dash-dot vertical line marks the fine-grid 99.9% checkpoint.

### Registered plateau checks

Three successive positive slopes must span at most 2%, each must agree within 1% on the fine and medium grids, and the actual derivative amplitude must fall by at least two e-folds across the three windows.

| Location | Interval | Fine-grid spread | Max grid difference | e-folds | Pass |
|---|---|---:|---:|---:|---|
| sphere | 880–1240 | 1.399% | 0.001% | 2.327 | yes |
| sphere | 1000–1360 | 0.647% | 0.001% | 2.315 | yes |
| ray | 880–1240 | 27.167% | 28.674% | 2.186 | no |
| ray | 1000–1360 | 354.425% | 31.806% | 1.583 | no |
| center | 880–1240 | 9.740% | 12.407% | 2.263 | no |
| center | 1000–1360 | 66.734% | 16.292% | 1.956 | no |

These tests concern a finite interval. A fit measured along the moving reflection orbit samples a different outgoing label on each cone. It cannot establish the decay on a fixed outgoing ray at the Cauchy horizon. The one-sided null mass flux at the 99.9% center event is 7.773508e-21 per unit sphere time. This is a null partial at that event, distinct from the time derivative of mass along the center.

## Numerical boundary and interpretation

On the original 3,072-cell strip the outgoing ray reaches the lower numerical radius between T=1288.32 and T=1288.64. The solver then raises `extraction ray outside strip`. The retained T=1280 prefix reaches $v_R=1222.62$ and $\tau=1.55917509$. It covers 99.5%. Reaching 99.9% requires the extended strip. At 99% the domain change shifts fine-grid mass by 9.74e-06% and the velocity correction by 0.000284%. At 99.5% it shifts mass by 2.03e-05% and the velocity correction by 0.000235%. The extended strip keeps both radial boundaries outflow and reaches $v_R=1382.57$ on the ray.

By $v_R=1240$ the ray is 0.53 fine-grid intervals above the lower boundary. By 1360 it is 0.09. The last fits include interpolation within the near-boundary stencil. Their resolution dependence must be assessed independently of the mass convergence.

A finite mass and a contracting center at these proper times settle neither the asymptotic mass nor a later zero of the velocity. An SCC inference would also require control of the horizon clock and transmitted asymptotic flux as described in the protocol.

## Reproduce

The six late native-sample CSVs preserve signed derivatives for all three resolutions. Running the full field replay also generates a local fine-grid transport CSV with the clock Jacobian, both squared scalar partials, both null mass fluxes and the center mass and velocity. The plateau and plotting modules can run directly on the archived CSVs and summaries.

To regenerate the exterior fields and replay the characteristic interior from the repository root, use the following commands. The original domain at T=1440 has an extraction-boundary stop. The prefix and extended domains reproduce the archived finite results.

~~~sh
export OPENBLAS_NUM_THREADS=1
for domain in prefix extended; do
    for cells in 768 1536 3072; do
        python -m experiments.closure_ledger.gravity.cold_transmitted_flux "$cells" --domain "$domain"
    done
    python -m experiments.closure_ledger.gravity.cold_transmitted_flux 3072 --domain "$domain" --replay-only --stride 2
done
python -m experiments.closure_ledger.gravity.cold_transmitted_flux 1536 --domain extended --vacuum
python -m experiments.closure_ledger.gravity.cold_transmission_traces
python -m experiments.closure_ledger.gravity.cold_transmission_plateau
MPLBACKEND=Agg python -m experiments.closure_ledger.gravity.plot_cold_transmission
~~~
