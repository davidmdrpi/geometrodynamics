# Phase can change whether a ray reaches the pole

With identical initial stress, **7 of 3,900 comparable ray pairs exited
on opposite sides** by t = 6 in a numerical geometric-optics experiment.
Six pairs crossed the pole in both phases. In the seventh, the minus ray
turned back before crossing while the plus ray passed through. The first
solver failed its constraint checks. These results use the separately
specified higher-order calculation.

![Two pairs of independent trajectories. On the left both rays cross, on the right the minus ray never gets to zero.](../experiments/equal_stress/exits.svg)

## Two ways to switch

Launch inward from x = +0.30 on the same signed meridian of the existing
neck. Follow a null test ray with great-circle angular momentum J and
zero momentum about the shrinking circle. The first outward hit at
−0.30 counts as through, at +0.30 as returned. These are two local
detectors. The phase belongs to the driving fields. The photon starts
with the same local direction and energy in either geometry.

The [review of #460](https://github.com/davidmdrpi/geometrodynamics/pull/460#pullrequestreview-6570981535)
showed how beam area depends on the chosen endpoints. Here the readout
is a destination. We retain the [#461](neck_transmission_protocol.md)
coordinate $q = J \max(N/R)_{\rm static}/E_0$, from 0.96 to 1.04 in steps of
0.00002. The table lists samples, not continuous intervals.

| q samples | Count | Plus | Minus |
|---|---:|---|---|
| 0.97454–0.97458 | 3 | Through | Crosses and returns |
| 0.99392–0.99396 | 3 | Crosses and returns | Through |
| 0.99906 | 1 | Through | Returns without crossing |

At the registered example **q = 0.97456**, the rays first cross at
0.90309 and 0.90326. Plus exits through at 3.02857. Minus reaches
x ≈ −0.160 before turning back and exits at 4.52073. A separate
velocity integration on the spatial series recovers the two exit times
within 1.1 × 10⁻⁶. The largest change in exit time on refinement among
all seven switches is 7.7 × 10⁻⁷. Peak ray energy balance error is below
1.9 × 10⁻¹⁰. Removing the explicit filter at 1280 points changes no
exit labels in either phase and changes exit times by less than 3 × 10⁻¹⁰.

The prediction of at least one switch holds. **The five-consecutive-point
criterion fails** as anticipated. Four switches favor transmission in
plus, three in minus. The difference in through counts on the comparable
set is only one. This gives no evidence for large net transport of a
broad beam. All 4,001 fine-grid outcomes are accounted for below.

| Phase | Through | Return | Of returns, crossed first | Pending |
|---|---:|---:|---:|---:|
| Plus | 987 | 2,923 | 876 | 91 |
| Minus | 985 | 2,927 | 879 | 89 |

The score requires exits in both signs on both grids by 5.995, matching
sides across grids, exit times within 0.002 and energy balance within
10⁻⁵. A pending ray says nothing about permanent trapping. With coupling
off, the sampled optical histories coincide exactly. At the earlier
unequal-stress positive control q = 0.99448 the new calculation gives
a plus return at 4.5747905 and minus transmission at 3.1570770.

## Exploratory check of access to the pole

At **q = 0.99906**, minus exits on the launch side at 2.49069. Plus
first crosses at 2.69995 and reaches the opposite detector at 3.98535.
The independent velocity solver gives 2.4906945 and 3.9853580. Its
sampled minus path stays at x ≥ 0.156, far from the pole.

After seeing this isolated point we [rescanned](../experiments/equal_stress/access.json)
101 directions from 0.999010 to 0.999110 by 0.000001. Both grids give
12 consecutive examples of this behavior at q = 0.999050–0.999061
(53.96209°–53.96296° from inward radial). At 0.999049 both go through.
At 0.999062 plus crosses but has no exit by t = 6. This sets neither a
sharp upper boundary nor a new score on the original grid.

**Next physical test.** Evolve a finite-width wave on both backgrounds
and integrate signed flux at each detector with a work and remaining-energy
ledger. The angular scale here is very small. Diffraction and averaging
may erase the effect. This fixed-topology, round evolution does not test
long-term stability, nonradial backreaction or creation of a handle.

## Independent checks after registration

The [review of #462](https://github.com/davidmdrpi/geometrodynamics/pull/462#pullrequestreview-6576929756)
reports that at X = 100 the new 1280-point solver and 384-mode cosine
solver give identical exit labels for all 8,002 rays through t = 6.
Exit times agree within 4 × 10⁻⁷. This checks the late part of the
evolution at a lower driving energy.

In the reviewer's exploratory X = 150 scan, adding 1% energy at fixed
plus phase also flips q = 0.99906. It flips four exits in total.
Comparing several edges is more discriminating. At the last pole
crossing the phase shift in q is about −0.000019, close to −0.000016
from the energy increase. At the return edge near 0.994 the shifts are
−0.000074 and −0.000004, respectively. A single flip cannot identify
the cause.

If we count first crossings alone, the review finds **19** adjacent
differences at q = 0.999050–0.999068. The latest crossing is at 3.43
and the noncrossing rays have returned by 3.28. The smaller number 12
above additionally requires a confirmed through exit by the deadline.

## What was held fixed?

[#461](neck_transmission.md) answered the exit question for an inward pair
with the same integrated energy but different local stress. Here we use
the [#457 magnetic launch](incoming_neck.md) at 150 times the weak packet
energy. This changes the shape as well as the energy compared with the
175 pair. Only comparisons **within** each pair isolate its phase change.

The initial electric displacement Π is zero everywhere. Its rate is
±m R³ ∂xφ, with ∂tφ = ∂xφ common to both phases. The electric part of
the initial momentum density is proportional to Πₓ Πₜ and vanishes.
The remaining rate terms are quadratic in Πₜ. The shifted displacement
Π − hφ is identical initially. The matter stress, induced metric,
extrinsic curvature and magnetic adjustment therefore agree pointwise.
We check the full initial arrays and the metric and support field
accelerations at every evolution node.

There is a way to distinguish the phases at the next instant. In the
electric potential term the difference of the initial time derivatives
of (Π − hφ)² is −4 hφ Πₜ⁺. This alone does not predict the sign of a
late exit. At h = 0 the map Π → −Π is a symmetry throughout, giving a
null test of the entire optical history.

### Numerical method and failed attempts

The [first protocol](equal_stress_protocol.md) used a new local spatial
discretization of the same eight equations. On a uniform midpoint mesh
in conformal distance, extend all fields evenly at the pole. Reflect
the sigma angle and magnetic perturbation oddly at the equator and the
rest evenly. Use centered differences for both derivatives and the
existing pointwise nonlinear source in the variables s + 3r and w + 3r.
There is no spectral projection in the new evolution. The source,
equilibrium, launch, constraint equations and ray integrators are shared
with the earlier work.

The starting 16th-order spatial scheme with RK4 failed. Times of the
first sampled violation of the 10⁻⁶ limit were

| Points | Substeps per 0.001 | Plus | Minus |
|---:|---:|---:|---:|
| 1536 | 4 | 3.250 | 3.215 |
| 2048 | 5 | 2.290 | 2.345 |
| 2560 | 6 | 2.025 | 1.960 |
| 3072 | 8 | 1.670 | 1.580 |

The [failure archive](../experiments/equal_stress/failures.json)
includes both controls. The original two-grid test has **no score**.
The earlier failures on finer grids warned against interpreting this
as collapse. Trial velocity filters alone did not fix the return.
On 1536 points both rates 100 and 600 failed by t = 4.030 for plus.

In the [supplementary test](equal_stress_followup.md) we changed
the time integrator and spatial stencil before looking at any new
exits. We form spatial differences of the stored solution and its small
stage increment separately, then apply the factored derivative stencils.
We carry the roundoff remainder of each step into the next. This helps
when second differences of nearly constant fields are divided by Δx².

Use radius 16 (order 32), fixed DOP853 steps 0.001 and 0.0005 on
1280 and 1536 points, respectively, and subtract a 16th difference of
the velocities normalized to rate 40 at Nyquist. The rate on a fixed
wavenumber k is 40 sin¹⁶(k Δx/2), which tends to zero rapidly with
resolution. This modifies the finite-grid dynamics. At intervals of
0.005 we interpolate the fields to 5n/4 distinct midpoints, differentiate
spectrally, and evaluate the perturbation constraints. We also check
elementary flatness at the pole. These are numerical residuals, without
a continuum error bound.

A separate plus-phase diagnostic fixes 1536 points, stencil radius 12,
compensated arithmetic and no explicit damping. RK4 with four steps per
0.001 reached a largest scaled residual of 2.29 × 10⁻⁷ at t = 4 and
failed at t = 4.030 (2.20 × 10⁻⁶). Eighth-order stepping with two
steps per 0.001 gave 9.38 × 10⁻⁹ at t = 4 and reached t = 6. This
isolates sensitivity to the time discretization. It is not a measured
order of convergence.

### How far did the checks hold?

| Matched driving phase | Points | Max b² abs(C) | Max b² abs(M) | Max axis defect |
|---|---:|---:|---:|---:|
| Plus | 1280 | 4.84 × 10⁻⁸ | 1.50 × 10⁻⁷ | 2.30 × 10⁻¹⁰ |
| Minus | 1280 | 4.88 × 10⁻⁸ | 1.52 × 10⁻⁷ | 2.31 × 10⁻¹⁰ |
| Plus | 1536 | 1.72 × 10⁻⁸ | 7.75 × 10⁻⁸ | 2.31 × 10⁻¹⁰ |
| Minus | 1536 | 1.85 × 10⁻⁸ | 7.97 × 10⁻⁸ | 2.32 × 10⁻¹⁰ |

For either sign, grid differences through t = 6 in log tip radius and
log equatorial circle radius stay below 1.48 × 10⁻¹¹. The maximum
absolute log excursions are 0.0190 and 0.0184, respectively. The tip
is still open at the end. In both signs the original 512-mode solver
with velocity damping 20 passes through t = 3.985. Over that common
interval the log radii differ from the new fine calculation by less than
9.70 × 10⁻¹⁰. Summing the absolute coefficient differences bounds the
spatial discrepancy of the reconstructed log optical potential by
4.49 × 10⁻⁹ at the sampled times, and its rate discrepancy by 2.33 × 10⁻⁶.

### Reproduction

From the repository root, use a fresh directory for each command.
The histories are local scratch data. The [summary](../experiments/equal_stress/results.json)
uses sign order +, − and increasing grid size. The main replay also runs
the earlier 512-mode cosine solver and the undamped sensitivity check.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.equal_stress.probe /tmp/exits --workers 4
python -m experiments.equal_stress.access /tmp/exits
python -m experiments.equal_stress.baseline /tmp/original --workers 4
python -c 'from experiments.equal_stress.baseline import temporal; print(temporal())'
python -m pytest -q tests/test_equal_stress.py tests/test_neck_transmission.py
```

The first sampled violation in a failed evolution can depend on roundoff.
Compare physical observables and vetoes across platforms.
