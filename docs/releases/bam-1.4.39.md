# v1.4.39: Dynamical Geometrodynamics

**From a static closed space with two necks to its nonlinear evolution.** Since v1.3.5, PRs #351–438, #440 and #441
have connected static balance, linear stability and nonlinear evolution. Two magnetic fluxes support a closed
space without dust. In a narrow window the slow modes oscillate with opposite energies. At a resonance they
can grow together. In a related model with a vortex field, a wave packet moves the geometry. For two launches,
a neck opens, reverses and contracts through its original radius.

All results are classical. They are numerical or conditional as marked, and each holds only in the scope printed next
to it.

![Measured contraction of the neck and the reversal of its transverse scale](https://raw.githubusercontent.com/davidmdrpi/geometrodynamics/f9ea3764f5f3bb80356e05b518d0ca489f5ab917/docs/vortex_focus.svg)

## Milestones

| Milestone | What is shown | What is not |
| --- | --- | --- |
| Closed space with two necks | A static solution of one action, without dust | The fields and their strengths are supplied. The antipodal rule is imposed, not derived |
| Spectral stabilization | The linear scans found narrow windows with no detected growth above the threshold. The two slow modes there have opposite energies | Stability against finite pushes |
| Nonlinear instability | Both modes grow from constrained data at the 2:1 resonance. They reach double amplitude in an exploratory extension beyond the registered endpoint | Changes that are not round, and the end state |
| Gravitating detector | The detector gains action as the geometry reacts. For both initially expanding launches the wave later recovers most of the packet energy | Lasting storage, or a space that stays bounded after the exchange |
| Neck contraction | Followed to 2⁻²² of the initial radius on a local patch | A singularity, a horizon, a collapse of the whole space, or the absence of a later bounce |
| Characteristic energy | A conditional bound on the electric curvature forcing | That the computed solution meets the conditions |

## Verified results

The table is generated from the archived JSON files. The [evidence index](https://github.com/davidmdrpi/geometrodynamics/blob/v1.4.39/docs/releases/bam-1.4.39-evidence.json)
gives the file, position, format, commit and test for every number. CI fails if a saved file or a printed value
changes. "Registered" means that the test was written down before its run. Registrations are Git commits, and some were
published only together with the results. "Exploratory" means that it was not registered.

<!-- BEGIN VERIFIED RESULTS -->
| Result | Verified measurement | Scope |
| --- | --- | --- |
| [Closed space with two necks, at rest](https://github.com/davidmdrpi/geometrodynamics/blob/db1795489ec9c94f350569cddaf9298710ddf8e6/docs/second_flux.md) | largest unused-equation error (b⁻²): **1.1e-10**; growth rate A: **0.0449**; growth rate B: **0.0656**; growth rate C: **0.0975** | Registered. A static solution of one action, without dust. The fields and their strengths are supplied and the antipodal rule is imposed. On all three registered necks one allowed small change still grows, at these rates. |
| [Narrow linear stability window](https://github.com/davidmdrpi/geometrodynamics/blob/db1795489ec9c94f350569cddaf9298710ddf8e6/docs/second_flux.md) | begins: **0.545464**; ends: **0.545540** | Exploratory. First flux q²/b⁴ at b = 0.1. No allowed growth above rate 0.001 was found for degree 0 to 8 and 0 to 4 waves around the circle, on one neck. Linear only. The balance needs the flux tuned to about one part in 10⁴. |
| [Opposite-energy slow modes](https://github.com/davidmdrpi/geometrodynamics/blob/412d7171cd05f0ffcbb2cd1568d837be5d3e1f02/docs/two_flux_krein.md) | slow mode: **-0.002658**; fast mode: **0.002577**; 2:1 resonance at b = 0.16, q²/b⁴: **0.55784177** | Registered. Signed kinetic coefficients M of the two slow round modes at b = 0.1, q²/b⁴ = 0.5455. At peak speed the quadratic energy is M times the squared rate of change of the log equatorial circle radius in the report’s units. Two fresh radii also gave opposite signs. |
| [Nonlinear growth at the resonance](https://github.com/davidmdrpi/geometrodynamics/blob/fbe55460a082bd8af53f5f1763610185bc0710a9/docs/two_flux_evolution.md) | slow gain: **1.9045**; fast gain: **1.9175**; slow gain, velocities reversed: **0.6621**; slow gain, detuned: **1.0216** | Registered. Free evolution of constrained data at launch amplitude 10⁻⁶, amplitude ratios at a fixed time. Round, reflection-even changes only. The detuned value holds at this amplitude; larger launches run away in exploratory runs. The end state is open. |
| [Vortex support against radial pushes](https://github.com/davidmdrpi/geometrodynamics/blob/db1795489ec9c94f350569cddaf9298710ddf8e6/docs/vortex_push.md) | resonant push that passes: **0.00128**; resonant push that doubles: **0.00160**; detuned push that passes: **0.00512** | Registered. Initial changes in log equatorial circle radius. A pass means neither mode doubled in either phase within eight slow periods. Smaller resonant pushes doubled later. The detuned upper limit is unresolved. |
| [Wave transfer with geometric backreaction](https://github.com/davidmdrpi/geometrodynamics/blob/bb9672b6d6d62025fa43e4a629a408e9a430da4d/docs/vortex_packet.md) | smallest: **0.7772**; largest: **1.0400** | Exploratory continuation. Detector action over initial wave action after one nominal exchange, J = 0.01 b³, four launches. The metric and all fields evolve. One exchange only: longer review runs at this size do not stay bounded. Not conserved shares, and not lasting storage. |
| [The packet comes back](https://github.com/davidmdrpi/geometrodynamics/blob/00da3661c72f2c8dd49a56aa1ab751c0f2a994d5/docs/vortex_return.md) | phase 0 (%): **90.1**; phase π/2 (%): **91.9** | Wave share of the packet energy at the strongest return, circle initially expanding. The registered verdict over all launches is unresolved, because both contracting launches lost accuracy. No evidence of retention. |
| [Neck opens, reverses and contracts](https://github.com/davidmdrpi/geometrodynamics/blob/621e1a951b1db954b01f904248e46dc391302d00/docs/vortex_opening.md) | peak, phase 0: **14.7056**; peak, phase π/2: **14.6983**; curvature, phase 0: **4.252e+15**; curvature, phase π/2: **4.272e+15** | Exploratory. Largest neck radius over initial radius b, and b⁴ times the Kretschmann scalar at 3b inward (fine grids). Only launches with the circle first contracting. A separate solver reproduces the reversal. |
| [Neck contraction followed to 2⁻²² b](https://github.com/davidmdrpi/geometrodynamics/blob/e77cd23c3528f9829dbd4c2c33f81c2edbecf830/docs/vortex_focus.md) | smallest radius / b: **2.384e-07**; transverse reversal / b, phase 0: **2.80585e-05**; transverse reversal / b, phase π/2: **9.40553e-06** | Smallest radius common to the final runs, 2⁻²² b, and the radius where the transverse scale reverses. Local patch without the whole-space energy check. The first phase-0 sequence failed at 2⁻²⁰ b and was repeated with finer refinement. A separate solver confirms the contraction to b/4 only. No singularity is shown. |
| [Cost of the forces left out](https://github.com/davidmdrpi/geometrodynamics/blob/3b7dab83e7aa4b22c84d176720fb3f6bd6f26f81/docs/vortex_bounds.md) | physical estimate, fine grid (%): **0.00011**; largest with numerical terms (%): **0.0847** | Estimated cost relative to the inward margin from b/16 to 2⁻²² b, phase π/2. Numerical discrepancies dominate the largest total. Continued contraction requires two unproved spatial estimates. |
| [Characteristic energy estimate](https://github.com/davidmdrpi/geometrodynamics/blob/1af243ce95fab1285c06567511efa0013f720287/docs/vortex_characteristic.md) | weighted integral bound (rounded up): **4.341e-5**; minimum grid spacing / disk radius: **3.01e+07**; conditions verified on the continuum: **false** | The allowance is 2 × 10⁻⁴. The estimate assumes initial flux regularity and control of the metric and scalar. The minimum spacing ratio covers all eight replays. None resolves the disk. |
| [Exchange on a smooth neck](https://github.com/davidmdrpi/geometrodynamics/blob/fc09e56f3a8b695b329ee20028b302c0a3afe0bd/docs/smooth_neck.md) | smallest share: **0.9739**; largest share: **1.0157** | Registered. Detector action divided by initial packet action at the exchange time. This ratio can exceed one because the conserved quantity is energy. The volume is fixed, the scalar, vector and coupling are supplied, and the exchange is reversible. |
| [Neck keeps the action while the volume grows](https://github.com/davidmdrpi/geometrodynamics/blob/377b2a3a79a56f41a6281edff0bafc487225944c/docs/kept_action.md) | smallest kept share: **0.9948**; smallest detector share: **0.9412** | Registered. A 0.1 b³ packet starts in a coupled mode with 1–12% of the action already in the detector. The retained mode is mostly detector. The empty volume is assumed balanced at every size. Retention lasts until the next wave arrives. |
| [Antipodal refocusing is redshifted](https://github.com/davidmdrpi/geometrodynamics/blob/d8da40ba25fbfdb04f9905f25d7833b23ac8ae7c/docs/antipodal_redshift.md) | delivered: **0.1669**; scale factor ratio: **0.1716** | Registered, confirmed. Energy delivered at the antipode over energy emitted, minimal coupling in four space dimensions, emission at π/4. Linear test field on a prescribed closed universe. |
| [Splitting law for a Klein handle](https://github.com/davidmdrpi/geometrodynamics/blob/c1c631b94e030cb3f2026a97e2aff45b72332343/docs/klein_exact_neck.md) | largest error (%): **0.73** | Registered, confirmed on 14 held-out cells with nothing fitted. Largest relative error of the predicted splitting. Classical scalar on a two-dimensional surface. |
| [Antipodal transport as a complex structure](https://github.com/davidmdrpi/geometrodynamics/blob/77dbdc5da5ade893f641efb2ce9e5067704c741f/docs/antipodal_complex_structure.md) | lowest: **1.007**; highest: **1.132** | Registered. Free conformal scalar. On a finite handle with neck radius b, the norm first turns negative at this frequency times b. It does not derive ħ, the Born rule or interactions. |
<!-- END VERIFIED RESULTS -->

## Limits

- **Round changes only.** All nonlinear runs keep the sphere and the circle round and are symmetric about the equator.
  Whether other changes grow during the contraction is not known.
- **What the independent check covers.** A separate finite-difference solver, run during review, confirms the opening,
  the reversal and the contraction down to b/4. It does not reach the transverse reversal near 10⁻⁵ b or 2⁻²² b. It is
  not part of the archive.
- **One exchange only.** In longer review runs, packets of 0.01 and 0.001 b³ do not leave the space bounded: the neck
  opens or the circle runs away. A packet of 0.0001 b³ stays bounded for 14 exchange times. These runs are exploratory
  and not in the archive.
- **Local checks at small radius.** Below about 6b the contraction runs on a local patch. The energy check for the whole
  space ends there. The constraint errors stay small relative to the growing terms, but not in absolute size.
- **The whole space.** In the review run the equatorial sphere stays near 7.28 b while the neck shrinks from b to b/4.
  So the runs do not show that the whole space collapses.
- **Unresolved spatial derivatives.** #437 assumes bounds at the axis. For its electric term, #438 instead requires
  initial flux regularity and control of the metric and scalar on a shrinking disk. From 2⁻¹⁹ b through 2⁻²² b,
  even the smallest ratio of grid spacing to disk radius exceeds 30 million.
- **The windows are delicate.** In the pure two-flux window a circle change of about 0.002% already runs away in
  exploratory runs close to the resonance. With the vortex field larger pushes pass, but at resonance only for a limited
  time.
- **Not derived here.** No discrete events, probabilities, Born rule or ħ. The supporting fields, masses and couplings
  are chosen.

## Other work in this release

- **Klein and Alice handles (#351 to #362, #370).** Charge pairing, exchange between mouths and a splitting law without
  fitted numbers. The first splitting threshold and the zero-defect claim for exchange under depletion were refuted.
- **Records and closed histories (#363 to #368, #384, #385).** Two-time selection of a single record does not give Born
  frequencies. A Lean proof shows where a least-action history does not exist.
- **Necks in five dimensions (#369, #371 to #380).** Loading and decay near a cold charged horizon.
- **Antipodal recoil cycle (#386 to #402, #406).** Recoil, reflection and reunion of two mouths. Several steps are
  assumed, and a growing mode was found in the real converter.
- **A supported throat under strong drive (#408 to #413).** Time refinement converges through time 8 on two grids.
  Spatial convergence and pinch-off remain open.
- **Antipodal detectors (#415 to #427).** The antipodal map acts as a complex structure on the free conformal field. A
  space with a handle cannot satisfy the antipodal rule exactly. The holonomy detector and the first flux detector stay
  unresolved under their registered rules. Three registered predictions for the moving charges failed.

The [changelog](https://github.com/davidmdrpi/geometrodynamics/blob/v1.4.39/CHANGELOG.md) lists each study with its
failed predictions and corrections.

## Changes that affect existing code

- NumPy 2.0, SciPy 1.13 and Matplotlib 3.8.4 are now the oldest supported versions.
- `kretschner_hayward` returned wrong values and is corrected. Schwarzschild now gives 48 M²/r⁶.
- `throat_du_dr` now converges with the grid, so its values change. For l = 1 it is about 1040.8 at the default offset.
- `integrate_radial_geodesic` reports an `outcome` in place of `is_complete`.
- `rstar_to_r` raises an error for input that is not finite.

## Next: regularity through the coupled equations

To test the hypotheses of #438 numerically, we need an earlier slice. The table divides the disk radius 3T by
the conformal grid spacing at the axis for the final runs. These approximate ratios can be fractional.

| Neck radius | Fine grid, both phases | Coarse grid |
| --- | ---: | ---: |
| 3b | 52 | 26 |
| 2b | 18 | 9 |
| b | 3 | 1.5 |
| b/2 | 1 | 0.5 |

R = 3b is a candidate for a convergence study. The cell counts alone cannot establish accuracy through four
spatial derivatives. The estimate also assumes that the transverse scale already contracts. At 3b its logarithmic
expansion rate is still about 0.39 times the inward logarithmic rate. The new argument has to cross the reversal
near 10⁻⁵ b.

## Reproduce

```sh
python -m pip install -e '.[dev]'
python scripts/verify_bam_foundations_release.py --release 1.4.39
OPENBLAS_NUM_THREADS=1 python scripts/verify_bam_foundations_release.py --release 1.4.39 --tests
python -m experiments.closure_ledger.vortex_disk_resolution
```

The first check needs only the standard library and also works in the unpacked evidence bundle. The second reruns the
tests behind the table. The third prints the resolution estimates. The latter two commands need the repository.
For the older capstone’s historical and test commands, include `--release 1.3.5` with the current verifier.
In a clone with full history,
`python scripts/verify_bam_foundations_release.py --release 1.4.39 --source-ref COMMIT`, with the `source_commit` from the
index, also compares every archived file with the commit it came from.

The release carries a wheel, an evidence bundle and `SHA256SUMS`. The bundle holds the archives behind the table, all
runs of #430 to #438, #440 and #441, their protocols, reports and figures. [v1.3.5](https://github.com/davidmdrpi/geometrodynamics/releases/tag/v1.3.5)
and its evidence remain unchanged.

To cite the software use [CITATION.cff](https://github.com/davidmdrpi/geometrodynamics/blob/v1.4.39/CITATION.cff). The DOI
[10.5281/zenodo.20225786](https://doi.org/10.5281/zenodo.20225786) covers all versions.
