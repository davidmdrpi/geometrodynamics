# v1.4.0: Dynamical Geometrodynamics

**From a static closed space with two necks to its nonlinear evolution.** This release covers PR #351 to #438 since
v1.3.5, with the packet studies #440 and #441. In its main line (#428 to #438) the metric, the supporting fields and a wave packet evolve together. The space
is balanced, its slow changes grow, a packet moves it, and in some launches a neck opens, reverses and contracts.

All results are classical. They are numerical or conditional as marked, and each holds only in the scope printed next
to it.

![Measured contraction of the neck and the reversal of its transverse scale](https://raw.githubusercontent.com/davidmdrpi/geometrodynamics/f9ea3764f5f3bb80356e05b518d0ca489f5ab917/docs/vortex_focus.svg)

## Milestones

| Milestone | What is shown | What is not |
| --- | --- | --- |
| Closed space with two necks | A static solution of one action, without dust | The fields and their strengths are supplied. The antipodal rule is imposed, not derived |
| Spectral stabilization | Narrow windows in which no allowed small change was found to grow. The two slow modes there have opposite energies | Stability against finite pushes |
| Nonlinear instability | From data that satisfy the constraints, both modes double at the 2:1 resonance | Changes that are not round, and the end state |
| Gravitating detector | One exchange: a wave hands its action to the detector while the geometry reacts. In both launches resolved long enough the wave then takes it back | Lasting storage, or a space that stays bounded after the exchange |
| Neck contraction | Followed to 2⁻²² of the initial radius on a local patch | A singularity, a horizon, a collapse of the whole space, or the absence of a later bounce |
| Characteristic energy | A conditional bound on the electric curvature forcing | That the computed solution meets the conditions |

## Verified results

The table is generated from the archived JSON files. The [evidence index](https://github.com/davidmdrpi/geometrodynamics/blob/v1.4.0/docs/releases/bam-1.4.0-evidence.json)
gives the file, position, format, commit and test for every number. CI fails if a saved file or a printed value
changes. "Registered" means that the test was written down before its run. Registrations are Git commits, and some were
published only together with the results. "Exploratory" means that it was not registered.

<!-- BEGIN VERIFIED RESULTS -->
| Result | Verified measurement | Scope |
| --- | --- | --- |
| [Closed space with two necks, at rest](https://github.com/davidmdrpi/geometrodynamics/blob/db1795489ec9c94f350569cddaf9298710ddf8e6/docs/second_flux.md) | largest unused-equation error (b⁻²): **1.1e-10**; growth rate A: **0.0449**; growth rate B: **0.0656**; growth rate C: **0.0975** | Registered. A static solution of one action, without dust. The fields and their strengths are supplied and the antipodal rule is imposed. On all three registered necks one allowed small change still grows, at these rates. |
| [Narrow linear stability window](https://github.com/davidmdrpi/geometrodynamics/blob/db1795489ec9c94f350569cddaf9298710ddf8e6/docs/second_flux.md) | begins: **0.545464**; ends: **0.545540** | Exploratory. First flux q²/b⁴ at b = 0.1. No allowed growth above rate 0.001 was found for degree 0 to 8 and 0 to 4 waves around the circle, on one neck. Linear only. The balance needs the flux tuned to about one part in 10⁴. |
| [Opposite-energy slow modes](https://github.com/davidmdrpi/geometrodynamics/blob/412d7171cd05f0ffcbb2cd1568d837be5d3e1f02/docs/two_flux_krein.md) | slow mode: **-0.002658**; fast mode: **0.002577**; 2:1 resonance at b = 0.16, q²/b⁴: **0.55784177** | Registered. Quadratic energies of the two slow round modes at b = 0.1, q²/b⁴ = 0.5455, per unit change of the circle. Opposite signs were also found at two fresh radii. |
| [Nonlinear growth at the resonance](https://github.com/davidmdrpi/geometrodynamics/blob/fbe55460a082bd8af53f5f1763610185bc0710a9/docs/two_flux_evolution.md) | slow gain: **1.9045**; fast gain: **1.9175**; slow gain, velocities reversed: **0.6621**; slow gain, detuned: **1.0216** | Registered. Free evolution of constrained data at launch amplitude 10⁻⁶, amplitude ratios at a fixed time. Round, reflection-even changes only. The detuned value holds at this amplitude; larger launches run away in exploratory runs. The end state is open. |
| [Vortex support against radial pushes](https://github.com/davidmdrpi/geometrodynamics/blob/db1795489ec9c94f350569cddaf9298710ddf8e6/docs/vortex_push.md) | resonant push that passes: **0.00128**; resonant push that doubles: **0.00160**; detuned push that passes: **0.00512** | Registered. First change of log circle radius over eight slow periods. At resonance the pass is a time limit, not a safe push. Off resonance an upper limit is unresolved. |
| [Wave transfer with geometric backreaction](https://github.com/davidmdrpi/geometrodynamics/blob/bb9672b6d6d62025fa43e4a629a408e9a430da4d/docs/vortex_packet.md) | smallest: **0.7772**; largest: **1.0400** | Exploratory continuation. Detector action over initial wave action after one nominal exchange, J = 0.01 b³, four launches. The metric and all fields evolve. One exchange only: longer review runs at this size do not stay bounded. Not conserved shares, and not lasting storage. |
| [The packet comes back](https://github.com/davidmdrpi/geometrodynamics/blob/00da3661c72f2c8dd49a56aa1ab751c0f2a994d5/docs/vortex_return.md) | phase 0 (%): **90.1**; phase π/2 (%): **91.9** | Wave share of the packet energy at the strongest return, circle initially expanding. The registered verdict over all launches is unresolved, because both contracting launches lost accuracy. No evidence of retention. |
| [Neck opens, reverses and contracts](https://github.com/davidmdrpi/geometrodynamics/blob/621e1a951b1db954b01f904248e46dc391302d00/docs/vortex_opening.md) | peak, phase 0: **14.7056**; peak, phase π/2: **14.6983**; curvature, phase 0: **4.252e+15**; curvature, phase π/2: **4.272e+15** | Exploratory. Largest neck radius over initial radius b, and b⁴ times the Kretschmann scalar at 3b inward (fine grids). Only launches with the circle first contracting. A separate solver reproduces the reversal. |
| [Neck contraction followed to 2⁻²² b](https://github.com/davidmdrpi/geometrodynamics/blob/e77cd23c3528f9829dbd4c2c33f81c2edbecf830/docs/vortex_focus.md) | smallest radius / b: **2.384e-07**; transverse reversal / b, phase 0: **2.80585e-05**; transverse reversal / b, phase π/2: **9.40553e-06** | Smallest radius common to the final runs, 2⁻²² b, and the radius where the transverse scale reverses. Local patch without the whole-space energy check. The first phase-0 sequence failed at 2⁻²⁰ b and was repeated with finer refinement. A separate solver confirms the contraction to b/4 only. No singularity is shown. |
| [Cost of the forces left out](https://github.com/davidmdrpi/geometrodynamics/blob/3b7dab83e7aa4b22c84d176720fb3f6bd6f26f81/docs/vortex_bounds.md) | physical estimate, fine grid (%): **0.00011**; largest with numerical terms (%): **0.0847** | Share of the inward margin used from b/16 to 2⁻²² b, phase π/2. The larger number is numerical uncertainty, not physics. The bound beyond the last sample is conditional on two spatial estimates that remain unproved. |
| [Characteristic energy estimate](https://github.com/davidmdrpi/geometrodynamics/blob/1af243ce95fab1285c06567511efa0013f720287/docs/vortex_characteristic.md) | integrated bound: **4.340e-05**; smallest cell / disk radius: **3.01e+07**; conditions verified on the continuum: **false** | Conditional theorem for the round equations: bound on the weighted electric curvature forcing, against an allowance of 2·10⁻⁴. It assumes initial regularity and control of the metric and scalar on a disk that the runs miss by the factor shown. No run checks these conditions. |
| [Exchange on a smooth neck](https://github.com/davidmdrpi/geometrodynamics/blob/fc09e56f3a8b695b329ee20028b302c0a3afe0bd/docs/smooth_neck.md) | smallest share: **0.9739**; largest share: **1.0157** | Registered. Detector share of a small packet on a neck without brane, beams or charge. The volume is held at rest by assumption and the exchange is reversible. The scalar, vector and coupling are supplied. |
| [Neck keeps the action while the volume grows](https://github.com/davidmdrpi/geometrodynamics/blob/377b2a3a79a56f41a6281edff0bafc487225944c/docs/kept_action.md) | smallest kept share: **0.9948**; smallest detector share: **0.9412** | Registered. Share of a packet of 0.1 b³ kept in the mode that is mostly the detector. The empty volume is assumed balanced at every size. It lasts until the next wave comes, not for good. |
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
- **Conditions that no run can check.** The bounds of #437 and #438 assume spatial regularity on a disk that is at least
  30 million times smaller than a grid cell at their starting radius.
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

The [changelog](https://github.com/davidmdrpi/geometrodynamics/blob/v1.4.0/CHANGELOG.md) lists each study with its
failed predictions and corrections.

## Changes that affect existing code

- NumPy 2.0, SciPy 1.13 and Matplotlib 3.8.4 are now the oldest supported versions.
- `kretschner_hayward` returned wrong values and is corrected. Schwarzschild now gives 48 M²/r⁶.
- `throat_du_dr` now converges with the grid, so its values change. For l = 1 it is about 1040.8 at the default offset.
- `integrate_radial_geodesic` reports an `outcome` in place of `is_complete`.
- `rstar_to_r` raises an error for input that is not finite.

## Next: regularity through the coupled equations

The estimate of #438 needs a starting slice on which its disk is resolved. The saved contraction runs give:

| Neck radius | Fine-grid cells across the disk radius, both phases | Coarse grid |
| --- | ---: | ---: |
| 3b | 52 | 26 |
| 2b | 18 | 9 |
| b | 3 | 1.5 |
| b/2 | 1 | 0.5 |

R = 3b is therefore the suitable start for a convergence study. The present estimate cannot simply be started there. It
assumes that the transverse scale already contracts, and at 3b this scale still expands at 0.39 times the inward rate.
It reverses only near 10⁻⁵ b. The new argument has to cross that reversal.

## Reproduce

```sh
python -m pip install -e '.[dev]'
python scripts/verify_bam_foundations_release.py --release 1.4.0
OPENBLAS_NUM_THREADS=1 python scripts/verify_bam_foundations_release.py --release 1.4.0 --tests
python -m experiments.closure_ledger.vortex_disk_resolution
```

The first check needs only the standard library and also works in the unpacked evidence bundle. The second reruns the
tests behind the table. The third prints the resolution table. Each linked report ends with the command that repeats its
full simulation. In a clone with full history,
`python scripts/verify_bam_foundations_release.py --release 1.4.0 --source-ref COMMIT`, with the `source_commit` from the
index, also compares every archived file with the commit it came from.

The release carries a wheel, an evidence bundle and `SHA256SUMS`. The bundle holds the archives behind the table, all
runs of #430 to #438, #440 and #441, their protocols, reports and figures. [v1.3.5](https://github.com/davidmdrpi/geometrodynamics/releases/tag/v1.3.5)
and its evidence remain unchanged.

To cite the software use [CITATION.cff](https://github.com/davidmdrpi/geometrodynamics/blob/v1.4.0/CITATION.cff). The DOI
[10.5281/zenodo.20225786](https://doi.org/10.5281/zenodo.20225786) covers all versions.
