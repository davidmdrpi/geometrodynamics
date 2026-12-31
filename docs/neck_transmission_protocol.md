# Can changing packet phase send the same ray to different exits?

Registered after the [review of #460](https://github.com/davidmdrpi/geometrodynamics/pull/460#pullrequestreview-6570981535).
That review found time and length reversals of the area ordering, approximate
weak scaling, and later circle zeros for minus in ten examples. Those are
prior information. The static optical potential N/R on D has a maximum near
x = 0.16 outside the tip. The moving scattering map has not been calculated.

## Transmission

Use the round D geometry and #460 inward pairs at X = 175 and 1. Start
test photons at t = 0, x = +0.30 with identical local unit energy, inward
radial component and angular momentum J along a great circle of the three-sphere.
Set momentum around the shrinking polar circle to zero. A nonzero value there
forbids passage through the pole for regular finite-energy rays. Signed x
continues on the opposite azimuth. With F = exp(S)/R, define

    q = J max(F_static) / E_initial,     sin(angle) = q F_static(0.30)/max(F_static).

E is conformal energy. The common initial metric makes this the same launch
in both phases. Scan q = 0.96 through 1.04 inclusive by 0.00002. Follow to
first outward hit of +0.30 (return) or −0.30 (through) by t = 2.4. Record
the first axis crossing separately. Undecided means no exit within the window,
never permanent trapping. Count actual exits on opposite sides for the same q.
Do not infer a switch from different delays, angular deflection or one missing exit.

1. Predict at least five consecutive grid points with opposite exits at 175,
   in the same direction on both grids. Report all such intervals, including
   isolated disagreements, and the through fraction of this uniform q fan.
   Count only exits by 2.395 and require times to agree within 0.002.
2. Repeat at 1. Predict fewer confirmed switches. Report the static map as a
   control (unit threshold). No assumption that there is a single moving threshold.
3. Remove the initial stress mismatch of #460 by repeating at 150 with the
   #457 magnetic launch, electric displacement initially zero and opposite
   electric velocities. A static launch check shows 175 exhausts the
   magnetic reserve here (175 × 0.006139 > 1), so use 150 before any ray runs. Predict the same five-point criterion. This changes the
   incoming profiles too. As a null check set h = 0 for the #460 pair at 175,
   match the energy again, and require identical outcomes and exit times
   within 1e−7 on each grid. No scoring of a phase mechanism if this fails.

Use 384 and 512 cosines, RK4 background step ≤0.00025 and ≤0.0002,
output every 0.001, constraints every 0.005. Require #460 launch checks,
scaled Hamiltonian, momentum and axis errors below 1e−6 through the window.
Integrate rays at ≤0.001 and ≤0.0005 respectively. Require accumulated
conformal energy balance |log(E/E_initial) − integral of ∂t log(Hamiltonian)|
below 1e−5 along scored paths. Check a switching example independently if
one occurs. No choice of launch after seeing data. This tests geometric optics
in a fixed meridian. Exits are local detectors, not different asymptotic universes.

## Circle caustic and continuation

4. For the #460 radial pencil initially parallel at s = −0.5 find the first
   zero of its circle Jacobi length through s = 1 with positive sphere length.
   Use u = 0.12, 0.14, …, 0.70 plus 0.546191 for both X. Predict later
   zeros for minus at every sampled time at 175. Require each root within
   1e−4 between grids and a gap larger than 5 times its refinement change
   and 1e−7. Require signed coordinate reconstruction within 1e−4 up to
   the root. Compare with the no-packet value.
5. Predict that the norm of (strong gap − 175 × weak gap) divided by the
   norm of the strong gaps is below 0.15 across this full sample (Euclidean
   norms). Require agreement within 0.01 in the ratio between grids.

Attempt a separate continuation of both original strong phases through
t = 6, beyond the review's reported trouble near t = 3. Report the last
common sampled interval meeting the same constraint gates and agreement
within 0.001 on log tip and equatorial circle. Stop on breakdown. No
extrapolation to stability. A smooth positive-radius ansatz with prescribed
topology cannot test a continuation across a topology change. All checks
are numerical, not continuum bounds.

## Additional refinement rule after the first background runs

At 384 modes both strong backgrounds miss the constraint gate near the end
of the window (peaks 1.61 and 1.14 × 10⁻⁶). No exit or caustic data have been
evaluated. A 0.021 time unit smoke test of five rays checked initialization.
Keep all original runs and scores. Where the background gate fails, additionally
run both signs at 640 modes, six RK4 substeps per 0.001, ray step 0.0005.
Report a separate 512/640 comparison at the original gates. If any case
still fails, report its comparison through t = 2.0 separately with the same
0.005 endpoint buffer. Never count late exits in this shorter comparison.
For the radial caustics require the gates through the data used (t ≤ 1).
