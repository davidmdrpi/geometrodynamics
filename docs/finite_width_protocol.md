# Does phase change finite-pulse transmission?

Register before wave calculations. [Review of #461](https://github.com/davidmdrpi/geometrodynamics/pull/461#pullrequestreview-6576053236)
reports three switches in a matched X = 100 fan near q = 0.99350,
a width of about 0.000063 and more switches with 1% extra energy than
with a phase flip. [#462](equal_stress.md) found a first-passage switch
at X = 150. This test uses the review's X = 100 and the same signed
collar from −0.30 to +0.30 through t = 6. No selection of a favorable
frequency or phase after inspection.

## Observable

Propagate one axial Maxwell harmonic on the induced four-dimensional
section. Confinement to this section is assumed. In conformal time and
distance the potential is V = ℓ(ℓ+1)(N/R)² with the full evolving
lapse and radius. Start at rest. Attach passive ports at both ends
with impedance Z = 1. Drive from the right with incoming velocity

    a(t) = C sin⁴(π t/D) exp(−i ω t),   0 < t < D
    ω = sqrt(ℓ(ℓ+1)) max(F_static) / 0.99350,   F = N/R.

C normalizes ∫ Z |a|² dt to one. Sum the two real quadratures.
At left u_x = Z u_t, at right u_x = Z (2a − u_t).
These are specified detector loads, not transparent boundary conditions
for all incidence angles. The delayed pulse center and finite bandwidth
do not reproduce the t = 0 ray launch.

Measure transmitted T = ∫ Z |u_t(left)|² and reflected
Rout = ∫ Z |u_t(right) − a|². Also report the remaining positive wave
energy E, explicit work W = ∫ V_t |u|² dx dt / 2 and the share
S = T/(T+Rout). All comparisons use t = 6. A deadline is not a claim
of asymptotic scattering. E + T + Rout = input + W.

## Comparisons

For D = 0.4 use ℓ = 8, 32, 128. Use the equal-stress magnetic launches
at X = 100 (plus and minus) and X = 101 (plus only), and the equilibrium
without a packet. At ℓ = 128 separately double D and separately replace
Z by sqrt(1 − (q F_static(0.30)/max(F_static))²) to match the static
carrier's radial impedance. Neither variation enters the primary tests.

1. Predict that |Tplus − Tminus| stays below 0.01 for all three harmonics.
2. Predict at least one resolved change of both T and S in the same
   direction. Require on each observable a fine difference greater
   than 1e−5 and five times its change on refinement, with consistent
   sign. For T also exceed five times the sum of the two fine peak
   energy residuals.
3. At ℓ = 128 predict the absolute change of T from 1% extra driving
   energy is larger than the phase change. Require the gap to exceed
   1e−5, five times its change on refinement and five times the sum
   of the three fine peak residuals. Otherwise leave this ordering open.

For the 0.01 bound leave a margin of five times the change of the
signed contrast on refinement and five times the sum of fine peak
residuals. A straddled threshold is undecided.

## Numerical checks

Use the #461 cosine solver with filter 20 at 384/512 and 4/5 RK4
steps per 0.001. Check packet energy to 1e−8 relative, flux defect
below 1e−10, positive magnetic reserve, scaled constraints and axis
error below 1e−6 every 0.005 and log radius agreement within 0.001.
Require equal metric data and initial stress in the sign pair.
Use degree-eight spectral elements, 80 and 120 cells, 16 and 24 RK4
steps per 0.001, cubic Hermite reconstruction of the optical history.
Require peak absolute energy imbalance below 5e−5 on each grid,
absolute agreement within 0.0002 for T, Rout, E and W and positive
total output. Test the free line with known transmission and check
zero work on the static background. Withhold affected conclusions on
failed checks. Any numerical changes must be disclosed separately.
