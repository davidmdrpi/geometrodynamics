# Finite Maxwell pulses through the neck

**The phase effect survives finite bandwidth as a small change in
transmitted energy. Its sign depends on launch time.** For the pulse
starting at t = 0 with initial stress fixed, switching the driver
from plus to minus increases the energy at the far detector by **0.05002
percentage points** at ℓ = 128. At the same deadline the near detector
receives 0.04595 points less. The effect also appears in the fraction
of all detected energy reaching the far side.

This is a numerical result at t = 6 for a passive Maxwell field on the
four-dimensional section through an existing neck. Substantial energy
reaches **both** detectors in every run. The [ray result](equal_stress.md)
does not turn into an all-or-nothing wave switch.

## Registered comparison

[Protocol](finite_width_protocol.md) · [Code and raw energy records](../experiments/finite_width/)
· [Controls](../tests/test_finite_width.py)

X measures the energy of the driving packet in units of the weak launch.
The Maxwell input is identical within each row. Entries are percentages
of that input on the finer grid. The static case removes the driving
packet and its compensator. Columns headed Δ are percentage points.
For clarity the table uses the change **from plus to minus**, the reverse of the signed
phase contrast in the score file.

| ℓ | Static | X = 100 plus | X = 100 minus | X = 101 plus | Δ phase | Δ energy at plus |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 48.25979 | 48.17296 | 48.17455 | 48.17036 | +0.00160 | −0.00260 |
| 32 | 48.20799 | 46.64027 | 46.65308 | 46.62582 | +0.01281 | −0.01444 |
| 128 | 56.27017 | 57.69935 | 57.74936 | 57.66695 | +0.05002 | −0.03240 |

1. **P1 passed.** All three phase shifts are below one percentage point.
2. **P2 passed.** All three shifts resolve in both transmitted energy
   and transmitted share. The share changes by +0.00231, +0.00840 and
   +0.04818 points, respectively. These runs use a pulse duration of
   0.4 and unit detector impedance.
3. **P3 failed.** At ℓ = 128, adding 1% driving energy changes transmission
   by less than reversing phase. The difference of magnitudes is 0.01762
   points, over the 0.001-point decision margin. This compares one
   specified change of energy at one sign. It does not rule out a
   different energy adjustment mimicking the change in transmission.

### Where the energy went at ℓ = 128

Units are percent of incident energy. Work is positive when the evolving
metric supplies energy. The last column is a fraction of detected energy.

| Driver | Through | Reflected | Remaining | Work | Through share (%) |
|---|---:|---:|---:|---:|---:|
| Plus | 57.69935 | 41.17762 | 1.40024 | +0.27726 | 58.35469 |
| Minus | 57.74936 | 41.13167 | 1.41475 | +0.29583 | 58.40287 |

Subtracting the two budgets, minus receives 0.01857 points more work
and retains 0.01450 points more in the collar. That leaves just 0.00407
points more total output. The 0.05002-point transmission increase
therefore comes mostly with a decrease in reflection. There is still
more energy inside than the difference being measured. Late arrivals
could change the ordering.

### Dependence on duration and detector load

Both registered variations use ℓ = 128. Each changes just one setting.

| Duration | Z | Plus (%) | Minus (%) | Δ phase (points) | Δ energy (points) |
|---:|---:|---:|---:|---:|---:|
| 0.4 | 1 | 57.69935 | 57.74936 | +0.05002 | −0.03240 |
| 0.8 | 1 | 71.28757 | 71.39448 | +0.10691 | +0.02355 |
| 0.4 | 0.59445 | 62.84745 | 62.89283 | +0.04539 | −0.06423 |

Both variations use the same zero start time. **Which
perturbation has the larger effect depends on the load.** Matching the
static radial impedance at the carrier makes the energy change larger.
Doubling duration changes arrival timing as well as bandwidth. It
cannot by itself identify spectral averaging as the explanation.

### Timing caveat from independent review

The [review of #463](https://github.com/davidmdrpi/geometrodynamics/pull/463#pullrequestreview-6576929999)
reproduces the zero-start transmission with an independent solver.
Its exploratory delay scan at t = 8 gives +0.240 points at start 0.4
and **−0.235 points** at start 0.8. A separate calculation confirms
the reversal at 0.8 even with the original t = 6 deadline. For the
zero start the difference stays positive to t = 9. Increasing the
duration to 2 can reverse the sign even for the zero start.

In the review's carrier scan, the 1% energy effect is larger for
q ≤ 0.9875 and the phase effect is larger for q ≥ 0.990. P3 therefore
tests a particular setting. P1 and P2 were weak predictions given
their thresholds. They serve mainly as checks of the calculation.

Z = 1 already represents outgoing free lines with no potential.
The next test should replace the local loads with explicitly evolved
exterior regions. Measure flux through the same two surfaces before
and after returns, separating outgoing and incoming energy. That would
test how much of this effect belongs to propagation through the neck
and how much comes from the detector boundaries.

## What is being propagated?

Use the [reflection section](induced_null.md) of the round six-dimensional
metric through the existing polar neck. Keep a signed meridian and a
great two-sphere. The induced metric is

$$
ds^2 = N^2(-dt^2+dx^2)+r^2 d\Omega_2^2, \qquad -0.30\le x\le0.30.
$$

Here both $N$ and $r$ include the evolving perturbations. The zero of
$x$ is the pole of the shrinking **other** circle. The two-sphere stays
finite there. The Maxwell field passes through $x=0$ without a boundary
condition. This calculation assumes propagation on the section. The
reflection symmetry that keeps geodesics tangent does not by itself
confine six-dimensional radiation.

Take a unit-normalized divergence-free one-form $Y$ on the unit two-sphere
with $\delta dY=\ell(\ell+1)Y$, $\ell\ge1$. For the axial potential
$A=u(t,x)Y$, integrate the Maxwell action over the sphere. The radial
and time derivatives of $u$ each have one angular and one base inverse
metric, canceling the volume factor $N^2r^2$. The angular curl has
two angular inverse metrics. The resulting action per real quadrature is

$$
I = \tfrac12\int (u_t^2-u_x^2-Vu^2)\,dt\,dx,
\qquad V=\ell(\ell+1)(N/r)^2 .
$$

Consequently $u_{tt}=u_{xx}-Vu$. No coupling of this test field to the
driver was added. The background fields enter only through the metric.
The complex pulse is a convenient way to add the energies of two real
quadratures, equivalent up to normalization to averaging over carrier
phase. The phase that we change is the **driver's** relative phase.

## What does a detector measure?

The left port at −0.30 obeys $u_x=Zu_t$. The right port at +0.30 obeys
$u_x=Z(2a-u_t)$. These are local, passive loads when the source $a$ is
off. At the right port the incident and outgoing velocities are $a$ and
$u_t-a$. The signed energy flux toward increasing $x$ is
$-\mathrm{Re}(u_t^*u_x)$. Integration by parts gives

$$
E+T+R_{\rm out}=I_{\rm in}+W,
\qquad E=\tfrac12\int(|u_t|^2+|u_x|^2+V|u|^2)\,dx,
$$

$$
T=\int Z|u_t(-0.30)|^2dt,\quad
R_{\rm out}=\int Z|u_t(+0.30)-a|^2dt,\quad
W=\tfrac12\iint V_t |u|^2\,dx\,dt .
$$

The pulse has unit incident energy $I_{\rm in}=\int Z|a|^2dt$.
$T$ is energy delivered to the far load. $S=T/(T+R_{\rm out})$ asks
what fraction of **detected** energy reached it. The instantaneous
geometry can do work of either sign. This is the canonical energy
associated with the conformal clock, with no backreaction on the driver.
The finite loads can reflect part of the wave back into the collar.
Neither an asymptotic scattering probability nor a photon count follows.

## Bandwidth and the ray comparison

The [review of #461](https://github.com/davidmdrpi/geometrodynamics/pull/461#pullrequestreview-6576053236)
reported an equal-stress ray switch near $q=0.99350$ for $X=100$ and
a width of about $6.3\times10^{-5}$ in $q$. We set the carrier there,
using $\omega=\sqrt{\ell(\ell+1)}\max(N/r)_{\rm static}/q$.
The envelope $\sin^4(\pi t/D)$ has rms angular-frequency spread
$4\pi/(\sqrt7 D)$ by the ratio of its derivative norm to its norm.
For $D=0.4$ and $\ell=128$ this is about 11.87 against a carrier near
755. The linearized rms spread $q\,\sigma_\omega/\omega\simeq0.0156$
is roughly 250 times the reported ray width. This estimates incident
bandwidth, not a convolution model for the evolving spacetime.
The pulse also peaks at $D/2$ rather than at the old ray launch time.
It is finite in time and radial extent, with **one angular harmonic**
per run. There is no angularly localized beam or angular receiver here.

## Numerical checks and replay

Use the [#461](neck_transmission.md) 384/512-mode cosine evolution with
velocity filter 20. The scalar profile, metric, magnetic adjustment and
their initial rates are identical within each X = 100 pair. Initially
the electric displacement vanishes, and only its time derivative
changes sign. We check equality of initial data up to that reversal
and of the metric and support accelerations. The [#462 argument](equal_stress.md)
explains why the stress is identical. X = 101 is a different launch,
at fixed plus phase. It changes the energy of the fields driving the
geometry, while leaving the Maxwell pulse alone.

For each background the optical log potential is reconstructed every
0.001 from the full retained series. Interpolate it by cubic Hermite
using its evolved rate. The Maxwell discretization uses 80/120
degree-eight elements with shared Lobatto endpoints, diagonal
quadrature mass and weak stiffness. The two port fluxes enter as
boundary forces. Integrate the wave and work and port powers with the
same RK4 stages, 16/24 substeps per 0.001. Evaluate energy independently
from the wave state at the 0.001 outputs. The reported peak imbalance
is sampled there. No renormalization is applied after launch.

The first runner attempt stopped in mesh construction. The corrected
implementation uses real Jacobi roots for the interior Lobatto nodes.
A separate zero-potential line check initially reported residual energy
−5.46 × 10⁻¹³ from roundoff on a constant field. We removed the exact
constant null vector from that check's gradient calculation and reran it,
giving 1.74 × 10⁻¹⁵ and transmission within 7 × 10⁻¹² of one. This
calculation uses ℓ = 0 as a mathematical control only. The change
does not act on any physical multipole. The tests also compare
transmission across a uniform barrier with its Fourier-domain solution
and reverse the sign of prescribed work in a time-dependent example.

Across all cases the maximum sampled energy imbalance is 5.10 × 10⁻⁶
on the coarser grid and 6.49 × 10⁻⁷ on the finer grid. No T, reflection,
remainder or work term changes by more than 2.58 × 10⁻⁶ on refinement.
At ℓ = 128 in the primary comparison the signed phase difference changes
by 1.28 × 10⁻⁹. The more conservative decision margin for this difference
is 5.50 × 10⁻⁶ using five times the summed fine residuals (rounded up).
The largest scaled background constraint or axis error is 7.66 × 10⁻⁸.
Tip and equatorial log radii agree across the grids to within 9 × 10⁻¹¹.

The [registered gates](finite_width_protocol.md) are numerical resolution
checks, not a continuum enclosure. The two grids vary the background
and the Maxwell discretization together. Both use the same background
filter, time convention and detector model.

From the repository root with the dev dependencies installed

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p /tmp/maxwell-width
for name in static plus minus raised
do
  python -m experiments.finite_width.experiment "$name" --output "/tmp/maxwell-width/$name.json"
done
python -m experiments.finite_width.score /tmp/maxwell-width
python -m pytest -q tests/test_finite_width.py tests/test_neck_transmission.py tests/test_equal_stress.py
```

Run the score command on [the stored data](../experiments/finite_width/)
by replacing the directory with `experiments/finite_width`. Each
case runs coarse and fine in two worker processes. Wave records are
ordered by the three primary harmonics, then the longer pulse and the
changed load. The comparison arrays give coarse then fine.
