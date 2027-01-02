# Before the first trapped orbit

This is a prospective test of wave placement. The sign identity and
closed-fluid example in [the parent](auxiliary_focusing.md) are known.
The construction and launch identities below precede the runs.

## Model choice

Use positive six-dimensional Palatini Born–Infeld gravity with
$\epsilon=0.05$ in units of the external de Sitter radius. Change
the matter action. In $h=g+\epsilon\,d\phi\,d\phi$ put a volume term
and a magnetic three-form on the internal sphere. Cancel the bare
physical volume term. Choose constants so $h=0.9q_3\oplus0.8q_S$,
$q_S$ a fixed round three-sphere of squared radius $1/2$. The reduced
equations are $\mathrm{Ric}(q_3)=2q_3+d\phi\,d\phi$ and the massless
wave equation in $q_3$. Check the full metric equation, flux and
scalar equation. This is a constructed comparison theory with a
positive vacuum term, no plane flux and no dynamical internal radius.
It cannot certify the old vortex action or either original launch.

## Locked comparison

Use $q_3=N^2(-dt^2+dx^2)+W^2d\theta^2$, $0\le x\le\pi$,
equatorial reflection and regular axes. At launch use constant lapse
in this gauge, equal positive principal rates $H=0.06$ on the two-sphere
and zero scalar displacement. In normalized proper area coordinate
$z\in[-1,1]$ set the normal velocity to $u=m\pm d\cos(\pi z)$.
Plus peaks at the equator, minus at the poles. Solve the initial
constraints separately. Both placements must have the same proper area,
integrated auxiliary scalar kinetic energy, scalar charge and distribution
of $u$. Use every combination of $m=0.8,1.05,1.25$ and $d=0.65,0.95,1.2$.
No fit. No inhomogeneous evolution has been run for this registration.

* Prediction. In at least one matched pair the equatorial placement
  develops a strictly future trapped symmetry orbit and the polar
  placement stays clear through $t=1.65$, beyond polar light arrival at
  the equator at $\pi/2$. Report all pairs including later failures.
* Monitor $D=(W_t+|W_x|)/(NW)$ throughout the interior and the signed
  transport budget for $W_t/N^2$ at the equator. Require minimum
  $D>0.005$ for prevention and a sample $D<-0.005$ for trapping.
  Continue until the horizon of the test or stop once trapping clears
  the negative threshold. A loss of regularity or map failure before
  decision is inconclusive. Check the metric margin
  $1-\epsilon |d\phi|^2_{q_3}/0.9>0$ and axis regularity.
* Use 128, 256 and 512 intervals pole to pole, RK4, step at most
  one quarter mesh spacing. Require agreement of the classifications,
  finest two first zero times or positive minima within 0.002,
  finest absolute charge drift and integrated budget error below
  $10^{-4}$ and converging constraints. Compare the homogeneous
  solution and check signed radial transport. Any extensions are exploratory.

The target is the round $S^1\times S^3$ orbits in the forward slab.
A caustic at a smooth pole, a late timelike turn, avoidance for all
surfaces and future completeness are distinct questions.
