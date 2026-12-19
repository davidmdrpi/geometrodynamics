# What resonance does the throat supply?

**At the inherited length, the even winding-one Alice rim with a passive static elastic contact needs additional inertia to realize the converter used by the source-only histories.** Its line-force response has the wrong sign. An imposed displacement can give the desired sign, but even the most favorable contact in the class below has a normalized slope at least **12.83 times** the required one. The open Ellis barrier supplies a strongly damped resonance. Neither calculation derives the fitted lossless pole at 4.002632 times the carrier.

The [deformation test](throat_inertia.md) derives a transverse mass and checks how much of it the rim can use.

[Protocol frozen before the calculation](https://github.com/davidmdrpi/geometrodynamics/commit/06338ae8986fe90ed0c3e544874c7e45e8c52a7a) · [Spectrum and response](../experiments/closure_ledger/runs/20261219_converter_resonance/response.json) · [Interval certificate](../experiments/closure_ledger/runs/20261219_converter_resonance/certificate.json) · [Source-only histories](source_only.md)

![Static compliance weights and load curves matched at the carrier](../experiments/closure_ledger/runs/20261219_converter_resonance/converter_resonance.png)

The left panel shows the first 20 radial modes of each symmetry sector. On the right, each rim curve prescribes the displacement in one sector with zero relaxed stiffness and rescales the load to match exactly at the center. The much flatter dashed curve is the fitted spring.

## What is being derived

The [passive converter](passive_converter.md) has one attractive eigenchannel with carrier load $-b$, where $b=38.6007067$. The positive eigenchannel and the rotation into hard and soft coordinates are inherited. In the attractive direction write $y=(\omega/\omega_0)^2$ and $r=\Omega/\omega_0$. The spring gives

$$
F_*(y)=b(r^2-1)\frac{y}{y-r^2},\qquad F_*(1)=-b,\qquad
S_*=-F_*'(1)/b=\frac{r^2}{r^2-1}.
$$

Every $r>1$ matches the same carrier value. The slope distinguishes them. At $r=4.002632$, $\omega_0=202.752$, the desired conformal pole is **811.541643** and $S_*=1.06657318$. We compare the interior load presented to the exterior field, before propagation through that field. A pole of the complete coupled system would answer a different question.

We test the assumption that the converter has the [receiver's scalar Alice geometry](rim_force.md), including its one-radian inner angle and previously matched proper scale $\ell=0.04584221373193455$. These inputs predate the pole fit. The model supplies no principle requiring that identification. Neither solution L nor R enters the geometry.

Freeze the [0.802 impulsive orbit](closed_itinerary_exits.md) just before reflection at $\eta=4.54363630$. For a unit-mass mouth, $d\tau/d\eta=a^2/H=a\sqrt{1-v^2}=\lambda=0.6976463262$. Thus

$$
z=\ell\omega/\lambda,\qquad x=z^2,\qquad z_0=13.32279720,\qquad
\Omega_n=\lambda\nu_n/\ell .
$$

This conversion is local. A fixed proper frequency changes in conformal units along the trajectory. For comparison, setting $\lambda=1$ treats the inherited numerical length as a conformal scale, following the clock convention of the earlier converter. Both tests concern the frozen response at the design encounter.

## Poles and coupling strengths

On each segment use distance $s$ measured from its end toward the rim, $0\le s\le L=\operatorname{atanh}(\cos 1)$. With winding one and even equatorial parity,

$$
u''=(1-x\rho^2)u,\quad
\rho_{\rm band}=\operatorname{sech}s,\quad
\rho_{\rm neck}=\sin^2(1)\cosh s .
$$

The band has a Neumann end. The waist has Neumann (N) or Dirichlet (D) data. For end solutions $l,h$ the unloaded mode equation is $l'h+lh'=0$ evaluated at the rim. The plus sign follows from the opposing coordinates. For unit displacement at the rim the outward stiffness, compliance and inertial derivative are

$$
A_i=\frac{l'}l+\frac{h_i'}{h_i},\qquad
G_i=\frac{1}{A_i}=\sum_n\frac{u_{in}(L)^2}{\nu_{in}^2-x},\qquad
B_i=-x\,\partial_x A_i=x\int \rho^2 u_i^2\,ds .
$$

In the sum the eigenmodes have unit mass norm. In the last integral the driven solution has unit trace, with both segments included. Differentiating the ODE in x and integrating the Wronskian gives the last equality. A zero-trace mode would be invisible at this port.

| Proper-clock calculation | Conformal frequency / carrier | Share of total static compliance |
| --- | ---: | ---: |
| N fundamental | 0.08744 | 60.762% |
| D fundamental | 0.13256 | 21.343% |
| Nearest to carrier, D radial index 4 | 1.038751 | 0.000985% |
| Nearest to fitted pole, D radial index 17 | 4.025226 | 0.02858% |

Indices start at zero. The last line is at 816.123 in conformal units. Proximity alone cannot identify it as the converter. The shares use $u_n(L)^2/\nu_n^2$ divided by $G_N(0)+G_D(0)$ for equal angular forcing. They do not measure the resonant power in a driven packet.

The D line at 1.038751 is outside the ±1% frequency band below. Its contribution to the carrier compliance is small and positive, $0.00253422/(13.83907^2-z_0^2)=+0.000181$. The large negative stiffness comes from inverting the small net compliance $-0.012180$ after summing the modes.

There is a separate natural one-pole reduction at low frequency. Match the first two dynamic terms of $G(x)-G(0)$ to get $\nu_{\rm eff}^2=(\sum u_n^2/\nu_n^4)/(\sum u_n^2/\nu_n^6)$. With 64 modes per sector this gives **0.091316 carrier**, or 18.5145 in conformal units. This expansion is local to zero frequency. The carrier lies above several actual poles.

## Why the contact fails

At zero frequency $A_N=2\cos 1$ and $A_D=\cos 1+1/\cos 1$. A rim line force in direction c with exterior coordinate U contributes $-2U c^T q$ to the quadratic form, for rim displacement q. Static passivity requires a direct stiffness $k\ge c^T G(0)c$. Eliminating q gives $F=k-c^TG(x)c$. The most attractive choice saturates the static constraint.

| At the carrier | N | D |
| --- | ---: | ---: |
| Stiffness A | −38.627705 | −82.102651 |
| Compliance G | −0.025888 | −0.012180 |
| Minimum force load per squared coupling, $G(0)-G(x)$ | +0.951296 | +0.430394 |
| $B=-x\partial_x A$ | 690.8350 | 1156.5096 |
| $\Delta=A(0)-A(x)$ | 39.70831 | 84.49377 |

Every nonzero line-force polarization therefore produces a positive load. In contrast an imposed displacement samples A directly. Its N value looks especially close to $-b$ in these units, but that comparison misses the slope and depends on port normalization.

### Bound for passive elastic contacts

Allow any frequency-independent quadratic contact on the two rim traces, including mixing, fixed displacement constraints and massless elastic coordinates. The static form of the entire assembly must be nonnegative. There is no kinetic term beyond the inherited handle. Fix a unit exterior amplitude in the attractive channel and let q be the stationary rim state at the carrier. Use the same q and the same contact variables for comparison with the statically relaxed interior at fixed trace.

The static form is nonnegative, and the only dynamic change at fixed q is $-q^T\Delta q$. Differentiating the stationary value removes the implicit variation of q. Consequently

$$
-F(1)\le q^T\Delta q\le\beta q^TBq,\qquad
-F'(1)=q^TBq,\qquad
\beta=\max_i\frac{\Delta_i}{B_i}.
$$

Here the prime means a derivative in y. Common positive normalizations of the interior form cancel. No minimization at a frequency above the fundamental is assumed. For a negative load, $S=-F'(1)/[-F(1)]\ge1/\beta$. A single zero-static-load spring matching this value and derivative must obey

$$
r_{\rm local}=\sqrt{\frac{S}{S-1}}\le\frac1{\sqrt{1-\beta}} .
$$

| Clock | Minimum normalized slope | Upper bound on local spring pole / carrier |
| --- | ---: | ---: |
| Inherited proper scale | 13.68751 | 1.038662 |
| Scale interpreted in conformal units | 76.78122 | 1.006577 |
| Spring used for source-only histories | 1.06657 | Actual ratio 4.002632 |

This limits a **local single-pole representation**. Higher eigenfrequencies exist. In particular, equal imposed displacements with the relaxed static term subtracted give a local ratio of 1.035412 for the proper scale.

### Finite bandwidth and missing inertia

A consequence derived after the carrier test gives a quantitative error over a band. For squared frequency $1-\epsilon\le y\le1+\epsilon$, take $\epsilon=0.02$. This is approximately ±1% in frequency. If a pole with nonzero port residue lies in the band, the lossless uniform error is unbounded. Otherwise $-F'$ is convex. To see this, write the uneliminated dynamic form as $K-yM$ with $M\ge0$, and w for its stationary state at fixed unit drive. Then $-F'=w^TMw$. On homogeneous variations, $(K-yM)w'=Mw$ and $(K-yM)w''=2Mw'$. Symmetry gives $-F'''=6(w')^TMw'\ge0$. Completely decoupled modes can be removed.

The average of $-F'$ on this symmetric band is at least its central value. The fitted spring's corresponding average divided by b is $s=r^2(r^2-1)/[(r^2-1)^2-\epsilon^2]$. If the carrier is matched, at least one endpoint has absolute error divided by b of at least $\epsilon(1/\beta-s)$, **25.24%**. Even allowing the carrier value to float, a maximum error E in units of b gives $-F(1)/b\ge1-E$ and hence

$$
E\ge\frac{\epsilon(1/\beta-s)}{1+\epsilon/\beta} > 0.1981 .
$$

The band is a response diagnostic. No bound on recoil follows from this error alone.

If additional ordinary masses are allowed, let T be their nonnegative kinetic quadratic form in the same units at the carrier, including the frequency factor. Then $b\le\beta q^TBq+T$ and $bS_*=q^TBq+T$ at a match. Thus $T/b\ge(1-\beta S_*)/(1-\beta)>0.99475$. The denominator here is the magnitude of the target carrier load. It identifies what a new throat model must calculate. Its additional inertia must come from independently normalized degrees of freedom. Simply changing a static rim stiffness cannot work.

## The open Ellis alternative

The [#395 scalar barrier](../experiments/closure_ledger/antipodal_network/curvature_barrier.py) uses $V(X)=(1+X^2)^{-2}$ in units of radius $a_E=0.00049328$. A real positive-frequency outgoing solution at both ends would have opposite signs of the conserved current $\mathrm{Im}(\bar u u')$ on the two sides. This rules out a nonzero purely outgoing real pole. Adding a reflecting termination would change this boundary problem.

For a radiating pole use the time convention $e^{-i\omega\tau}$, set $u=e^{ikX}v$ on the right, and continue along $X=e^{i\theta}t$ with $0<\theta<\pi/2$ and $\mathrm{Im}(ke^{i\theta})>0$. The contour avoids the singularities at ±i. Integrate $v''+2ikv'-Vv=0$ inward from $(v,v')=(1,0)$. Even parity requires $v'(0)+ikv(0)=0$. Starting near $0.72-0.55i$ gives one even pole

$$
k=0.68136719-0.61775345i,\qquad
\frac{\lambda k}{a_E\omega_0}=4.75289-4.30915i,\qquad
Q=\frac{\mathrm{Re}\,k}{-2\mathrm{Im}\,k}=0.55149.
$$

This is a numerical resonance of an **open** scalar throat. The imaginary part represents radiation escaping to infinity. A finite compact return path would require solving its own boundary conditions. No complete pole count or claim of a preferred mode is made.

## Verification and limits

- The [continuous solver](../experiments/closure_ledger/antipodal_network/converter_resonance.py) obtains traces and slopes directly from the ODE. Independent mass-lumped solves at 1,024, 2,048 and 4,096 panels per segment give maximum proper-clock stiffness discrepancies 0.00384, 0.000960 and 0.000240. The maximum frequency error over 40 lines falls to 0.000146 in unit handle frequency. The reported pole positions and spectral weights are numerical.
- The [interval calculation](../experiments/closure_ledger/antipodal_network/certify_converter.py) uses the directed integer arithmetic of the [orbit certificate](../experiments/closure_ledger/antipodal_network/certify_itineraries.py). The proper-scale result is conditional on $\ell\in[0.0458422137319,0.0458422137320]$, the inherited **numerical** calibration. The time interval is the #400 box reflected about π, which leaves the scale factor unchanged. The calculation encloses $\beta$ from above by 0.073059295. It certifies the carrier sign, slope and derived band inequalities for those inputs. It does not establish the physical length of a throat.
- To bound the Taylor error, divide each segment into 32 panels and use degree 28. On a complex disk of radius $R=1/8$ around a panel start, $|\rho^2|\le4$ by the hyperbolic formulas and $L<0.61$. For $x\le196$ the system for $(u,u'/32)$ has infinity norm at most 32. Its solution norm on the disk is at most $e^4<55$ times the initial bound D. The integrated mass variable has modulus at most its initial bound plus $4R(55D)^2<1600D^2$ in added magnitude. For each variable multiply the disk bound by $(h/R)^{29}/(1-h/R)$ for step h. Taylor coefficients, divisions and tails are rounded outward. The certificate stores integer endpoints in units of $10^{-25}$.
- For Ellis, first-quadrant contours for this pole require $\theta>|\arg k|\simeq0.73647$ radians so the continued outgoing wave decays. Three admissible contours give the same k within $10^{-10}$. A separate complex-scaled finite box with an even waist, length 48 and 16,384 panels differs by less than $4.5\times10^{-7}$. The real-axis parity amplitudes agree with the existing full-line scattering solver. The open pole has no interval certification.

The calculation concerns the linear, frozen interior response. A different scale, other angular sectors, dynamical boundary matter or a finite return path could change the result. The two [numerical histories](source_only.md) remain conditional solutions of the fitted model. No new trajectory was fitted.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
python -m experiments.closure_ledger.antipodal_network.converter_resonance
python -m experiments.closure_ledger.antipodal_network.certify_converter
python -m experiments.closure_ledger.antipodal_network.plot_converter_resonance
python -m pytest -q tests/test_converter_resonance.py tests/test_curvature_barrier.py
~~~
