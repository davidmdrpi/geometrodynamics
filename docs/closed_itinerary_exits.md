# Two exact impulsive cycles and a failed field return

**Registered cycles: none passes both screens.** The shifted cycle keeps the original birth but its direct window (0.000643) is shorter than the ideal exchange time at g=192 (0.00483). The slower cycles at v = 0.4, 0.5 and 0.6 have room for the exchange but fail the fixed-radius Ellis transmission screen (minimum 10–27%), and their edge-estimated radius intervals are empty.

**Exploratory, after the planned cases:** at encounter speed 0.802 the original birth epoch, original Ellis radius and g=192 admit a closed impulsive itinerary with room for the *ideal* 10–90% exchange time. This is a necessary timing condition, not a demonstrated emission or interception. The margins are thin (window 0.005004 against 0.004830; minimum transmission 90.217% against 90%), and speeds 0.800 and 0.804 each fail one screen. The two time roots and the timing inequality have an interval certificate; the stationary scattering screen is numerical only.

**Field return: FAILED.** In a separate conservative field evolution B's source empties almost completely, yet the catcher holds only **0.000194%** at reunion. With the registered uniform angular aperture, averaging suppresses the hard-to-soft conversion element by about 90 times; at half speed the point-port control stores 1.584% at reunion against 0.006747% for the distributed port.

[Protocol](closed_itinerary_exits_protocol.md) · [Archive](../experiments/closure_ledger/runs/20261205_itinerary_exits/) · [Integer interval checker](../experiments/closure_ledger/antipodal_network/certify_itineraries.py)

## Re-solving the two arms

Keep the #391 dust circle, a(η)=1−cos η, and K=1/40. Free mouth energy is H=√(p²+a²m²). Let b be birth, s the expanding reflection, t the expanding catch, and v the contracting pre-reflection speed of A. Undo the expanding catch and reflection from the two unit masses with momenta ±u. Local energy and momentum conservation give

$$
u=\frac{a(s)v}{\sqrt{1-v^2}},\quad
k=\frac{K(1-v)u}{(1+v)u+2vK},\quad
P=u+K+k,\quad
m^2=1-\frac{2K}{\sqrt{u^2+a(t)^2}-u}.
$$

The outgoing expansion ray carries +k, then −K. Post-emission A has momentum u+K and mass m, B starts at −P with mass one. Write

$$
L(l,r,w)=\int_l^r [1+w^2 a(z)^2]^{-1/2} dz,\quad
A=L(b,t,m/(u+K)),\quad B=L(b,s,1/P).
$$

Here B denotes a positive travel distance. Setting d=s−b+B puts B's optical image on the outgoing null ray. The return leg and turnaround separation give

$$
F_1=A+t+b-2s,\qquad
F_2=A+B+L(s,\pi,1/u)+L(t,\pi,1/u)-\pi.
$$

At a zero, the expanding return endpoint is A and the unit masses are separated by π at turnaround. Exchange A and B, reverse time about π and translate by the antipode. This matches both positions and momenta at π. The inverse vertices give a contracting +K ray, a −k reflection and a catch at reunion, with the initial parent rest energy restored. In particular the release condition of #391 follows from the mass formula and is unique since H(η,u,1) decreases strictly during contraction. The direct image is unique on each leg by timelikeness. The contracting forward gap at release equals the positive time to reflection minus A's smaller displacement to reflection. Separation increases strictly to 2π, so there is no earlier reunion. This uses #391's reciprocal optical shift and instantaneous vertex law as inputs.

The forward event solver independently finds all six vertices, first reunion and on-shell fusion. The three requested speeds use the first successful birth in the ordered search π/3, 0.8, 0.6, 0.4, 0.25. Unsuccessful fits do not exclude other solutions. Delaying the original expanding catch by 0.025 moves the conjugate release from 4.915811 to 4.890811 and widens the window by 20.36%.

| Cycle | Birth | d | v | Ray stretch | Direct window | min R | min T |
|---|---:|---:|---:|---:|---:|---:|---:|
| Original | π/3 | 0.60000 | 0.89414 | 17.873 | 0.000534 | 98.664% | 99.984% |
| Shifted | π/3 | 0.64504 | 0.88875 | 16.957 | 0.000643 | 98.672% | 99.969% |
| Slower | 0.4 | 2.90407 | 0.4 | 2.247 | 0.325527 | 96.838% | 10.138% |
| Slower | 0.8 | 3.19687 | 0.5 | 2.960 | 0.128456 | 98.602% | 11.185% |
| Slower | 0.8 | 2.26365 | 0.6 | 3.918 | 0.058042 | 98.227% | 26.932% |
| Exploratory | π/3 | 1.30573 | 0.802 | 9.054 | 0.005004 | 98.814% | 90.217% |

The 0.802 row comes from the post-registration scan. Its root times and timing inequality are certified below; its R and T columns are numerical screens with a 0.217-point transmission margin.

The pre-kick interval begins at simultaneous port alignment or turnaround, whichever is later. At half speed d exceeds π and alignment already holds at turnaround. The offset differs from the actual null leg duration. The slow cases change the birth epoch and initial parent energy. Only the shifted case keeps the original birth and the specified catch shift.

The stationary #395 test uses radius 0.00049328, positive ground modes 904–1144, and 101 samples within ±5% of the proper line (1−m)1024/K. Thresholds are 95% low reflection and 90% high transmission. Using #399's numerical crossing estimates for ω times radius, the three slow cases require minimum radii (1.499, 1.443, 1.025) × 10⁻³ for transmission and maximum radii (0.597, 0.853, 0.767) × 10⁻³ for reflection. Each interval is empty under this edge test. These are model-specific numerical estimates.

After the planned cases, I scanned 0.65 through 0.85 in steps of 0.05, then 0.802, 0.803 and 0.804. At 0.800 the weakest transmission is 89.522%. At 0.804 the window is 0.004826, just too short. Both 0.802 and 0.803 pass both screens. An independent outgoing-wave integration checks the two limiting frequencies at 0.802. No continuous spectral or speed interval is certified.

## What is certified

For the normalized passive port of #399, depletion D satisfies |D′| ≤ 2g√(D(1−D)). Integrating the derivative of asin √D between the crossings gives

$$
g\,\Delta\eta_{10\to90}\ge \arcsin\sqrt{0.9}-\arcsin\sqrt{0.1}
=2\arctan(1/2)=0.927295218001612\ldots
$$

A two-mode resonant rotation D=sin²(gη) saturates the inequality. Using 0.9273 as an exact lower bound would therefore be too strong. For g=192 let τ denote the exact bound divided by 192, approximately 0.00482966. One τ before release, the signed forward gap on the free motion is

$$
G=d-\pi+2L(t+\tau,\pi,1/u).
$$

The checker proves t+τ < π and G > 0. With monotone relative motion, the direct window exceeds τ. This is a necessary timing test. It supplies neither a launch pulse nor actual 90% interception.

The extra validation step uses a closed infinity-norm box of radius 10⁻¹² around each listed (s,t). For the fixed rational matrix C in the checker, bound q=‖I−C DF(box)‖∞ and δ=‖C F(center)‖∞. The map x ↦ x−C F(x) sends the box strictly inside itself and contracts. C has negative determinant, so the unique fixed point is the unique zero there.

| v | Center s | Center t | q upper | δ + q × 10⁻¹² upper | G lower |
|---|---:|---:|---:|---:|---:|
| 0.5 | 2.664655753787167 | 3.013136773330661 | 0.006574 | 2.673 × 10⁻¹³ | 0.173740 |
| 0.802 | 1.739549011892246 | 1.7786539059183537 | 0.002989 | 1.309 × 10⁻¹⁴ | 0.0002764 |

The standard-library checker uses fixed-point integer endpoints in units of 10⁻²⁵, directed products, positive reciprocals and integer square roots. Machin's formula and the alternating arctangent remainder enclose π and the exchange constant. Midpoint Taylor polynomials through degree 48 or 49 enclose cos and sin with one unit for the remainder (4⁴⁹/49! < 10⁻²⁵) plus the real Lipschitz radius.

For Simpson integration the checker requires 0 < w ≤ 1. On a complex disk of radius 1/8 around any real z, the change in a is at most exp(1/8)−1 ≤ 1/7 by its Taylor series. The change in 1+w²a² is at most 29/49, leaving positive real part ≥ 20/49. The analytic inverse square root has modulus below 2. Cauchy's estimate bounds its fourth derivative by 2 × 4! × 8⁴ = 196608. With 32768 subintervals of length h, add (r−l)h⁴ × 196608/180 on each side. For the Jacobian, enclose −wa²/(1+w²a²)^(3/2) over each of 512 entire panels, then apply the chain rule including endpoint terms. The archived integer bounds can be regenerated without SciPy. A separate 55-digit momentum-based integration places each fitted root within 4 × 10⁻¹⁶ of its center. Those extra digits are diagnostic.

This computer-assisted argument depends on the derivation and Python checker. It has no Lean kernel verification. Uniqueness is local at fixed birth, speed and K. The contraction concerns a root finder and says nothing about dynamical stability.

## Does the return deliver the kick?

Start contraction at the matched turnaround. On the optical circle q_A=x_A+d and q_B=x_B. Average the #397 translated quadratic port Hamiltonians uniformly over half-width W=0.08. This gives matrix elements proportional to

$$
384\,w_j w_l e^{i(l-j)q_A}\,\frac{\sin((l-j)W)}{(l-j)W}.
$$

Equal norm goes to hard and soft bands, each with both signs. Amplitude widths are 40 and 8 with three-width cutoffs around 1024 and round(1024 k/K). A uses the unitary matrix exponential (eigenvalues below 10⁻¹³ discarded), taking the opposite of the change in canonical field momentum. B's initially loaded hard line and empty soft line each rotate against their own bright mode with g=192. The soft line is supplied at the approaching negative carrier's rest-frame frequency at the impulsive catch. Both oscillators contribute to B's mass. Symmetric splitting evolves both recoils, stopping at the interpolated first physical separation of 2π. No kick or catch is imposed. The prescribed expansion prepares the initial state.

| Case | B stored at reference reflection | Peak stored | Stored at evolved reunion | A impulse | B catch impulse |
|---|---:|---:|---:|---:|---:|
| Original | 0.000118% | 0.01453% | 0.002284% | 0.001254 | +4.81 × 10⁻⁸ |
| Shifted | 0.000113% | 0.01588% | 0.0000456% | 0.001197 | −1.34 × 10⁻⁷ |
| Half speed, refined | 0.000406% | 0.01749% | 0.006747% | 0.000747 | −6.89 × 10⁻⁷ |
| Half speed, point A | 1.221% | 3.952% | 1.584% | 0.002471 | −0.000171 |
| 0.802, refined | 0.000267% | 0.005160% | 0.000194% | 0.000512 | −1.68 × 10⁻⁷ |

All miss the joint gate of ≥90% stored and impulses within 5% of +(K+k) and −k. The distributed cases fail with a uniform angular aperture whose averaging suppresses the conversion element by about 90 times; the point-A control shows how much of the shortfall that averaging accounts for. At 0.802 the targets are +0.027709 and −0.002709. Only 2.09 × 10⁻⁹ of initial action remains in B's source by reunion. Peak backward soft occupation is 0.02357%. The bottleneck persists even after discharge. Removing A eliminates the soft signal. Disabling B's catcher leaves backward occupation but zero storage. The finite mode projection allows tails and re-emission, so occupation is no measure of cumulative one-way flux.

The angular average suppresses the direct +1024 to −111 matrix element by a factor at most 1/(1135 × 0.08) ≈ 0.0111 relative to the point port. A phase-matched angular profile would test this specific suppression. The conservative strip interaction differs from the stationary Ellis potential and the irreversible #398 load. No moving Ellis solution, general impossibility result or self-generated closed field orbit follows.

Refinement doubles 16384 to 32768 steps per nominal contracting interval. Relative changes in reunion storage and both impulses stay below 0.5% for both refined cases. The archive's errors are sampled maxima every 16 steps in normalized action, total canonical momentum, and Hamiltonian minus explicit background work. In the refined 0.802 run these are 2.76 × 10⁻¹², 2.01 × 10⁻¹⁴ and 3.35 × 10⁻⁶. The energy residual falls about fourfold on refinement. Tiny impulses are numerical estimates only.

## Reproduction

Run from the repository root with NumPy and SciPy. Only the optional precision cross-check needs mpmath.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.closure_ledger.antipodal_network.itinerary_exits
python -m experiments.closure_ledger.antipodal_network.certify_itineraries
python -m experiments.closure_ledger.antipodal_network.itinerary_precision
python -m experiments.closure_ledger.antipodal_network.distributed_return
python -m unittest discover -s tests -p 'test_itinerary_exits.py'
python -m unittest discover -s tests -p 'test_two_mouth_boomerang.py'
~~~
