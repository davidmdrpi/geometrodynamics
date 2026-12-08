# A curvature barrier in front of one high-frequency mouth mode

**The prescribed Ellis barrier admits the sampled frequency-scale pairs $(\omega_{\rm low}b,\omega_0b)=(0.1513,2.8527)$ and $(0.07565,1.4264)$.** At proper radius $b=0.00049328$ the bare scalar barrier reflects 98.95% of the action of #394's incident spectrum and transmits at least 99.984% of incident flux across the sampled high-frequency band. The internal oscillator retains its original frequency. The radius remains an input, and directional recoil requires an additional mapping from the radial s-wave to an axial aperture. The complete prepared packet would take longer than the archived deadline to encounter a point receiver: only 60.30% crosses the free A worldline by reunion.

![Bare barrier spectrum and loaded internal response](../experiments/closure_ledger/runs/20261203_curvature_barrier/filter.svg)

The dotted lines mark the incident carrier and the internal line in A's proper frame. The right panel adds a lossless oscillator on the transmitted lead. Its stored energy peaks while far-side transmission dips.

## Metric, frequency and inputs

On the prescribed ultrastatic Ellis background use proper radial coordinate $x$ and areal radius $r(x)=\sqrt{x^2+b^2}$. Substituting $\phi=e^{-i\omega\tau}Y_{\ell m}u(x)/r(x)$ into the massless minimally coupled scalar wave equation gives
$$
-u''+\left[\frac{\ell(\ell+1)}{r^2}+\frac{r''}{r}\right]u=\omega^2u .
$$
For $\ell=0$ the potential is $b^2/(x^2+b^2)^2$. Its height and width both follow from the same radius; scattering depends on $\omega b$. Use outgoing radiation on the second asymptotic lead. The known small-$\omega b$ transmission probability is $4(\omega b)^2/\pi^2$ to leading order. This is an explicit example of established wormhole scalar scattering on a prescribed background. [Azad, Loran and Mostafazadeh, *Eur. Phys. J. C* **80**, 1097 (2020)](https://doi.org/10.1140/epjc/s10052-020-08668-3)

At #391's reflection epoch $\eta=4.92473$, set $H=\sqrt{p_A^2+a^2m_A^2}$, $v_A=p_A/H$. The phase rate along A with respect to conformal time is $j(1-v_A)$, or **108.405** at $j=1024$. Since $d\tau/d\eta=a^2m_A/H$, the proper frequency is $j(H-p_A)/(a^2m_A)$, or **306.729**. For the spectral calculation freeze the event and average over #394's Gaussian action weights on $1000\le j\le1048$. Retain the **5783.205** proper internal frequency from #393. No low oscillator or hand-inserted soft return band is used. The open leads have a continuous rest-frame spectrum.

The scan takes $b=a_{\rm hit}(0.005)/2^s$ for $s=0,\ldots,5$. Using the physicalized strip length as a scale benchmark does not identify an optical crossing length with an areal radius or select an actual BAM throat size. For each candidate require at least 95% reflected low action and at least 90% bare transmission at all 101 high frequencies across ±5% of the line.

| Proper radius | Low reflected action | Minimum high transmission | Joint gate |
|---:|---:|---:|:---|
| 0.00394624 | 9.66% | ≈100% | Fail |
| 0.00197312 | 69.86% | ≈100% | Fail |
| 0.00098656 | 94.82% | >99.999% | Fail |
| 0.00049328 | 98.95% | 99.984% | Pass |
| 0.00024664 | 99.76% | 94.79% | Pass |
| 0.00012332 | 99.94% | 39.40% | Fail |

The two passing samples lie at $b=0.00024664$ and $0.00049328$. The neighboring failures bracket a lower transition between 0.00012332 and 0.00024664 and an upper transition between 0.00049328 and 0.00098656. The six-point scan does not locate the endpoints or establish a continuous interval. Its conditions are $\sum_j w_j R(\omega_j b)\ge0.95$ and $\min_{\omega\in[0.95\omega_0,1.05\omega_0]}T(\omega b)\ge0.90$ on the sampled frequencies. The scale separation $\omega_0/\omega_{\rm low}=18.85$ permits a filter window for this potential. A geometric selection of the radius remains open.

## What reaches the internal line?

Let $r_b,t_b$ be the symmetric barrier amplitudes. Place one reciprocal side-coupled lossless oscillator on the transmitted lead at reference distance $D=100b$ from the potential center. In this reduced scattering network its reflection is $r_o=-\gamma/[\gamma-i(\omega-\omega_0)]$, its through amplitude is $1+r_o$, and $\gamma=0.01\omega_0$. The incident drive at the oscillator under unit exterior flux is $t_b e^{i\omega D}/(1-r_b r_o e^{2i\omega D})$. This sums repeated reflections. The stored energy relative to the unobstructed on-resonance oscillator under the same incident flux is the squared modulus of this drive times $|r_o|^2$.

At $b=0.00049328$ the resonant storage ratio is **1.019**. A modest enhancement is allowed by interference on the lead. At $b=0.00024664$ it is **0.684**. A lossless side-coupled mode reradiates; at its exact line the complete device has zero through flux. The high-pass result describes access through the *bare barrier*, and the stored energy describes excitation of the added line. No irreversible absorption efficiency, linewidth from geometry or ungated release by B is inferred.

## What this gives the boomerang

As a separate **aligned one-dimensional** diagnostic, let the transmitted part continue unchanged and give the reflected share a single elastic recoil at the archived event. With $K_r=I_0\sum_j j w_j |r_b(\omega_j)|^2$ the magnitude of the soft outgoing momentum is $h=K_r(H-p_A)/(H+p_A+2K_r)$, and A receives $K_r+h$. At $b=0.00049328$ these are **0.00136244** and **+0.02610068**, respectively, against #391's full targets 0.00137664 and +0.02637664. This is a whole-packet conditional estimate. An isotropic radial s-wave by itself has zero integrated vector impulse; mapping this radial channel to a localized directional aperture needs a momentum projection and mouth dynamics. Electromagnetic and gravitational perturbations require their own potentials and angular channels.

Rest-frame elastic reflection explains the soft return channel. For a prescribed constant-velocity mirror, transforming the reversed null momentum back to the lab gives $j_{\rm out}=-j_{\rm in}(1-v_A)/(1+v_A)$, or $-57.232$ at the carrier. Applying the finite-mass recoil formula above to the reflected action gives the mean outgoing $j=-h/(I_0\sum_j w_jR_j)=-56.396$ at $b=0.00049328$, close to #394's full-packet $-56.39$. The continuum scattering leads can represent this output. The finite-mass correction is the separate conditional recoil model.

There is a separate deadline constraint even with perfect prompt reflection. The prepared axial packet in #394 has unit group speed. At A define $\xi(\eta)=\chi_A(\eta)-\chi_A(\eta_f)-(\eta-\eta_f)$, where $\eta_f$ is the registered focus. Its free action density in that coordinate is $|\sum c_j e^{ij\xi}|^2/(2\pi)$, $\sum|c_j|^2=1$. Integrate it over the interval swept by A from turnaround; equivalently integrate the incident flux $(1-v_A)|\sum c_j e^{ij\xi}|^2/(2\pi)$ in conformal time. The results agree to $2\times10^{-15}$. At focus **50.00%** has crossed. At reunion **60.30%** has crossed. These values concern interception by the specified moving point mouth, independently of the frozen-event frequency scan. Positive forward recoil would further reduce the relative sweep for a point mirror accumulating nonnegative impulse. A finite distributed scatterer, a different packet or an earlier encounter requires a new overlap calculation. For an untruncated Gaussian amplitude $c_j\propto\exp[-(j-j_0)^2/(2s^2)]$, the intensity width is $\sigma_\xi=1/(\sqrt{2}s)$. The current $s=8$ gives $\sigma_\xi=0.08839$. A's relative sweep from focus to archived reunion is only 0.023183 rad. Requiring a Gaussian cumulative fraction of 90% gives $\sigma_\xi\lesssim0.01809$, or $s\gtrsim39.09$, at the same focus. Such a packet would require expanding the retained spectral range beyond 1000–1048 and repeating the frequency and overlap checks. An earlier focus can also increase the sweep. The prepared point-mouth timing test fails the 90% criterion at the present bandwidth.

## Verification

Two real parity solutions are propagated through piecewise-constant approximations to the potential and matched to free waves. Doubling the matching radius from $40b$ to $80b$ and halving the step changes the scanned reflection probabilities by less than $1.4\times10^{-5}$. A separate complex outgoing-wave ODE integration agrees on both amplitudes within $5.4\times10^{-6}$ at $\omega b=0.25,1,3$. At $\omega b=0.01$ numerical transmission divided by the low-energy asymptote is 1.0012. The zero-potential control recovers unit transmission and the loaded and unloaded flux budgets close within $2\times10^{-15}$.

~~~sh
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.antipodal_network.curvature_barrier
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -p test_curvature_barrier.py
MPLBACKEND=Agg python -m experiments.closure_ledger.antipodal_network.plot_curvature_barrier
~~~

[Frozen protocol](curvature_barrier_protocol.md) · [All radii, internal responses and timing integrals](../experiments/closure_ledger/runs/20261203_curvature_barrier/result.json)
