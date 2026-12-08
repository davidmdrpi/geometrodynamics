# Radiative matching and records in two passive assemblies

**Ledger verdict.** The pre-registered radiative matching, work partition and numerical checks pass. Single-record exclusivity fails in this model. At a balanced split, two identical matched assemblies each absorb 49.8274% of the incident energy on the long packet. Changing the incident action can make both pointers fire or neither fire, while the split stays exactly balanced.

[Protocol](radiative_split_protocol.md) · [Full contact](../experiments/closure_ledger/runs/20261130_radiative_split/full_contact.csv) · [Radiation and load energies](../experiments/closure_ledger/runs/20261130_radiative_split/radiation.csv) · [Both pointers](../experiments/closure_ledger/runs/20261130_radiative_split/records.csv) · [Checks](../experiments/closure_ledger/runs/20261130_radiative_split/summary.json)

## Review control for #381

The previous contact conserved action by construction. We reran its open and sewn contacts with the real position–position interaction. In complex canonical coordinates the Hamiltonian is

$$
H=k(|a|^2+|b|^2)+4g(t)\,\mathop{\rm Re}a\,\mathop{\rm Re}b .
$$

The sine-squared pulse has the same area at each duration. We evolved two field quadratures with the receiver initially at rest. For the sewn control, the two-by-two field return map replaces the scalar rotating-frame response in the #381 boundary equation. Phase extrema are the eigenvalues of the receiver's real energy form for unit source action. A third trajectory determines the mixed term of the independent switching-work integral $4\int \dot g\,\mathop{\rm Re}a\,\mathop{\rm Re}b\,dt$. Total final energy differs from supplied source energy by that work, to within $2.8\times10^{-12}$ of the incident energy.

| Carrier cycles at area 2π/3 | Open received energy / incident energy | Antipodal received energy / incident energy |
|---:|---:|---:|
| 2 | 0.60101–0.72839 | 0.81652–1.08214 |
| 8 | 0.74599–0.74601 | 0.99783–0.99820 |
| 32 | 0.74975–0.74975 | 0.999878–0.999884 |

The open two-cycle range encloses the reviewer's seven sampled phases. At phases where the receiver takes more than the incident energy, the switching agent supplies work. The 32-cycle open error across all three pulse areas is at most 0.000247 in capture fraction. Lengthening this contact is a local approximation test with fixed carrier and net free-return phase. It does not fit 32 cycles into the original two-cycle cosmological plateau.

## Radiative damping from a common outgoing port

Use units of inverse receiver frequency for time and let $q_j$ be the normalized bright coordinate of assembly $j$. Each mouth has the same signed velocity coupling to its assembly's outgoing lead. For synchronous motion the collective coupling amplitude is proportional to $\sqrt{N_j}$, giving $\Gamma_j=N_j\gamma$. The individual load reservoirs add in energy, leaving the normalized collective load rate $\lambda$ independent of N. The numbers $\gamma=0.0025$ and $\lambda=0.03$ are prescribed. Dark internal modes remain unexcited for identical mouths and uniform illumination. Spatially separated or disordered mouths can have another radiation matrix.

With incident and outgoing real amplitudes $u_j,y_j$, the full second-order port oscillator obeys

$$
\ddot q_j+(\Gamma_j+\lambda)\dot q_j+q_j=\sqrt{2\Gamma_j}u_j,
\qquad y_j=u_j-\sqrt{2\Gamma_j}\dot q_j .
$$

Multiplying by $2\dot q_j$ gives $d(\dot q_j^2+q_j^2)/dt=u_j^2-y_j^2-2\lambda\dot q_j^2$. This identifies the outgoing radiation and the work delivered to the passive load separately. With $\lambda=0$ the oscillator radiates its energy back out and writes zero energy to the load. The radiative model has fixed couplings throughout each run. The switching-work result above pertains to the separate #381 pulse control.

Send the normalized input into arms with amplitudes $c=(\cos\chi,\sin\chi)$. For the sewn runs the common incident amplitude $x$ satisfies $x=t s+\rho h c^T y$, where $u=cx$, $\rho=1/2$ and $t=\sqrt{1-\rho^2}$. Both outgoing channels enter the balance: the original port $-\rho s+t h c^Ty$ and the orthogonal port $(-\sin\chi,\cos\chi)y$. The radiative calculation is local. The phase-flat return sign is imposed across the packet band, and $J\omega_{\rm obs}$ is the input-energy normalization inherited from #381. This probe does not propagate a finite-band packet across the expanding exterior or solve a gravitational mouth impedance. The two arms have independent radiation leads before recombination.

On resonance one illuminated arm has reflection $(\lambda-\Gamma)/(\lambda+\Gamma)$. Open critical coupling occurs at $\Gamma=\lambda$. With a sewn return the outgoing source port vanishes when that reflection equals $\rho h$. All three predicted grid maxima were observed.

| Return | Matched Γ/λ | Matched mouth count | Captured, duration 128 | Captured, duration 2048 |
|---|---:|---:|---:|---:|
| Open | 1 | 12 | 0.667164 | 0.996549 |
| Identity | 1/3 | 4 | 0.667164 | 0.996549 |
| Antipodal | 3 | 36 | 0.667164 | 0.996549 |

The three matched lineshapes are identical for a single arm in this constant-phase model. Eliminating its seam rescales the radiative rate by $(1+\rho h)/(1-\rho h)$. At the listed counts this effective rate equals $\lambda$ in every case. A longer pulse concentrates more power inside the absorption bandwidth. This mechanism selects an impedance ratio, with the absolute N set by the assumed rates. Background on multiport resonators and interference is given by [Fan, Suh and Joannopoulos](https://web.stanford.edu/group/fan/publication/Fan_JOSAA_20_569_2003.pdf).

## Two work records on the same input

For identical arms the absorbed shares agree with the imposed splitter powers to $3.4\times10^{-16}$. Both loads receive positive work at every interior angle tested. At the balanced split with unequal 4- and 36-mouth assemblies and the long antipodal input, 27.83% goes to the left load, 28.02% to the right, 25.37% escapes through the incident port and 18.79% through the orthogonal port. Omitting that last port would mimic missing energy.

Apply a separate #367 pointer with barrier energy 2 to the integrated work of each load by ideal sequential handoff. At $z=3$, the long balanced 36/36 antipodal run delivers 1.99310 energy units per assembly at $J=2$. Both miss. At $J=4$ each receives 3.98620 and both fire. Across the 900 registered readouts there are 267 misses, 444 singles (222 per side), and 189 doubles. These are parameter-grid counts. No ensemble measure was imposed. The squared-amplitude energy shares therefore give no Born click probabilities in this model. Neither the load nor the readout couples the two pointers through a nonlinear common history.

## Verification and replay

The archive contains 18 contact cells with phase extrema, 210 radiation cells and 900 readouts. The largest residual in load-plus-radiation balance was $2.0\times10^{-15}$ of incident energy. Halving the time-sampling step and doubling the padding changed representative output fractions by at most $1.96\times10^{-10}$. An independent time-domain integration of the asymmetric short packet agreed with the frequency-domain powers within $4.30\times10^{-11}$. Its residual stored energy was below $6.5\times10^{-18}$ of input at the stop. The primary frequency calculation uses Parseval weights of a real, sine-squared-windowed carrier, including both frequency signs, and the exact second-order susceptibility.

~~~sh
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.antipodal_network.radiative_split
python -m unittest discover -s tests -p 'test_radiative_split.py'
~~~
