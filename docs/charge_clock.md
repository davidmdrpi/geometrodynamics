# Charges that move by themselves and work the flux detector

23 December 2026. [Protocol](charge_clock_prereg.md) ·
[module](../geometrodynamics/waves/charge_clock.py) ·
[probe](../experiments/closure_ledger/charge_clock_probe.py) ·
[tests](../tests/test_charge_clock.py)

**Result.** Two clouds of charge circle the handle, and nothing steers them after the start. They move 98% of a small
wave packet's action (J = 0.03b³) into the throat's holonomy in 78 to 169 round trips. For a larger packet (J = b³) they
also take up the energy difference that needed an outside agent in the [last test](flux_detector.md).

The registered verdict is "prediction failed". By the text of the protocol two of seven predictions pass: P1, the
transfer itself, and P7. P2 (the energy balance) and P6 (a control) pass only in the registered code, which tests
something other than the text. Review of this work found that. Both versions are given below, and
[what it means for the energy result](#where-the-code-and-the-protocol-differ).

- **The energy stays inside the system.** At J = b³ the packet loses 2.28 to 2.31 units for each unit that the detector
  gains. The clouds gain 1.19 to 1.24, and about 0.1 goes into even waves. The sum closes to 0.0004 and 0.0002 of
  the gain at a = 0.12 and 0.10. At a = 0.08 it closes to 0.0015, which misses the limit of 0.001. Half the time step
  gives 0.0003 there.
- **The clouds keep time because of the geometry, approximately.** They circle the same space as the waves. A round trip
  lasts 3.139 to 3.141, close to π, and multiplies the packet's waves by nearly the same factor −i. That is the
  antipodal complex structure. The rms phase error is 0.010, 0.006 and 0.003 rad per trip, most of it a common
  slip. The detector's frequency is calculated beforehand to make up for that slip and for the softening of the
  detector by the clouds. So the contacts read the packet's position and momentum in turn.
- **The charges must have very little mass.** Slow, massive clouds are unstable. The ringing detector pushes them out of
  step, and they fill it with their own energy. I had not foreseen this. *Added later:* the clouds of the registered
  design have a mass of 0.23 to 0.29 per charge. Kaluza–Klein particles have at least 1.63.
- **The clouds hold a lot of energy. This is the main obstacle now.** They hold 24,000 to 146,000 times what the
  detector gains (J = b³). With the Kaluza–Klein coupling the part inside the neck would have a gravitational radius of
  2.1 to 2.4 b, so a rigid handle is not justified. Gravity is not in the model; this is an estimate. *Added later:*
  [beams that fill the handle](light_beams.md) are light enough, but the neck's support must resist sliding.
- **Nothing keeps the action in the detector.** With light-like clouds, the limit that P7 tests, about 1% is left in it
  after as many contacts again.

*Scope.* Classical fields, a rigid handle, spherical waves (k = 0), an untwisted bundle. No discrete events, no
probabilities, no ħ.

## Registered result

φ stands for gφ throughout, so energies and actions are in units of 1/g². J is the packet's action. M\* is the
calculated number of contacts for a full transfer: 78, 110 and 169. All four gates passed.

| | Limit | a = 0.12 | 0.10 | 0.08 | In code | As written |
|---|---|---:|---:|---:|---|---|
| P1. Share at M\*, J = 0.03b³ | ≥ 0.95 | 0.978 | 0.983 | 0.978 | passed | passed |
| — calculated beforehand | within 0.02 | 0.983 | 0.989 | 0.994 | passed | passed |
| P2. Loss of the waves minus gain, J = b³ | ≤ 0.01 | 0.0002 | 0.0008 | 0.0055 | passed | passed |
| — total energy left over, over the gain | ≤ 0.001 | 0.0004 | −0.0002 | 0.0015 | | **failed** |
| — the same, minus the run without a packet | ≤ 0.001 | 0.00003 | 0.00004 | −0.0007 | passed | |
| — clouds' gain against the frequency gap | within 5% | −6.1% | −6.7% | −4.9% | | **failed** |
| — the same, minus the run without a packet | within 5% | +1.1% | +0.4% | +0.5% | passed | |
| P3. Best share against the calculated curve | within 0.02 | 0.003 | 0.011 | 0.035 | **failed** | **failed** |
| P4. Half the energy: first stall, over M\*/2 | 1 ± 0.15 | 1.10 | 1.23 | 1.18 | **failed** | **failed** |
| P5. Slow clouds: best share | ≤ 0.1 | 1.1 | 10⁵ | 4 × 10⁵ | **failed** | **failed** |
| P6. Packet a quarter of a return late: best share | ≤ 0.01 | 0.045 | 0.047 | 0.053 | | **failed** |
| — half a return late | ≤ 0.01 | 3 × 10⁻⁵ | 1 × 10⁻⁵ | 6 × 10⁻⁶ | passed | |
| P7. Light-like clouds: share left after 2M\* | ≤ 0.05 | 0.008 | 0.012 | 0.011 | passed | passed |

A uniform-grid code without modes agrees with the main one to 0.0003 at every contact. Halving the step, doubling the
shells or bisecting the mesh changes the share at M\* by less than 0.0001.

## Where the code and the protocol differ

*Found in review and in the check that followed.* The protocol and the code were pushed together, and I did not notice
that they disagree.

- **P2, total energy.** The text says that total energy closes. The code first subtracts the change in the run without
  a packet, and with it that run's numerical drift. At a = 0.08 the drift alone is 0.0022 of the gain.
- **P2, the clouds' gain.** The same subtraction. Even without a packet the clouds lose 0.07 to 0.09 of the gain, mostly
  to even waves. I had left that out of the prediction. Without the subtraction the clouds gain 5 to 7% too little. At
  a = 0.08 that is just inside the limit, and with half the time step just outside (−5.03%).
- **P6.** The text says a quarter of a return. The code delays the packet by π/2, and a return lasts π. A quarter of a
  return leaves a squared overlap of 0.06 with the packet that the contacts read, so some action still moves. Half a
  return leaves 10⁻⁶.
- **G2 and G3** use the packet phase 0 only, while the protocol speaks of averages over two phases. At the other phase
  both pass as well, with 0.00006 and 0.0003 against 0.005 (checked once, not archived).

**What this does to the reading.** If P1 passes and P2 fails, the protocol says that the energy accounting has an error
and the result cannot be used. By the letter that covers this result. Such an error is present only at a = 0.08. It is
numerical drift, and half the time step brings the total within the limit, but that is a follow-up and not the
registered run. At a = 0.12 and 0.10 total energy closes as written. There P2 fails because the prediction left out the
even waves. The transfer in P1 does not depend on this: its runs pass the same step, shell and mesh checks.

## Where the energy goes

Change from the start to contact M\* for J = b³, over the detector's gain:

| | a = 0.12 | 0.10 | 0.08 |
|---|---:|---:|---:|
| Packet (odd waves) | −2.284 | −2.294 | −2.306 |
| Detector | +1 | +1 | +1 |
| Clouds | +1.194 | +1.203 | +1.240 |
| Even waves | +0.098 | +0.103 | +0.092 |
| Electric energy, without the detector's own | −0.008 | −0.012 | −0.025 |
| **Sum** | +0.0004 | −0.0002 | +0.0015 |
| Clouds, minus the run without a packet | +1.285 | +1.295 | +1.311 |
| — predicted from the frequency gap | 1.271 | 1.289 | 1.304 |

The even waves and the electric term hardly depend on the packet. For J = 0.03b³ the even waves alone hold about three
times the detector's gain, and at a = 0.08 the numerical drift is 7% of it. So these runs test the energy balance at
J = b³ and not for the small packet of P1.

## The other errors

**Contacts are slightly weaker than calculated.** The transfer takes about 4% more contacts than calculated. The square
of the coupling pushes the field out of the neck during a contact and weakens it. Without that term the simulation
reaches half the action after 39.1 contacts, against 39.3 calculated and 41.0 with it (a = 0.12, exploratory).

**P3, P4 and P5 failed because the clouds have mass** (exploratory). A charge with mass runs faster when it gains
energy, so it returns a little earlier. That closes a loop:

1. One cloud is slightly early. The clouds no longer cancel in the neck, and the rest of their flux kicks the detector.
2. The detector still rings when they come back. Its flux pushes one cloud forward and the other back.
3. The next kick is larger.

A linear calculation of this loop from the static handle gives the growth per contact:

| Growth per contact | a = 0.12 | 0.10 | 0.08 |
|---|---:|---:|---:|
| γ = 5, ten times the energy (P5) | 0.109 | 0.123 | 0.144 |
| — simulated | 0.120 | 0.136 | 0.157 |
| γ = 100 (registered design) | 0.021 | 0.024 | 0.029 |
| γ = 1000 | 0.002 | 0.002 | 0.003 |
| Light-like | 0 | 0 | 0 |

- **P5** was meant to show slow clouds drifting out of step with the waves. They ran away first. The energy in the
  detector then comes from the clouds, not from the packet.
- **P3 and P4** fail for the same reason. With clouds ten times lighter both follow the calculation:

| | Registered, γ = 100 | γ = 1000 | Calculated |
|---|---:|---:|---:|
| Best share, J = b³, a = 0.08 | 0.974 | 0.939 | 0.941 |
| Best share, J = 3b³, a = 0.08 | 0.813 | 0.774 | 0.777 |
| First stall at half the energy, a = 0.12, 0.10, 0.08 | 43, 68, 100 | 39, 55, 85 | 39.2, 55.1, 84.4 |

A mass low enough for γ = 1000 is therefore part of the design, and it is an input.

## Limits

**Size of the packet.** The detector's own flux raises a static field that lowers its frequency by w²J/16b². A packet
much larger than b³ puts the detector out of tune before the transfer is complete. The best share for J/b³ = 0.03, 0.3,
1, 3 and 10 is 0.99, 0.98, 0.94, 0.77 and 0.47 (calculated for a = 0.10).

**An even start.** Without any packet, unequal clouds drive the detector too. These errors put 0.01b³ into it:

| | a = 0.12 | a = 0.08 |
|---|---:|---:|
| One cloud late, γ = 100 | 2 × 10⁻⁴ | 3 × 10⁻⁶ |
| One cloud late, γ = 1000 | 4 × 10⁻⁴ | 1 × 10⁻⁴ |
| Charges ±, relative, γ = 100 | 4 × 10⁻⁴ | 6 × 10⁻⁵ |
| Charges ±, relative, γ = 1000 | 4 × 10⁻⁴ | 1 × 10⁻⁴ |

Times are in units of the S⁴ radius. Nothing in the model provides such a start.

**Weight.** The clouds' own field moves energy from the back of each cloud to its front. Each charge must start with
more than it loses in M\* contacts, and that sets the clouds' energy. In five dimensions a mass E has the gravitational
radius r² = 8GE/3π. For the energy inside |s| < b while the clouds meet, r²/b² is 620 to 770 times G/g². The
Kaluza–Klein value g² = (8/3)·16πG makes it 4.6 to 5.8. A rigid neck needs a coupling well above that, or a lighter
design. The ratio is proportional to q/b and otherwise hardly depends on b. A smaller charge needs more contacts, and
phase errors limit those. A larger charge transfers less well: 0.95 and 0.79 at best for q = b/2 and b (a = 0.12).

*Added later.* With gravity included, clouds light enough for the neck fall behind the waves. [Another design](light_beams.md)
uses that delay to keep in step.

## What this means

| Ingredient | Status |
|---|---|
| Energy balance without an outside agent | **Closed in this model.** The clouds take up the difference, and a little goes into even waves |
| Timing of the contacts | From the geometry, to 0.01 rad per round trip. The detector's frequency is calculated to make up for the common slip and its own softening |
| Source that balanced the scalar equation | Not used |
| Transfer of a finite share | 98% of a small packet, 93 to 97% at J = b³ |
| Stability | Only if the charges have very little mass |
| Even start, in step with the packet | Supplied |
| Z(φ), the detector's frequency, the charges and their mass | Supplied |
| Rigid neck under the clouds' weight | **Not justified** at the Kaluza–Klein coupling. The main obstacle at this point; see [light_beams.md](light_beams.md) |
| Keeping the action | **No.** The exchange is reversible |
| The Alice twist | Not included. This holonomy does not exist with it |
| Discrete events, probabilities, ħ | **Not addressed** |

## Next test

- **Weight.** Is there a design with r² < b² at the Kaluza–Klein coupling that still transfers a finite share? If so, the
  neck should be allowed to respond. *Added later:* [tested](light_beams.md).
- **Keeping the action.** A detector that passes the action on before the waves take it back. *Added later:*
  [tested](kept_action.md) on another neck.

## Reproduce

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.charge_clock_probe
```

```bash
python -m pytest -q tests/test_charge_clock.py
```

The first archived run, `20261223T182459Z`, contains only the registered part. The second, `20261223T184704Z`, adds the
exploratory checks. The third, `20261223T205306Z`, adds P2 and P6 as written. The registered numbers are the
same in all three. The probe takes about seven minutes on four cores.
