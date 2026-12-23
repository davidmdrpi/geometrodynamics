# Charges that move by themselves and work the flux detector

23 December 2026. [Protocol](charge_clock_prereg.md) ·
[module](../geometrodynamics/waves/charge_clock.py) ·
[probe](../experiments/closure_ledger/charge_clock_probe.py) ·
[tests](../tests/test_charge_clock.py)

**Result.** Two clouds of charge circle the handle, and nothing steers them after the start. They move 98% of a small
wave packet's action into the throat's holonomy in 78 to 169 round trips. Total energy is conserved, and the clouds take
up the energy that needed an outside agent in the [last test](flux_detector.md). The registered verdict is still
"prediction failed": three of seven predictions missed, all because the clouds have mass.

- **The energy balance closes.** For each unit of energy the detector gains, the packet loses 2.28 to 2.31 and the
  clouds gain 1.29 to 1.31. The sum is zero to 10⁻³.
- **The clouds keep time because of the geometry.** They circle the same space as the waves, so they return with them.
  In one round trip, which lasts π, every odd wave is multiplied by −i. That is the antipodal complex structure. The
  detector turns by −i too, so the contacts read the packet's position and momentum in turn.
- **The charges must have very little mass.** Slow, massive clouds are unstable. The ringing detector pushes them out of
  step, and they fill it with their own energy. I had not foreseen this.
- **The clouds hold a lot of energy. This is the main obstacle now.** They hold 24,000 to 146,000 times what the
  detector gains (J = b³). With the Kaluza–Klein coupling the part inside the neck would have a gravitational radius of
  2.1 to 2.4 b, so a rigid handle is not justified. Gravity is not in the model; this is an estimate.
- **Nothing keeps the action in the detector.** After as many contacts again, 99% is back in the waves.

*Scope.* Classical fields, a rigid handle, spherical waves (k = 0), an untwisted bundle. No discrete events, no
probabilities, no ħ.

## Registered result

φ stands for gφ throughout, so energies and actions are in units of 1/g². J is the packet's action. M\* is the
calculated number of contacts for a full transfer: 78, 110 and 169. All four gates passed.

| | Predicted | a = 0.12 | 0.10 | 0.08 | |
|---|---|---:|---:|---:|---|
| P1. Share at M\*, J = 0.03b³ | ≥ 0.95 | 0.978 | 0.983 | 0.978 | passed |
| — calculated beforehand | within 0.02 | 0.983 | 0.989 | 0.994 | |
| P2. Loss of the waves minus gain, J = b³ | ≤ 0.01 | 0.0002 | 0.0008 | 0.0055 | passed |
| — energy left over, over the detector's gain | ≤ 10⁻³ | 3 × 10⁻⁵ | 4 × 10⁻⁵ | 7 × 10⁻⁴ | |
| — clouds' gain over the detector's | 1.27, 1.29, 1.30 | 1.29 | 1.30 | 1.31 | |
| P3. Best share against the calculated curve | within 0.02 | 0.003 | 0.011 | 0.035 | **failed** |
| P4. Half the energy: first stall, over M\*/2 | 1 ± 0.15 | 1.10 | 1.23 | 1.18 | **failed** |
| P5. Slow clouds: best share | ≤ 0.1 | 1.1 | 10⁵ | 4 × 10⁵ | **failed** |
| P6. Packet out of step: best share | ≤ 0.01 | 3 × 10⁻⁵ | 1 × 10⁻⁵ | 6 × 10⁻⁶ | passed |
| P7. Light-like clouds: share left after 2M\* | ≤ 0.05 | 0.008 | 0.012 | 0.011 | passed |

By the protocol's own table, P1 and P2 together mean that a closed classical system makes the transfer and the charges
take the energy difference.

A uniform-grid code without modes agrees with the main one to 0.0003 at every contact. Halving the step, doubling the
shells or bisecting the mesh changes the share at M\* by less than 0.0001.

**One small error in the calculation.** The transfer takes about 4% more contacts than calculated. The square of the
coupling pushes the field out of the neck during a contact and weakens it. Without that term the simulation reaches half
the action after 39.1 contacts, against 39.3 calculated and 41.0 with it (a = 0.12, exploratory).

## Why three predictions failed

*Exploratory.* A charge with mass runs faster when it gains energy, so it returns a little earlier. That closes a loop:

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

## What this means

| Ingredient | Status |
|---|---|
| Energy balance without an outside agent | **Closed in this model.** The clouds take up the difference |
| Timing of the contacts | From the geometry. Clouds and waves circle the same space |
| Source that balanced the scalar equation | Not used |
| Transfer of a finite share | 98% of a small packet, 93 to 97% at J = b³ |
| Stability | Only if the charges have very little mass |
| Even start, in step with the packet | Supplied |
| Z(φ), the detector's frequency, the charges and their mass | Supplied |
| Rigid neck under the clouds' weight | **Not justified** at the Kaluza–Klein coupling. The main obstacle now |
| Keeping the action | **No.** The exchange is reversible |
| The Alice twist | Not included. This holonomy does not exist with it |
| Discrete events, probabilities, ħ | **Not addressed** |

## Next test

- **Weight.** Is there a design with r² < b² at the Kaluza–Klein coupling that still transfers a finite share? If so, the
  neck should be allowed to respond.
- **Keeping the action.** A detector that passes the action on before the waves take it back.

## Reproduce

```bash
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.charge_clock_probe
```

```bash
python -m pytest -q tests/test_charge_clock.py
```

The first archived run, `20261223T182459Z`, contains only the registered part. The second repeats it and adds the
exploratory checks. The probe takes about six minutes on four cores.
