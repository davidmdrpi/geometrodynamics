# ℏ-origin status — summary of the closure-cycle action probe sequence

> **Correction, December 2026.** The lepton ladder is a fit. Replacing the locked transport, pinhole and resistance with the geometric values proposed here shifts the muon by +16.0% and the tau by +16.4% (transport alone: +8.0%; resistance alone: −6.4%). The cutoff reading no longer passes its 0.1% tolerance (0.14%, not 0.04%). See the [repository audit](audits/2026-12-21_repository_audit.md).

Closes the ℏ-origin research thread opened in
`docs/hbar_origin_research_plan.md`. An eight-probe sequence under
`experiments/closure_ledger/` localized the structural content of
the closure-cycle action quantum and the dimensional bridge to
physical ℏ.

## Probe sequence

Each probe has JSON + markdown archives under
`experiments/closure_ledger/runs/<timestamp>_<probe>/`:

| # | probe                                       | sub-target | result |
|---|---------------------------------------------|------------|--------|
| 1 | `closure_cycle_action_probe`                | P1 (Layer 1 integer) | **PASS**: Layer-1 ledger sums per species are exactly `(2, 4, 106) · 2π`. |
| 2 | `closed_orbit_radial_action_probe`          | P1 (Layer 2 integer) | **PASS at high n**: closed-orbit radial action `S_full(l, n) / 2π → (n + 1)`; WKB-to-exact convergence at high n explains prior C1/D1 failures as ground-state WKB error. |
| 3 | `hard_wall_boundary_verification`           | P1 physical justification | **PASS**: Dirichlet at both endpoints verified numerically AND forced by `T² = −I` (T-fixed-point argument gives ψ = 0 at the throat). DD wins decisively over DN/ND/NN/soft+soft. |
| 4 | `aharonov_bohm_hopf_fibre_probe`            | Sub-target #2 (angular) | **PASS**: Hopf holonomy `π·cos(χ)` matches numerical integration to machine precision; spinor double-cover integer-quantized at exactly polar fibres χ ∈ {0, π/2, π}; Hopf-throat partnership at χ = 0 contributes one full closure quantum. |
| 5 | `tangherlini_omega_m_e_probe`               | Sub-target #3 (dimensional bridge) | **PARTIAL**: Q1 holds at 5 % (suggestive Compton match for the electron only); Q2 fails decisively (lepton mass ratios not inside the Tangherlini ω-spectrum). |
| 6 | `tangherlini_electron_scale_bridge`         | Sub-target #4 (structural tension) | **TENSION DOCUMENTED**: ω(1, 0) = 1 condition gives R_OUTER ≈ 1.449; Σ V_max = 22.5 condition gives R_OUTER ≈ 1.262. The two natural conditions differ by 14.79 % and cannot both hold. |
| 7 | `compton_bridge_feasibility_probe`          | Sub-target #4 (physical selection) | **γ-lock physical**: Compton bridge geometry (R_OUTER = 1.449) breaks the locked lepton spectrum by ~46 %, even with β re-tuning. γ-lock (R_OUTER ≈ 1.262) is the unique physical R_OUTER. |
| 8 | `R_outer_self_consistency_probe`            | Sub-target #4 (uniqueness) | **PASS**: cross-species consistency at 0.008 % — both μ and τ independently bisect to the SAME R_OUTER ≈ 1.262 under γ_geometric(R) = Σ V_max[0..5](R). γ_geom at R* matches 22.5 to better than 0.01. |

## Headline finding — closure cycle is structurally complete

The closure cycle is integer-quantized in units of 2π for every
species. Combining all probes:

```
N_total(species)  =  k                          [antipodal closure]
                  +  1                          [Hopf-throat partnership at χ = 0]
                  +  100 · [k = 5]              [τ-uplift closure quantum]
                  +  Σ (n_i + 1)                [radial Layer-2 per coupled mode]
```

Concrete per-species integers (under the B2_radial_ladder coupling
that gives the cleanest WKB convergence):

| species  | k | antipodal | Hopf+throat | uplift | radial | **N_total** |
|----------|--:|----------:|------------:|-------:|-------:|-------:|
| electron | 1 | 1         | +1          | 0      | +1 (n=0) | **3** |
| muon     | 3 | 3         | +1          | 0      | +2 (n=1) | **6** |
| tau      | 5 | 5         | +1          | +100   | +3 (n=2) | **109** |

Each integer is a structural count of closure quanta (factors of 2π).
The closure-phase ledger at Layer 1 + Layer 2 closes in units of 2π
for any sensible species → (l, n) coupling under the **exact-quantum
reading** (hard-wall BS, throat-T² = −I, Hopf-AB at canonical χ).

## What's principled-bounded vs derived

- **Principled-bounded**: yes. The closure cycle is integer-valued
  in units of 2π for every species, with the four constituent
  channels (antipodal, Hopf, throat, β-uplift, radial BS) each
  integer-quantized individually. The geometric structure of the
  ledger fixes the integer counts up to a per-species mode coupling.

- **Derived**: no, in the strict sense. The closure cycle's
  integer pattern is structural; the **conversion factor to ℏ in
  physical units** is not. Predicting ℏ in SI requires R_MID
  (the throat radius) to be geometrically determined from a
  self-consistency condition — open as THESIS.md "Self-consistent
  throat radius" target.

## Structural sub-target #3 verdict

Probe 5 (`tangherlini_omega_m_e_probe`) checks two natural
identifications:

- **Q1**: `ω(l=1, n=0) = 1` in canonical R_MID = ℏ/(m_e c) units?
  Observed: ω = 1.0547 — 5.47 % deviation from 1. Suggestive
  Compton-frequency match at the order-of-magnitude level, but not
  predictive.
- **Q2**: Lepton mass ratios match Tangherlini ω-ratios? Observed:
  largest ω-ratio in the catalog is 3.87, while m_μ/m_e = 207 and
  m_τ/m_e = 3477. The lepton mass ladder is **NOT in the Tangherlini
  eigenfrequency spectrum** — it lives in the locked surrogate's
  closure-quantum uplift β·max(0, k−3)² and the pinhole γ structure
  identified in the prior γ-offset probe.

The dimensional bridge is therefore **suggestive at the order-of-
magnitude level for the electron only**. BAM remains
**dimensional-ratio-complete** (predicts m_μ/m_e and m_τ/m_e at
sub-percent through the locked surrogate) and
**dimensional-scale-incomplete** (the absolute MeV scale is anchored
at m_e, not derived).

## Structural sub-target #4 — R_OUTER physically selected

Probes 6, 7, and 8 close out sub-target #4 (R_MID self-consistency)
in three steps:

**Probe 6 (`tangherlini_electron_scale_bridge`).** Two natural
R_OUTER conditions:
- Compton bridge `ω(1, 0) = 1`  →  R_OUTER ≈ 1.4490, R_MID = λ_C_reduced exactly.
- γ_lepton lock `Σ V_max[0..5] = 22.5`  →  R_OUTER ≈ 1.2623, ω = 1.054.

> **⚠ SUPERSEDED BY PR #271 — the radial scalar operator was corrected.**
> `tangherlini.radial.V_tangherlini` was short of the minimally coupled massless
> scalar master potential by an `ℓ`-independent `3A²/(4r²)`. Under the corrected
> operator `Σ_{l=0..5} V_max(l) = 22.83642` (**+1.50%**, an overshoot) while
> `Σ_{l=1..5} V_max(l) = 22.33119` (**−0.75%**) — so the sum closest to `22.5`
> **swaps channel sets**, and the claim that the `l = 0` channel closes the gap is
> **withdrawn, not replaced**. The numbers below are the legacy-operator values,
> retained as the historical record. See `docs/scalar_operator_audit.md`.

These differ by **14.79 %** and cannot both hold under the canonical
Tangherlini metric. Tension explicitly documented.

**Probe 7 (`compton_bridge_feasibility_probe`).** Re-runs the locked
lepton surrogate at the Compton-bridge γ = 23.63. Even with full β
re-tuning across integer windings {30π … 200π}, **no β recovers both
m_μ/m_e and m_τ/m_e at sub-percent** — best joint fit leaves 42 %
error. The Compton bridge is **mathematically definable but
physically vetoed** by the lepton spectrum. The γ-lock R_OUTER ≈
1.262 is the unique physical selection.

**Probe 8 (`R_outer_self_consistency_probe`).** Closes the loop:

  R_OUTER → γ_geometric(R) = Σ V_max[0..5] → locked surrogate spectrum → m_μ_pred, m_τ_pred.

Bisecting err_μ(R) and err_τ(R) **independently** for the muon and
tau anchors:

  - R*_μ = 1.262239
  - R*_τ = 1.262338
  - Cross-species agreement: **0.0078 %** (8 parts in 100,000)

Both species select the SAME R_OUTER to high precision. This is a
non-trivial test the framework PASSES — γ is a single parameter
that must fit two independent mass anchors, and the geometric
γ = Σ V_max(R) does so at R ≈ 1.262 simultaneously.

  - γ at R*: Σ V_max[0..5] = 22.4994 ≈ 22.5 (locked value).
  - phase_per_pass is **decoupled**: ±5 % perturbations shift R* by
    less than 10⁻⁴ %.
  - Moderate sensitivity to transport_strength (~7 % shift per 1 %
    change) and resistance_scale (~3 % shift per 5 % change).

**Verdict.** R_OUTER is **structurally selected** (cross-species
fixed point at 0.008 %) but **not fully geometric** (retains residual
phenomenological dependence on transport / resistance). The
self-consistency loop has a unique fixed point given the locked
phenomenological parameters; closing the loop without those
parameters is the remaining open piece.

## How this refines `docs/THESIS.md` "Where does ℏ enter?"

THESIS.md flagged two natural candidates: Aharonov-Bohm flux
quantization around the Hopf fibre, and discreteness of the
Tangherlini eigenvalue spectrum. The probe sequence has now
addressed both:

- The **Hopf AB form is verified**: `π·cos(χ)` matches to machine
  precision; spinor double-cover gives 2π·cos(χ); polar fibres
  χ ∈ {0, π/2, π} are integer-quantized. The Hopf-throat partnership
  contributes exactly one closure quantum at χ = 0. **Confirmed.**
- The **Tangherlini eigenvalue identification** with m_e c² holds
  approximately (5 %) for the electron only and fails to reproduce
  the species mass ratios. **Partial only.**

The closure-cycle action quantum picture is structurally complete
in geometric units; the SI-conversion gap is precisely identified
and reduced to **the 1.054 factor** at the γ-locked geometry:

```
ℏ ω(1, 0) = 1.054 · m_e c²    (at R_OUTER ≈ 1.262, the unique self-consistent R*)
```

The 1.054 is **structural**, not a fitted parameter — it is the
ω(1, 0) value at the cross-species fixed point. The Compton bridge
ω = 1 exactly is mathematically definable but physically vetoed.

## What's next (post-merge)

The closure-cycle integer-quantization AND the R_OUTER selection are
now both established. Two concrete open questions remain:

- **Closed-form expression for the 1.054 factor / inner boundary.**
  **Closed (2026-05-13, third reading).** The original 1.054 search
  in `factor_1054_search_probe.py` returned a negative result. The
  `scale_bridge_regularization_probe.py` reframed: ω(1, 0) is not
  a converged Sturm-Liouville eigenvalue and the 1.054 is a
  regularization artifact at ε = 5×10⁻⁴; the Compton bridge ω = 1
  is restorable at ε* ≈ 3.51×10⁻⁴. The
  `inner_boundary_derivation_probe.py` identifies the closure-
  quantum closed form: **ε = resistance / k_5⁴ = 7π / (100 · 5⁴) =
  3.5186×10⁻⁴**, which closes the Compton bridge to 0.04 %. Within
  the family `Nπ / (100·k_5^M)`, both (N = 7) and (M = 4) are
  uniquely selected by the bridge — neighbouring values miss by
  2 % or more. With this identification BAM is dimensional-scale-
  incomplete only modulo m_e; every geometric parameter is
  determined by the closure-quantum scaffolding.
- **Lift R_OUTER from phenomenological to fully geometric.**
  **Closed (2026-05-13).** Research thread:
  `docs/transport_resistance_research_plan.md`. Two probes:
  - `transport_resistance_origin_probe.py` — identifies
    `transport = 8π = 4·(2π)` (+0.13 %) and two within-1 % candidates
    for resistance (`7π/100` and `4·(ω(1,0) − 1)`).
  - `resistance_disambiguation_probe.py` — re-bisects R_OUTER under
    each candidate. The closure-quantum reading
    `transport = 8π, resistance = 7π/100` wins on every criterion:
    cross-species agreement 0.0021 % (tighter than locked baseline's
    0.0078 %), R*-match to locked baseline 0.031 %, γ at R* match to
    canonical 22.5 within 0.034 %. The eigenfrequency reading
    `4·(ω(1,0;R) − 1)` drifts R* by 0.31 % and is ruled out.
  - R_OUTER was reported as **structurally selected by closure-quantum
    invariants alone** — no transport or resistance constants entering
    the loop as free inputs — with the "dimensional-scale-incomplete"
    residual isolated to the 1.054 factor only (the m_e anchor).

> **⚠ REOPENED BY PR #271; SELECTOR SUPERSEDED BY PR #272.** The
> disambiguation above is an `R_OUTER` bisection, and that bisection was run
> with the pre-#271 radial operator. Three consequences. **(1)** The locked
> lepton Hamiltonian never sees `R_OUTER` at all — it consumes only `γ` — so
> the bisection cannot select a geometry from lepton observables. **(2)**
> Under the legacy operator the *rejected* candidate `4·(ω(1,0) − 1)` was in
> fact the **better-fitting** of the two (`+0.48 %` against `7π/100`'s
> `+0.94 %`); the selection rested entirely on the now-reopened bisection.
> **(3)** The conclusion nonetheless **survives**: under the corrected
> operator `ω(1,0) = 1.0558` drives the competitor to `+2.50 %`, so `7π/100`
> — which reads no radial eigenvalue — wins on proximity as well. The
> closed-form `ε = 7π/(100·k₅⁴)` bridge downstream is unaffected.
> **Conclusion survives; its stated reason does not.** See
> `docs/quark_residual_reaudit.md`.

## Cross-references

- `experiments/closure_ledger/closure_cycle_action_probe.py` —
  Layer-1 integer counts.
- `experiments/closure_ledger/closed_orbit_radial_action_probe.py` —
  Layer-2 integer counts under hard-wall BS.
- `experiments/closure_ledger/hard_wall_boundary_verification.py` —
  T² = −I forces Dirichlet at the throat.
- `experiments/closure_ledger/aharonov_bohm_hopf_fibre_probe.py` —
  angular Hopf-AB channel verified.
- `experiments/closure_ledger/tangherlini_omega_m_e_probe.py` —
  dimensional bridge is partial; ω↔m_e identification is 5 % off.
- `experiments/closure_ledger/tangherlini_electron_scale_bridge.py` —
  Compton bridge (R_OUTER = 1.449) vs γ-lock (R_OUTER = 1.262)
  tension explicitly documented (14.79 %).
- `experiments/closure_ledger/compton_bridge_feasibility_probe.py` —
  Compton bridge is physically vetoed: ~46 % mass error, no β recovers
  both species. γ-lock is the unique physical R_OUTER.
- `experiments/closure_ledger/R_outer_self_consistency_probe.py` —
  cross-species consistency at 0.008 %; R_OUTER selected by the loop,
  with residual phenomenological sensitivity in transport/resistance.
- `docs/odd_k_closure_lemma.md` — the Layer-1 universality lemma
  that the integer counts refine.
- `docs/quark_beta_status.md` — companion summary for the quark
  β-derivation thread.
- `docs/hbar_origin_research_plan.md` — original research plan.
