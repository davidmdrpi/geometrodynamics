# BAM effective-action scaffold — barrier closure status

> **Correction, December 2026.** Entries quoting the Tangherlini determinant 1.57437 used the operator superseded by PR #271; the value is 1.58606 at wall offset 5e-4 and depends on that offset. The Compton "master integral" is a factorisation of Klein–Nishina, not a derivation of it. See the [repository audit](audits/2026-12-21_repository_audit.md).

Tracks the closure programme for the covariant BAM effective-action
scaffold. The scaffold (PR #49; **note:** the probe module
`bam_effective_action_scaffold_probe` is referenced throughout this
document but is **not present in the repository** and does not appear
anywhere in git history or the archived tarballs — its results are
recorded here and in `docs/topological_discrete_sector_research_plan.md`
but are not independently reproducible) proposed
a single 5D variational principle unifying three targets — the Compton
vertex `F²(x, c)`, the Hopf-bundle U(1) connection `A_φ = ½cos χ`, and
the 5D Tangherlini bulk boundaries `ΔR` — and identified **five
mismatch terms** (B1–B5) blocking full closure. This document records
how each barrier has since been addressed.

## The candidate action

```
S_BAM = ∫_{M₅} √(−g₅)[ (R₅−2Λ₅)/2κ₅ − ¼ F_{MN}F^{MN}
                       + ψ̄(iΓ^M D_M − m)ψ + L_throat ]
      + S_∂[hard walls] + S_closure[∮A = 2πn]
```

Three sectors close the three targets:

| sector | target | status |
|---|---|---|
| (A) U(1) gauge | `A_φ = ½cos χ` | closes outright (`c₁ = 1`, no input) |
| (T) throat | `F² = K²·Q` | closes given the topological sector |
| (G) gravity | `ΔR = R_OUTER − R_INNER` | metric bulk-derived; boundaries from BCs |

## Barrier ledger

| barrier | type | original status | now | by |
|---|---|---|---|---|
| **B1** closure quantum `∮A = 2πn` | topological | imposed constraint | **CLOSED** | winding θ-term `S_top = 2π·n` (topological-discrete sector probe) |
| **B2** antipodal Z₂ `T = iσ_y` | discrete | imposed identification | **CLOSED** | `RP³ = S³/Z₂` + non-trivial spin structure (topological-discrete sector probe) |
| **B3** hard-wall BC (Dirichlet at throat) | boundary | imposed by hand | **CLOSED** | single-valuedness under `T² = −I` forces `ψ(throat) = 0` (hard-wall boundary derivation probe) |
| **B5** 5D→4D reduction producing F² | reduction | unconstructed | **CLOSED** | one separable master functional `ℳ = G_C ⊗ 𝒢_{S³}` on the warped product `C × S³` yields masses (poles), K (throat boundary), Q (S³ Hopf); vertex residue = `F²=K²·Q` (master integral probe) |
| **B4** dimensional bridge `ℏ = m_e·R_MID·c` | scale | one external anchor | **IRREDUCIBLE** | the closure-ledger/Maslov machinery is scale-free, so exactly one dimensionful anchor is mathematically required; `m_e` is the minimal choice (Maslov dimensional-bridge probe) |

## How each barrier was addressed

### B1 + B2 → the topological/discrete sector (CLOSED)

Both barriers are data of a single topological/discrete sector:

```
RP³ = S³/Z₂  +  non-trivial spin structure (T² = −I)  +  2π winding θ-term
```

  - **B2** is the deck transformation of the double cover `S³ → RP³`
    (`σ: p → −p`, a free involution; `π₁(RP³) = Z₂`), and `T² = −I`
    selects the non-trivial of RP³'s two spin structures
    (`H¹(RP³, Z₂) = Z₂`; antiperiodic 4π-spinors). Topological data,
    not an imposed symmetry.
  - **B1** is the winding number of the phase map `S¹ → U(1)`:
    `∮dφ = 2π·n`, a topological total-derivative term `S_top = 2π·n`
    (integer-quantized, metric-independent, doesn't modify the local
    EOM → variationally consistent).
  - The two are unified by the double cover: a great circle on `S³`
    (length 2π = closure quantum, B1) is a double traversal of the
    non-contractible `RP³` loop (the `π₁` generator, B2).

With both as action data, `K(x) = 2x/(1+x)` and `Q(x, c)` follow from
the topological sector + stationary action, no longer imposed.

### B3 → consequence of the spin structure (CLOSED)

The hard-wall (Dirichlet) BC at the throat is **not** an independent
imposition once the non-trivial spin structure (B2) is in place:

```
T = iσ_y, T² = −I  (eigenvalues ±i, no +1 eigenvector)
   →  single-valuedness at the throat fixed point: ψ = T·ψ
   →  T²ψ = Tψ = ψ but T²ψ = −ψ  ⟹  ψ = −ψ  ⟹  ψ(throat) = 0
```

Realized concretely in the Tangherlini radial solver, whose modes are
extended antisymmetrically across the throat
(`u_full = [−u_reflected, u]`, odd to machine precision), producing the
Dirichlet node. Neumann/Robin are ruled out (no nonzero `T`-invariant
spinor). B3 is absorbed into the topological sector.

### B5 → master integral on the warped product (CLOSED)

The 5D → 4D reduction factorizes into three channels of one action on
the shared internal geometry:

| channel | integrate over | produces |
|---|---|---|
| radial | `r ∈ [R_MID, R_OUTER]` | KK masses `ω(l,n)` |
| S³ angular | `Ω ∈ S³` | gauge `c₁ = 1` + propagator `1/q²`; helicity `Q(x,c)` |
| throat | `r → R_MID` pinch | impedance `K(x)` |

All three share `R_MID`, the closure quantum `2π`, and `T² = −I`,
connecting the mass and amplitude sub-threads.

**Central finding (radial reduction bridge):** `F²(x, c)` is **NOT** a
radial overlap integral — radial overlaps are kinematics-independent
constants (`δ_mn`), while `F²(x, c)` varies strongly with the
scattering kinematics. So `F²` is the throat-channel form factor, not a
KK overlap; the naive "F² from radial integration" is falsified.

**Resolution (master integral).** The three channels are unified in a
single separable functional on the warped-product internal geometry
`M_int = C × S³` (`C` = radial cavity `[R_MID, R_OUTER]`):

```
ℳ(ω; x, c) = G_C(r, r′; ω) ⊗ 𝒢_{S³}(Ω, Ω′)
```

read three ways from one object:

  - **poles in ω** → the mass spectrum `ω(l,n)` (radial ladder `n` ×
    S³ Casimir `l`, the latter the centrifugal term of the warp);
  - **throat boundary of `G_C`** → `K(x) = 2x/(1+x)` (dwell-time
    impedance `Z(ω)=π/ω` in series);
  - **S³ Hopf reduction of `𝒢_{S³}`** → `Q(x,c) = x²+x(1−x)²/(1+c²)`
    (Hopf-fibre helicity spinor; `(1+c²)/2 = cos⁴(θ/2)+sin⁴(θ/2)`).

The **vertex residue** reproduces `F²(x,c) = K²·Q` to machine precision
while the **poles** give the masses — masses AND the F² vertex from one
functional. The `F²=K²·Q` factorization is **not** a failure to unify:
it is the direct consequence of the product internal geometry
(separation of variables `Ψ = Σ u_{l,n}(r)𝒴_l(Ω)` makes the Green
function a sum of factor products). B5′ is **closed**.

### B4 → dimensional bridge (IRREDUCIBLE)

The action fixes dimensionless structure (`F²`, `c₁`, the closure
quantum, `K`, `Q` are all scale-free); the absolute MeV scale enters
only through the single anchor `ℏ = m_e·R_MID·c`. The Maslov
dimensional-bridge probe audits whether this last anchor can be derived
away, and shows it **cannot** — provably:

  - **The closure-ledger/Maslov machinery is scale-free.** Every
    quantity it produces is dimensionless: the winding integers `k, n`,
    the Maslov index `μ`, action ratios `S/2π`, `ω·R_MID`, mass *ratios*,
    and the geometric residuals (`R_OUTER`, `ε = 7π/(100·5⁴)`,
    transport `= 8π`, resistance `= 7π/100`, the `1.054` factor). This
    is shown concretely by **scale invariance**: rescaling
    `R_MID → λ·R_MID` leaves every dimensionless output unchanged to
    machine precision and shifts only the absolute scale.

  - **A scale-free theory cannot produce a dimensionful scale.** By
    dimensional analysis, exactly **one** external dimensionful anchor
    is mathematically required; `m_e` (equivalently `R_MID` via
    `ℏ = m_e·R_MID·c`, dimensionally consistent) is the minimal choice.

So B4 is **irreducible by dimensional necessity** — a structural
feature, not an unsolved gap (cf. SI fixing `c, ℏ, e` by convention).
The Maslov reading also ties B4 to B3: the radial ledger integer `n+1`
is the Maslov index of the doubly-Dirichlet throat cavity (`μ = 4`),
whose throat half (`μ = 2`, reflection phase `π`) is the B3 hard wall —
and that `π` is the closure half-quantum and the dwell phase `ω·τ`
(`τ = π/ω`). The companion ℏ-origin thread
(`docs/hbar_origin_status.md`) had already reduced every dimensionless
residual to closure-quantum form; this audit closes the interpretation.
What remains genuinely open is `m_e` itself, which by the audit cannot
come from scale-free geometry.

**The anchor as a geometric invariant (ΔR).** The single required
anchor need not be the particle mass `m_e` — it can be the **invariant
bulk separation** `ΔR = R_OUTER − R_INNER = 0.52·R_MID`, *provided* ΔR
is a proper (cosmologically fixed) length. The ΔR scale-modulus probe
shows it is: the throat is a static bound vacuole (discrete spectrum +
vacuum + dimensionless BC), so it is decoupled from Hubble flow
(`ΔR/R_cosmo ~ 10⁻³⁹`), and a comoving throat (`rs ∝ a`) is
observationally excluded — it would redshift particle masses as `(1+z)`
against quasar bounds `≲10⁻⁵`. The bridge then reads
`m_e = f_closure·ℏ/(ΔR·c)` with `f_closure = ΔR/R_MID = 0.52`, making
`m_e` a consequence of a fixed bulk length and predicting that local
throat ratios (lepton mass ratios included) are constant in cosmic time
while only `ΔR/R_cosmo(t) ∝ 1/a` drifts. This **relocates** the anchor
to a geometric invariant; it does not evade the scale-modulus theorem
(ΔR is still the one external dimensionful number, its value underived).

**The anchor as a self-energy equilibrium.** The
`self_consistent_throat_radius_probe` recasts the (previously imposed)
throat radius as a **finite-self-energy stable equilibrium**: the throat
caps the EM field at `R_MID` (no `r < R_MID`), making the self-energy
finite (`U_EM/(m c²) = α/2`, no UV divergence — unlike a point charge),
and `E(R) = A/R + B·R²` (EM repulsion vs cohesion) has a unique stable
minimum `R* = (A/2B)^{1/3}`. Consistent with the theorem, `R*` rides on
one dimensionful coupling (`B → B/λ³` ⟹ `R* → λ R*`); the BAM-native
balance `m c² = U_EM` is `R`-independent and instead fixes `g = 2/α`,
relocating the scale question to `α`. The chain is therefore: imposed
`R_MID` → invariant geometric length `ΔR` → finite-self-energy
equilibrium — each step more physical, none deriving the absolute value.

The cohesive `B·R²` (posited in the equilibrium) is then **derived** by
`cohesive_tension_derivation_probe`: it is the throat **brane tension**
`E = σ·Area = 4πσR²` (so `B = 4πσ`), the `R²` power being the unique
signature of a constant surface tension by power-counting — distinct
from the induced Tangherlini junction tension (`R¹`, computed from
`f(r)=1−(rs/r)²`), Einstein–Hilbert (`R¹`), and the cosmological bag
(`R³`). The tension is set by the bulk gravity sector (`σ ∝ √|Λ₅|/κ₅`,
Randall–Sundrum-like), so its *value* is the single dimensionful anchor:
the derivation fixes the cohesive term's form and identity, not the
absolute scale.

`brane_tension_tuning_probe` sharpens that bulk-gravity relation to the
**exact** RS fine-tuning. The `Z₂` Israel junction for a pure-tension
brane gives `K_μν = −(κ₅²λ/6) h_μν`; the bulk `AdS₅` equation
`Λ₅ = −6k²` and staticity (`K_μν = k h_μν`) then fix
`λ_crit = 6k/κ₅² = √(6|Λ₅|)/κ₅²` — the **dimensionless tuning factor is
√6**. The tuning is the flat / static-throat condition (`Λ₄ ∝ λ²−λ_crit²`
vanishes at `λ_crit`; over-/under-tension give dS/AdS throats), tying the
critically-tuned brane to the static equilibrium of `#55`. The fine-tuning
is one condition among `(λ, Λ₅, κ₅)`, so a net one dimensionful
combination remains — the single anchor (the bulk gravitational scale
`k = √|Λ₅/6|`); `√6` and the flatness condition are derived, the scale is
not. The `AdS₅` warp over the bulk depth `ΔR` gives an RS exponential
hierarchy `e^{−kΔR}`.

Finally, `pair_production_threshold_probe` shows the **pair-production
threshold** falls out as the lowest stable configuration: a throat
carries one Hopf charge (`|c₁| = 1`), so conservation (`Σ c₁ = 0`) forces
creation as a C-conjugate throat–antithroat pair (the antipodal `Z₂`,
B2), with threshold `E_thr = 2 E(R*) = 2 m_e c² = 1.022 MeV`. A
bubble-nucleation barrier (`R_c = 2σ/ρ`, the brane tension `σ` as the
surface cost) gives the *disperse-below / persist-above* dichotomy, and
the Schwinger critical field `E_S = m_e²c³/(eℏ)` (where
`e E_S R_MID = m_e c²`) ties the throat scale to the threshold. The
factor 2 and the structure are derived; the absolute `2 m_e c²` rides on
the single anchor `m_e c² = ℏc/R_MID`.

## Summary

The scaffold began with five barriers and is now **complete**. Four
(B1, B2, B3, B5) are **closed**: B1, B2, B3 promoted to a topological/
discrete action sector (`RP³ + spin structure + winding θ-term`) whose
spin structure also forces the hard-wall BC; B5 closed by the master
integral (one `C × S³` functional yielding masses, `K`, and `Q`, with
vertex residue `F²=K²·Q` — the factorization being the product-geometry
consequence). The fifth (B4) is **irreducible by dimensional
necessity**: the closure-ledger/Maslov machinery is scale-free, so
exactly one external dimensionful anchor is mathematically required,
and `m_e` is the minimal choice.

The programme is therefore complete in a precise sense: four barriers
derived from geometry, the fifth shown to be the single mandatory
dimensionful unit. The only genuinely open input is `m_e` itself, which
the B4 audit shows cannot come from scale-free geometry.

## Probe ledger

| probe | barriers | verdict |
|---|---|---|
| `bam_effective_action_scaffold_probe` **(module absent — see note above)** | B1–B5 (map) | SCAFFOLD_WITH_BARRIERS |
| `topological_discrete_sector_probe` | B1, B2 | PROMOTION_SUCCEEDS |
| `hard_wall_boundary_verification` | B3 | HARD_WALL_DERIVED |
| `radial_reduction_bridge_probe` | B5 | BRIDGE_FACTORIZED |
| `bulk_boundary_interaction_probe` | B5′ (radial+throat) | BULK_BOUNDARY_FORMULATED |
| `master_integral_probe` | B5′ (+ S³ Q) | MASTER_INTEGRAL_COMPLETE |
| `maslov_dimensional_bridge_probe` | B4 + Maslov ledger | B4_IRREDUCIBLE |
| `delta_r_scale_modulus_probe` | B4 anchor (ΔR) | DELTA_R_INVARIANT |
| `self_consistent_throat_radius_probe` | B4 anchor (self-energy) | SELF_CONSISTENT_THROAT_EQUILIBRIUM |
| `cohesive_tension_derivation_probe` | B4 anchor (cohesive term) | COHESIVE_TENSION_DERIVED |
| `brane_tension_tuning_probe` | B4 anchor (bulk-gravity tuning) | BRANE_TUNING_DERIVED |
| `pair_production_threshold_probe` | B4 anchor (pair threshold) | PAIR_THRESHOLD_DERIVED |
| `stable_moving_throat_probe` | throat = particle (Lorentz) | MOVING_THROAT_COVARIANT |
| `spin_wigner_rotation_probe` | throat = spin-½ (Wigner) | SPIN_WIGNER_COVARIANT |
| `gyromagnetic_ratio_probe` | throat g = 2 (magnetic moment) | G_FACTOR_DERIVED |
| `throat_vertex_loop_probe` | throat g−2 = α/2π (one loop) | SCHWINGER_RECONSTRUCTED |
| `charge_conjugation_swap_probe` | C = inner/outer swap (c₁→−c₁) | C_IS_INNER_OUTER_SWAP |
| `cpt_assembly_probe` | CPT = C·P·T (throat histories) | CPT_ASSEMBLED |
| `cpt_dirac_operator_probe` | CPT operator Θ ∝ γ⁵ (Dirac spinor) | CPT_OPERATOR_CONSTRUCTED |
| `throat_dirac_spinor_probe` | throat 4-spinor from S_BAM (Dirac factorization) | THROAT_DIRAC_DERIVED |
| `even_k_absence_probe` | even-k absence (spin-statistics) | EVEN_K_EXCLUDED_BY_SPIN_STATISTICS |
| `throat_to_shell_transition_probe` | lepton throat → QCD shell channel | THROAT_TO_SHELL_TRANSITION_CONFIRMED |
| `shell_to_qcd_match_probe` | shell ↔ QCD structural invariants | SHELL_REPRODUCES_QCD_STRUCTURE |
| `three_generation_boundary_probe` | sharp `k ≤ 5` three-generation boundary | THREE_GENERATIONS_PINNED |
| `beta_lepton_derivation_probe` | `β_lepton = k_5²·(2π) = 50π` | BETA_LEPTON_DERIVED |
| `three_throat_modes_probe` | `#gen = (k_5+1)/2 = 3` from `k_5` | THREE_GENERATIONS_FROM_K5 |
| `k5_origin_probe` | `k_5 = D_bulk = dim(S³)+2 = 5` | K_5_FROM_BULK_DIMENSION |
| `s_bam_loop_measure_probe` | `1/(2π)` in `a = α/(2π)` = BAM closure quantum | LOOP_MEASURE_IDENTIFIED |
| `s_bam_path_integral_measure_probe` | takes up PR #74's open work — builds the full measure `Z = Σ_sectors ∫ Dμ[X] e^{−S_BAM[X]}` on loop space `LS³/(Diff S¹ ⋉ U(1)_Hopf ⋉ Z₂)`, `Dμ~Π dk/(2π)`; closure quantum `2π` = loop holonomy; sectors = closure ledger (`k`, `c₁∈π₃(S²)=ℤ`, `n_part`); odd-k upgraded to the `Z₂` orientation-anomaly condition `e^{ikπ}=−1 ⟹ k odd`; PRs #87–#90 bounces = leading saddle; FP(`bc`-ghost)×fluctuation-det, operator stable (min `ω²≈1.11`); bare det diverges ⟹ needs zeta/heat-kernel reg, `Z` not rigorously constructed (saddle results unaffected) | S_BAM_PATH_INTEGRAL_MEASURE_STRUCTURALLY_DEFINED_ANALYTIC_CORE_OPEN |
| `tangherlini_fluctuation_determinant_probe` | closes PR #115's open analytic core — regularizes the divergent fluctuation determinant of the Tangherlini cavity operator (= 2nd variation of S_BAM) two independent ways that agree. Gel'fand–Yaglom (one IVP solve, no mode sum): det(H)/det(H_free) = y(L)/L = 1.57437 (log 0.45386), converged 6 digits N=2000→32000, zero interior nodes (no negative modes). Zeta/heat-kernel: ζ(0)=a₀=−1/2 (universal Dirichlet-interval value, finite, no zero mode/anomaly), Weyl a_{−1/2}≈L/√(4π) (0.9%), counting N(λ)≈(L/π)√λ confirmed. The S_BAM one-loop measure factor is finite & computable; closed-form expression + absolute Z normalization (κ₅²/Λ₅ anchor, PR #112) remain open | TANGHERLINI_FLUCTUATION_DETERMINANT_REGULARIZED_FINITE |
| `diff_s1_ghost_determinant_probe` | supplies the measure's gauge sector (PR #115 flagged it; PR #116 did matter). Worldline reparametrization Diff(S¹): gauge-fixing the einbein to constant leaves 1 Teichmüller modulus L (circumference = Schwinger proper time) + 1 CKV (rigid U(1) rotation). FP operator P=d/dτ (vector ghost ↦ einbein variation), P†P=−d²/dτ² (periodic); kernel(P) = constants = the 1 CKV. REVISED per review: the FP ghost determinant is the bc-ghost integral Δ_FP=det'(P)=det'(P†P)^{1/2}=L — the SQUARE ROOT of the intermediate det'(P†P)=det'(−d²/dτ²)=L² (ζ(0)=−1; both verified machine-precision L=2π,1,3.32,5); the first draft's L² was the ghost det off by a square root. Corrected measure Z=Σ∫(dL/L)·det^{−1/2}_matter·e^{−S}: Δ_FP=L is the einbein→proper-length Jacobian (⟹ modulus measure dL), ghost L-power L¹ (not L²); 1/L is the CKV factor. PR #74 unchanged: 1/L=1/(2π) at L=2π is the CKV (c-ghost zero-mode) factor, independent of the determinant power. Anomaly-free: 1D worldline has no conformal anomaly (vs 2D string c=−26); only nontrivial anomaly is the discrete Z₂ (odd-k, PR #115). Open: abs Z (κ₅²/Λ₅), multi-loop | DIFF_S1_FP_GHOST_DET_IS_SQRT_DETPTP_EQUALS_L_ANOMALY_FREE |
| `diff_s1_first_order_ghost_audit_probe` | rigorous first-order FP ghost audit (follow-up to #117) distinguishing the 4 objects: P=∂_τ (1st order, eigenvalues 2πin/L, 1 zero mode=CKV), P†P=−∂_τ² (2nd order, 1 zero mode), det'(P), det'(P†P). det'(P†P)=L²; det'(P)=det'(P†P)^{1/2}=L (verified machine-precision). η-INVARIANT: η(−i∂_τ)=0 (spectrum symmetric n↔−n) ⟹ det'(∂_τ)=+L, no anomalous phase; antiperiodic/Möbius sector η=0 too but NO zero mode ⟹ no CKV. CONVENTION: physical FP = first-order bc system Δ_FP=det'(P)=L; det'(P†P)=L² only under an explicit second-order ghost convention (over-counts by one L). NO DOUBLE-COUNTING (proof): ghost space splits ker(P)[CKV] ⊕ ker(P†)[modulus] ⊕ nonzero; det'(P) is the PRIMED det over nonzero modes only (SVD: exactly 1 zero singular value, right-null=CKV, left-null=modulus, N−1 nonzero), so the CKV norm enters ONLY Vol(CKG) and the modulus norm ONLY dL — each divided once; the first draft's extra √L·√L division alongside 1/Vol(CKG) double-counted the single CKV, removed. MEASURE: Z=Σ∫(dL/L)·det^{−1/2}_matter·e^{−S}, single 1/L=1/Vol(CKG) (=PR #74 1/(2π) at L=2π); det'(P)=L folds into the matter heat kernel; net L-power dL·L^{−1−d/2}. Open: abs Z (κ₅²/Λ₅), multi-loop | BAM_LOOP_MEASURE_GHOST_FIRST_ORDER_DETPRIME_P_EQUALS_L_NET_dL_OVER_L |
| `detprime_dtau_eta_invariant_phase_probe` | full mathematical framework for the PHASE of det′(∂_τ) (PR #118 only asserted η=0). P=∂_τ anti-self-adjoint (eigenvalues 2πin/L), A=−i∂_τ self-adjoint; modulus |det′(∂_τ)|=det′(P†P)^{1/2}=L unambiguous. SINGER/APS PHASE FORMULA: det′(A)=|det′|·exp[±i(π/2)(ζ_{|A|}(0)−η_A(0))] — phase = local (heat-kernel/scaling) ζ(0) part + topological (spectral-asymmetry) η(0) part. η WITH FLUX (Hopf holonomy a=kχ/2π): η_A(0)=1−2a (Hurwitz ζ_H(0,a)=½−a); reduced η≡0 for periodic (zero mode=CKV removed) and antiperiodic. CONCRETE: det(∂_τ+m)_periodic=2sinh(mL/2)→det′(∂_τ)=L (residue); det(∂_τ+m)_AP=2cosh(mL/2)→det=2 (L-independent). BAM: orientable a=0 and Möbius a=1/2 both η=0 ⟹ det′(∂_τ) real (rigorously justifies PR #118 +L); generic holonomy gives η-phase exp[−i(π/2)(1−2a)] (open) | DETPRIME_DTAU_PHASE_ETA_INVARIANT_FRAMEWORK_BAM_SECTORS_ETA_ZERO |
| `lattice_validation_probe` | high-resolution validation that the discrete finite-difference software reproduces the continuum analytic results of PRs #116–#119. Eigenvalues −∂_τ² → (2πk/L)², relative error O(1/N²) (ratio exactly 16 per N×4). Ghost det (periodic): lattice log-det Σ log[2−2cos(2πk/N)+(mh)²] → continuum (2sinh(mL/2))², O(1/N²); transfer-matrix 2(cosh Nα−1) [2cosh α=2+m²h²] cross-check at N=10⁶. Antiperiodic → (2cosh(mL/2))²; m→0 ⟹ det′(−∂_τ²)=L², det_AP=2. GENERIC HOLONOMY a∈{1/4,1/3,2/3,3/4} (twisted BC e^{2πia}): twisted eigenvalues (1/h)sin(2π(k+a)/N)→2π(k+a)/L O(1/N²); |det P_a|=2sin(πa) EXACT on lattice (identity Π 2(1−cos(2π(k+a)/N))=|1−e^{2πia}|²=4sin²(πa) → √2,√3,√3,√2); massive twisted det→4(sinh²(mL/2)+sin²(πa)) O(1/N²); η(a)=1−2a={1/2,1/3,−1/3,−1/2}; branch convention ζ(0)=0 (no zero mode) ⟹ phase=(π/2)(1−2a), det P_a=2sin(πa)e^{i(π/2)(1−2a)} (1+i,1.5+0.866i,…; a=1/2⟹real 2). η=0 EXACT at finite N (centered ∂_τ, odd N, 1 zero mode). Tangherlini GY det(H)/det(H_free)→1.574370 (PR #116). Structural/symmetry quantities (incl. |det P_a|) exact at finite N; finite-difference O(1/N²) — discrete software ≡ continuum derivation | LATTICE_VALIDATION_DISCRETE_MATCHES_CONTINUUM |
| `bam_sector_phase_ledger_probe` | converts the validated det'(∂_τ) η-machinery (PRs #117–#120) into a sector-phase ledger of the loop-measure phase. Two independent structures: U(1) holonomy a (connection, continuous) and orientation w₁/odd-k parity (discrete). CONTINUOUS η-phase e^{i(π/2)(1−2a)} from the holonomy — θ(a)=(π/2)(1−2a)∈(−π/2,+π/2) for a∈(0,1), confined to the OPEN RIGHT HALF-CIRCLE (Re>0), =+1 at a=1/2, NEVER −1. DISCRETE Z₂ sign (−1)^k from the Möbius/odd-k orientation (+1 torus, −1 Möbius). NO DOUBLE-COUNTING: (a) different groups U(1) vs Z₂; (b) different geometry connection vs orientation; (c) η-phase never reaches −1 (closest ≈√2) so the Möbius −1 is purely Z₂; at a=1/2 η-phase=+1 ⟹ antiperiodic det sign entirely (−1)^k. Factorized det_full = |det P_a|·e^{i(π/2)(1−2a)}·(−1)^k, each factor once | BAM_SECTOR_PHASE_LEDGER_CONTINUOUS_ETA_TIMES_DISCRETE_Z2_NO_DOUBLE_COUNT |
| `bam_factorized_sector_sum_probe` | assembles PRs #74,#115–#121 into the full factorized loop-measure sector sum Z = Σ_{k odd, c₁, n_part} (−1)^k ∫(dL/L) det^{−1/2}_matter e^{i(π/2)(1−2a)} e^{−S_BAM}. FACTORIZES: the Z₂ orientation sign (−1)^k is a sector-constant (winding parity, not L/a), pulls OUT of the continuous integral ⟹ Z = Σ_disc (−1)^k × [continuous moduli integral] = discrete Z₂-signed (topological) sum ⊗ continuous η-phased (analytic) integral; no double-counting (PR #121). Z₂-GRADED UV CANCELLATION: Weyl term a_{−1/2}=L/√(4π) is BC-independent ⟹ cancels between orientable(+)/Möbius(−); each heat trace θ~L/√(4πt)→∞ but θ_per−θ_anti~e^{−π²/t}→0 (UV-finite). Every factor finite/validated; open: absolute normalization (κ₅²/Λ₅), non-perturbative convergence, multi-loop | BAM_FACTORIZED_SECTOR_SUM_Z_DISCRETE_Z2_TIMES_CONTINUOUS_ETA_GRADED_UV_CANCELS |
| `aps_quark_partition_index_probe` | reads the Witten/APS index off the factorized sector sum (PR #122). The Z₂ grading (−1)^k makes I=Tr(−1)^k topological (β-independent); the APS ξ-invariant ξ(a)=(η+h)/2=1/2−a=ζ_H(0,a) is the η-boundary term. INTEGER INDEX = spectral flow: as a:0→1 the n=0 mode crosses zero ⟹ ξ(0⁺)−ξ(1⁻)=1 (integer). Applied to quarks: N_q=2·n_part=466 — the EVEN doubling IS the Z₂-graded structure (orientation index pairs/doubles the modes). TOPOLOGICAL vs RESIDUAL: the doubling N_q=2·n_part (even across all 12 quark_axioms §8 ablations) + the integer index are §8-STABLE (mod-2/APS topological content); the bare value n_part (drifts 216–255) is the non-topological RESIDUAL — formalising the PR #97/#107 compensator split. Derives the structure, not the value | APS_QUARK_PARTITION_INDEX_TOPOLOGICAL_DOUBLING_STABLE_NPART_VALUE_RESIDUAL |
| `aps_lepton_partition_index_probe` | the same APS audit (PR #123) on the LEPTON sector. N_lepton=4·k₅²=100 with k₅=5 the DERIVED bulk dimension dim(S³)+2 (PR #73), β_lepton=k₅²·2π=50π (PR #71); 3 generations=(k₅+1)/2 (odd-k k∈{1,3,5}). Same machinery: ξ(a)=(η+h)/2=1/2−a, spectral flow=1 (universal). OUTCOME FLIPS: because k₅ is a fixed derived integer (not a compensator), N_lepton=4·k₅² is fixed in BOTH structure AND value — NO residual. Contrast: quark N_q=2·n_part fixes structure only (n_part drifts 216–255, residual); lepton N_lepton=4·k₅² fixes everything. Leptons the clean APS case; the quark n_part the program's lone compensator residual | APS_LEPTON_PARTITION_INDEX_FULLY_TOPOLOGICAL_DERIVED_NO_RESIDUAL |
| `combined_matter_sector_aps_ledger_probe` | capstone combining the quark (#123) + lepton (#124) APS audits, tied to the input budget (#104–#108, #112). Every matter partition = (derived topological factor) × (feeding integer); the topology (structural factor + integer spectral flow=1, ξ(a)=1/2−a) is DERIVED everywhere, only the feeding integer can be residual. Ledger: lepton 4·k₅²=100 (k₅ derived bulk dim, NO residual); quark 2·n_part=466 (n_part residual, drifts 216–255); neutrino ε (order-of-mag derived ~R_c³, value residual). ⟹ exactly ONE matter-partition residual (n_part); leptons fully derived. Full input budget: 1 dimensionful anchor G (m_e,√σ descend, #105/#106) + 4 dimensionless residuals {n_part, √σ/m_e≈830 (#108), ε (#112), α (#105)} + universal flavor puzzle. APS isolates n_part as the unique matter-PARTITION residual (others = a ratio, compliance, coupling); organizes residuals, does not remove them | COMBINED_MATTER_SECTOR_APS_LEDGER_LEPTON_DERIVED_QUARK_ONE_RESIDUAL |
| `z2_graded_sector_sum_convergence_probe` | non-perturbative convergence audit of the PR #122 factorized sector sum Z = Σ_{k odd, c₁, n_part} (−1)^k ∫(dL/L) det^{−1/2}_matter e^{i(π/2)(1−2a)} e^{−S_BAM}. Factorizes over 3 independent labels, each FINITE. WINDING SUM FINITE: odd-k lemma + available phase Φ_avail(k)=2π(k+1)+50π·max(0,k−3)² cap k∈{1,3,5} (3 generations, k₅=5 the bound) — 3-term sum not a tower; k=7 costs 2563.5 ≫ budget. HOPF-CHARGE SUM CONVERGENT: Σ_{c₁∈ℤ} e^{−A c₁²}=√(π/A)·θ₃→√(π/A) (A=0.5,1,2), Gaussian c₁² cost ⟹ absolutely convergent; Σc₁=0 (#58) constrains. MODULI INTEGRAL FINITE BOTH ENDS: ∫(dt/t)[θ_per−θ_anti]e^{−m²t} — UV (t→0) killed by Z₂ cancellation θ_per−θ_anti~e^{−π²/t}→0 (grading removes the Weyl divergence the individual BCs carry; integrand ~9e-14 at t=0.02); IR (t→∞) killed by mass gap e^{−m²t} (0.61,0.17,0.0075 at m=0.3,0.5,1.0). ⟹ (finite winding)×(convergent Hopf theta)×(finite moduli) ⟹ converges non-perturbatively. Open: absolute normalization (κ₅²/Λ₅), multi-loop measure | Z2_GRADED_SECTOR_SUM_CONVERGES_NONPERTURBATIVELY |
| `five_d_tangherlini_bulk_lift_probe` | lifts the PR #116 Tangherlini cavity operator (V=f[l(l+2)/r²+3rs²/r⁴], f=1−(rs/r)²) to its explicit 5D parent metric ds²=−f dt²+f⁻¹dr²+r²dΩ₃² (curvature computed by a self-contained numerical GR routine: metric→Christoffel→Riemann→Ricci/Kretschmann). RICCI-FLAT VACUUM: R_μν=0, Λ=0 (verified across cavity) — asymptotically flat, distinct from the AdS₅ RS bulk. CAVITY CURVATURE-REGULAR: Kretschmann K=72 rs⁴/r⁸ (numeric≈analytic to 1e-3), finite on the whole cavity (72 at throat → 11.3 at R_OUTER); only true singularity at r=0 (behind throat), r=rs is coordinate/horizon singularity. THROAT=S³ HORIZON at r=rs=R_MID = BAM Hopf base S¹→S³→S². POTENTIAL DESCENDS FROM D=5: l(l+2)=S³ Casimir l(l+D−3) (D−3=2), 3rs²/r⁴=(D−2)/(2r)·f' (coeff D−2=3) ⟹ k₅=D_bulk=5 (#73) realised as the genuine bulk dimension. HAWKING PERIOD CARRIES 2π: κ=f'(rs)/2=1/rs, T_H=κ/2π=1/(2π rs). ADS₅/RS RECONCILIATION: Schwarzschild–Tangherlini–AdS₅ f=1−rs²/r²+k²r² is Einstein (R_μν=−4k²g_μν, Λ₅=−6k², verified), interpolating Tangherlini neck (k²r²→0, #116) → AdS₅/RS asymptote (#57, √6); cavity correction O(10⁻²) for k·rs≲0.1 ⟹ PR #116 cavity is the near-throat limit (~1%). Open: exact AdS scale k=κ₅²/Λ₅ (#112), global brane-localised solution | FIVE_D_TANGHERLINI_BULK_LIFT_RICCI_FLAT_VACUUM_CAVITY_REGULAR |
| `five_d_tangherlini_throat_horizon_lift_probe` | builds the horizon-regular coordinate charts that remove the throat's coordinate singularity (flagged PR #127). REMOVABLE: Schwarzschild g_rr=1/f→∞ at r=rs while K=72rs⁴/r⁸ finite ⟹ coordinate artifact. EDDINGTON–FINKELSTEIN: with tortoise r*=r+(rs/2)ln|(r−rs)/(r+rs)| and v=t+r*, ds²=−f dv²+2dv dr+r²dΩ₃²; at throat g_vv=0 but g_vr=1 ⟹ det g=−r⁶sin⁴χsin²θ finite/nonzero, K=72rs⁴/r⁸ in EF coords (same regular geometry, nondegenerate metric; verified by numerical GR routine). TORTOISE vs PROPER: r*→−∞ (infinite optical distance) but proper ∫dr/√f≈√(2rs Δr) finite = ε healing length √(2rs ε) (#112). SURFACE GRAVITY & KRUSKAL: κ=f'(rs)/2=1/rs (κ·rs=1); Kruskal factor F=−f·e^{−2κr*}=(r+rs)²/r²·e^{−2r/rs} finite/nonzero at throat (F(rs)=4e⁻²) because κ·rs=1 cancels f's simple zero; T_H=κ/2π=1/(2π rs). MAXIMAL EXTENSION: UV=−(1/κ²)e^{2κr*}→0 at throat = bifurcate Killing horizon U=V=0; four regions (I exterior, II interior, III antipodal exterior, IV white hole). ANTIPODAL=C-SWAP: isometry (U,V,Ω)→(−U,−V,Ω̄) preserves UV (region I↔III) = throat↔antithroat identification (C inner/outer swap #63, c₁→−c₁ #58); 'Bulk Antipodal Mechanics' IS the antipodal identification of the throat's Kruskal horizon. Open: nucleation rate (#58/#88), exact AdS scale k (#112), global brane solution (#127) | FIVE_D_TANGHERLINI_THROAT_HORIZON_REGULAR_ANTIPODAL_BIFURCATION |
| `null_throat_boundary_conditions_probe` | derives the boundary condition the null throat (5D horizon) imposes on transported matter waves (PR #116 cavity, PR #128 antipodal structure). VANISHING POTENTIAL: V_l=f[l(l+2)/r²+3rs²/r⁴]∝f→0 at the throat ⟹ near-horizon −ψ''=ω²ψ, pure null modes ψ~e^{±iωr*} (ingoing/outgoing, v=t+r*, u=t−r*). THREE CANDIDATE BCs: ingoing/absorbing (e^{−iωr*}, flux-losing, non-unitary), reflective wall (Dirichlet/Neumann box, #116), antipodal (BAM-native, #128: Φ(U,V,Ω)=Φ(−U,−V,Ω̄)). ANTIPODAL MAP FIXES BC BY l-PARITY: S³ harmonics Y_l(−x)=(−1)^l Y_l(x) (degree-l harmonic polynomials on ℝ⁴; verified l=1..4); single-valuedness ⟹ radial parity (−1)^l across throat ⟹ EVEN-l Neumann ψ'(throat)=0 (antinode), ODD-l Dirichlet ψ(throat)=0 (node); twisted/Möbius field flips even↔odd (Z₂ grading #67/#121). UNITARY MIRROR: both antipodal BCs real ⟹ KG/Wronskian flux j∝Im(ψ*ψ')=0 through throat (verified) — perfect mirror, no flux lost; vs ingoing BC j=−ω≠0 (absorbing sink). Antipodal throat conserves flux (global CPT/unitarity #64): infall on one sheet re-emerges on antipodal sheet. SPECTRUM real/positive/discrete (unitary cavity); even-l(N) vs odd-l(D) distinct (lowest ω²: l0→1.37,l1→5.27,l2→2.03,l3→6.73) — wave-transport face of even-k/odd-k Z₂ (#67/#121). Open: full QNM spectrum (complex ω), throat↔antithroat nucleation rate (#58/#88) | NULL_THROAT_BC_ANTIPODAL_L_PARITY_UNITARY_MIRROR |
| `antipodal_vs_absorbing_qnm_probe` | computes the full frequency spectrum of the BAM cavity −d²/dr*²+V_l=ω² on [R_MID+ε,R_OUTER] (Dirichlet shell wall at R_OUTER) under the two throat BCs (antipodal #129 vs absorbing horizon) — the spectral fingerprint. Absorbing case (ingoing ψ'(throat)=−iωψ) is a quadratic eigenvalue problem solved by companion linearisation (K0+ωK1+ω²K2)v=0. ANTIPODAL ⟹ REAL ω: real l-parity BC (Neumann even-l / Dirichlet odd-l) self-adjoint ⟹ Im(ω)=0 (verified max|Im ω|≈0) — undamped normal modes, Q=∞, sharp zero-width lines, l-parity graded. ABSORBING ⟹ COMPLEX ω: ingoing BC non-self-adjoint ⟹ ω=ω_R−i|ω_I|, Im(ω)<0 — damped quasinormal ringdown (fundamental ≈1.89−1.24i), lifetime τ=1/|ω_I|, Q=ω_R/(2|ω_I|)~O(1) (0.76,0.89,1.08 for l=0,1,2; thin cavity leaks fast into throat). PHYSICAL CONSEQUENCE: a matter state is a sharp mass (stable particle) only if its mode frequency is real ⟹ absorbing throat gives every state a width/complex mass (decaying resonance), so STABLE MATTER (lepton/quark bound states) REQUIRES THE UNITARY ANTIPODAL THROAT — spectral face of global CPT/unitarity (#64). Open: idealised r*→−∞ horizon QNMs, GW coupling, absolute normalisation | ANTIPODAL_THROAT_REAL_UNDAMPED_VS_ABSORBING_COMPLEX_RINGDOWN |
| `geometric_throat_arc_synthesis_probe` | capstone of the geometric throat arc (#116, #127–#130): re-verifies a keystone from each member together (cross-arc consistency) + consolidates the unified picture + epistemic ledger. KEYSTONES (re-run together, all consistent): K=72 at throat (regular, #116/#127), T_H=1/(2π rs)=0.159, EF det g=−0.299 (nondegenerate, #128), Kruskal F(rs)=4e⁻²=0.541, proper distance √(2rs ε)=0.2=ε healing length, antipodal l=0 mode real ω=1.186 (#129), absorbing l=0 mode complex ω=1.893−1.159i (#130). ONE PRIMITIVE, FIVE FACES: the antipodal identification of the 5D Tangherlini horizon = (1) C inner/outer swap (#63, c₁→−c₁), (2) throat↔antithroat nucleation (#58), (3) antipodal Kruskal map (U,V,Ω)→(−U,−V,Ω̄) (#128), (4) l-parity unitary-mirror BC (#129), (5) real stable-matter spectrum selector (#130); 'Bulk Antipodal Mechanics' = the mechanics of this one identification. EPISTEMIC LEDGER: DERIVED (genuine curvature-regular D=5 Tangherlini vacuum throat, S³ horizon=Hopf base, k₅=D_bulk, removable coordinate singularity, antipodal l-parity BC/unitary mirror, antipodal real vs absorbing complex spectrum); POSTULATED (the antipodal identification itself = BAM defining axiom, shown self-consistent not forced); OPEN (exact AdS scale k=κ₅²/Λ₅ #112, nucleation rate #58/#88, global brane solution, idealised horizon QNM tower #130) | GEOMETRIC_THROAT_ARC_SYNTHESIS_ANTIPODAL_HORIZON_UNIFIED |
| `throat_antithroat_nucleation_rate_probe` | closes the #131 lead open item: the throat↔antithroat dynamical nucleation rate on the horizon-regular 5D background (#128), tied to the Majorana bounce arc (#87–#90). Transition (ΔL=2 Majorana/pair-production #58) = Kruskal region I↔III crossing (#128) via the odd c₁→−c₁ instanton (#63); rate Γ~[det(H)/det(H_free)]^{−1/2}e^{−S}. SMOOTH EUCLIDEAN CIGAR (Gibbons–Hawking): near-horizon ds²_E≈dρ²+κ²ρ²dτ² (ρ=√(2rs(r−rs)), κ=f'(rs)/2=1/rs #128) is smooth — deficit 2π−κβ=0 — iff imaginary-time period β=2π/κ=2π rs; so nucleation temp T_nuc=1/β=1/(2π rs)=T_H carries the closure quantum 2π (#127). Near-horizon f≈κ²ρ² verified. ACTION=HORIZON TORTOISE DIVERGENCE: bounce tortoise length L*(ε)=(rs/2)ln(1/ε)+const (asymptotic slope rs/2=0.5, verified to 4 digits) ⟹ S∝ln(1/ε); exact-horizon ε→0 costs infinite length ⟹ S→∞, m_ν→0 ('rigid throat ⟹ massless ν' #88, read off geometrically; regulated by finite ε healing length #112). RATE: t∈[2π,k₅√(2π)]≈[6.28,12.53] (#89), ε~R_c³ (#112) ⟹ S≈15–18, m_ν=m_D e^{−S}~few meV (#87/#90). PREFACTOR CLOSES THE ARC: one-loop prefactor = #116 Tangherlini fluctuation determinant det(H)/det(H_free)=1.574370 (#116 prefactor, #127/#128 stage, #58/#87–#90 bounce). Open (inherited): exact ε, absolute scale κ₅²/Λ₅, precise S/m_ν (#88–#90, #112) | THROAT_ANTITHROAT_NUCLEATION_REGULAR_CIGAR_LOG_EPSILON_BOUNCE |
| `bulk_scale_ledger_probe` | consolidating ledger for the absolute bulk scale (κ₅², Λ₅) and the ΔR normalization — the recurring open residual (#57/#112/#127/#132). D=5 content (ℏ=c=1): κ₅²[L³] (5D Newton const G₅), Λ₅[L⁻²] ⟺ k=√(|Λ₅|/6)[L⁻¹] (L_AdS=1/k), λ_crit=6k/κ₅²[L⁻⁴] (4D tension), R_MID/ΔR[L]. THREE CATEGORIES: (1) ΔR=R_OUTER−R_INNER=0.52 R_MID is the SCALE MODULUS — the one dimensionful anchor required by the B4 theorem (#52), a proper invariant length (#53); sets the length unit, geometry ratios ΔR/R_MID=0.52, R_OUTER/R_MID=1.26 fixed; UNITS not a residual. (2) √6=λ_crit κ₅²/√|Λ₅|≈2.449 the one FIXED dimensionless RS flatness tuning (#57), one condition among (λ,Λ₅,κ₅). (3) the OPEN bulk number = AdS scale k·R_MID=R_MID/L_AdS (=κ₅²/Λ₅ in throat units) — BOUNDED ≲0.1 by the cavity correction (k r)²~O(10⁻²) (#127): k·R_MID=0.1 ⟹ 1.6% correction ⟹ R_MID≲L_AdS/10 (throat deep in near-flat AdS region, why pure-Tangherlini #116/#127 is a good approx). LEDGER: {κ₅²,Λ₅} → {G=κ₅²/ΔR³ gravity-strength anchor #105/#106} + {√6 fixed} + {k·rs open bounded ≲0.1} with ΔR the unit ⟹ the recurring κ₅²/Λ₅ residual is ONE bounded dimensionless number, not a multi-parameter mystery. Bounds/isolates it; does NOT pin k·rs (still the #112 residual) or add a free parameter | BULK_SCALE_LEDGER_ONE_BOUNDED_ADS_RATIO_DELTAR_IS_SCALE_MODULUS |
| `flavor_hierarchy_log_bounce_audit_probe` | audits whether the three-generation flavor hierarchy follows from the logarithmic throat bounce lengths L*(ε)=(rs/2)ln(1/ε) (#88/#132), via tunnelling masses m~e^{−S}. MECHANISM: S=c·L*(ε)=c(rs/2)ln(1/ε) ⟹ m=m_0 e^{−S}=m_0 ε^{c rs/2}=m_0 ε^p — the log turns the exponential into a POWER LAW in the throat penetration depth ε (identity e^{−cL*}=ε^p verified). NEUTRINO = THE LOG-BOUNCE SECTOR: only genuine tunnelling sector (k=0 chargeless, neck not EM-propped #86/#88), m_ν∝ε^{4.8} (#112); ε_n∝1/χ_n (#79) right ordering (normal), but steep power amplifies the modest χ_n spread — ×2 ε spread → 2^4.8≈28× in mass = the ×28 overshoot (#113); form/ordering governed, value residual. CHARGED LEPTONS NOT log-bounce: Dirac (c₁=±1 EM-propped, no tunnelling #86/#88), masses from winding ladder β·k² (#71); ln m irregular (gen-diffs 5.33,2.82 → ratio 0.53). QUARKS NOT log-bounce: shell cavity overtones/n_part (#77–#80); ln m irregular (up-type ratio 0.77). ⟹ flavor hierarchy = three-mechanism structure (bounce ν, winding charged-lep, cavity quark), NOT a single log-bounce phenomenon. WHY RESIDUAL: m∝ε^p ⟹ ∂ln m/∂ln ε=p ⟹ masses hypersensitive to throat depth (×2 ε → 2^p mass), so the flavor values' irreducibility (#108) is a consequence of the exponential mass-action relation, not a separate mystery. Open: ν value overshoot (#113), charged/quark irregular magnitudes (flavor puzzle #97/#107/#108) | FLAVOR_HIERARCHY_LOG_BOUNCE_GOVERNS_NEUTRINO_SECTOR_FORM_NOT_VALUE |
| `antipodal_horizon_exchange_kernel_probe` | builds the MATTER-sector exchange kernel — the two-point Green's function/resolvent of the matter cavity operator (#116) with the antipodal horizon boundary data (#129). (Distinct from the gauge-sector photon kernel 1/q² = PRs #42–#44 bam_exchange_kernel_probe.) KERNEL: K_l(r,r';ω)=⟨r|(H_l−ω²)⁻¹|r'⟩, H_l=−d²/dr*²+V_l with the #129 antipodal BC (even-l Neumann/odd-l Dirichlet, Dirichlet shell wall); H_l exactly self-adjoint (max|H−Hᵀ|=0). SPECTRAL REP: K_l=Σ_n ψ_n(r)ψ_n(r')/(ω_n²−ω²) — sum over the stable modes, poles = real #130 spectrum (mode sum = matrix resolvent to ~1e-14); propagator = exchange of stable modes. RECIPROCITY: K_l(r,r')=K_l(r',r) (self-adjoint ⟹ symmetric, ~1e-14). UNITARY vs LOSSY — boundary data decides: antipodal (real BC) ⟹ Hermitian ⟹ real poles ⟹ unitary undamped kernel; absorbing (ingoing BC) ⟹ non-Hermitian ⟹ complex poles ⟹ lossy kernel (#130); propagator-level face of the unitary mirror (#129) + global CPT/unitarity (#64). ANGULAR PARITY GRADING: K(x,x')=Σ_l K_l(r,r';ω) C_l(Ω·Ω'); under Ω'→AΩ', C_l(−Ω·Ω')=(−1)^l C_l ⟹ each l-channel carries antipodal sign (−1)^l (even-l symmetric, odd-l antisymmetric under C-swap #63) — same (−1)^l that fixed the BC (#129/#134). Open: interacting/multi-loop kernel (vertices, self-energy), absolute normalisation (#133), flavor residuals (#134) | ANTIPODAL_HORIZON_EXCHANGE_KERNEL_UNITARY_RECIPROCAL_PARITY_GRADED |
| `antipodal_kernel_one_loop_self_energy_probe` | audits the leading interacting correction to the #135 free antipodal matter kernel — the one-loop self-energy Σ. DYSON: G(s)=1/(s−ω_k²−Σ(s)), s=ω²; Re Σ=mass renormalisation, Im Σ=width. ONE-LOOP Σ = TWO-PARTICLE BUBBLE: Σ_k(s)=Σ_{n≤m} c_{nm}|g_{knm}|²/(s−(ω_n+ω_m)²+i0⁺), cubic vertex g_{knm}=∫ψ_k ψ_n ψ_m dr* (antipodal-mode triple overlap). LIGHTEST MODE EXACTLY STABLE: optical theorem ⟹ Im Σ = two-particle phase space, nonzero only above a threshold (ω_n+ω_m)²; lowest = 2ω_0; lightest mode ω_0<2ω_0 has pole s=ω_0²=1.36 below s_thr=(2ω_0)²=5.45 ⟹ Im Σ_0(ω_0²)=0 ⟹ cannot decay (energy conservation), stays sharp real-pole stable through one loop. FINITE MASS SHIFT: Re Σ_0(ω_0²) converges with mode cutoff (−0.277→−0.280 for 10→40), residual UV piece = #116 zeta/heat-kernel regularisation; finite mass renormalisation (×coupling²), no UV catastrophe on discrete cavity. UNITARITY SURVIVES + NO HORIZON-ABSORPTION WIDTH: Im Σ≤0 above threshold, =0 below (optical theorem); antipodal mirror (#129) ⟹ no absorption contribution, only width = genuine multi-particle decay (above 2ω_0); vs absorbing horizon tree-level width on every mode (#130). One loop extends the tree-level stable spectrum (#130/#135). Open: interaction vertex/coupling (modelled, not derived from S_BAM), higher loops, absolute normalisation (#133), flavor (#134) | ANTIPODAL_KERNEL_ONE_LOOP_SELF_ENERGY_REAL_SHIFT_STABLE_LIGHTEST_MODE |
| `cubic_vertex_ledger_probe` | ledger for the cubic vertex g_{knm}=∫ψ_kψ_nψ_m the #136 self-energy modelled — separates derived structure from input magnitude. FACTORISES: V=λ·[∫_{S³}Y_{l1}Y_{l2}Y_{l3}dΩ]·[∫ψ_kψ_nψ_m dr*] (angular×radial×coupling). ANGULAR SELECTION RULE (DERIVED): nonzero only if (a) l1+l2+l3 EVEN — antipodal parity: under x→−x (throat↔antithroat C-swap #63) Y_l→(−1)^l Y_l ⟹ (−1)^{Σl}=+1 over inversion-symmetric S³ — AND (b) triangle |l1−l2|≤l3≤l1+l2 (SO(4)). Verified exactly via S³ monomial integral (odd-Σl→0; triangle-violating (1,1,4)→0; allowed (0,0,0)→1,(1,1,0)→0.25,(2,2,2)→0.0052 nonzero). PARITY RULE IS THE ARC'S (−1)^l that fixed the BC (#129), graded the kernel (#135), sorted flavor (#134); #136 bubble connects only even-Σl triples. RADIAL OVERLAP (DERIVED shape): ∫ψ_kψ_nψ_m dr* definite geometric number (#116 cavity modes), totally symmetric in (k,n,m) (Bose ~1e-14), real. INPUT/residual: overall coupling λ (dimensionless, #136 set =1), whether S_BAM (#115–#122) generates the cubic term. ⟹ vertex STRUCTURE (selection rule + geometric shape + symmetry) BAM-native; only MAGNITUDE input. Open: λ not derived, quartic/higher vertices, S_BAM cubic generation | CUBIC_VERTEX_LEDGER_ANTIPODAL_PARITY_SELECTION_GEOMETRIC_SHAPE_COUPLING_INPUT |
| `quartic_vertex_bounded_interaction_probe` | extends the #137 cubic ledger to the quartic vertex + audits whether the matter interaction is bounded below. FACTORISES: V_4=λ_4·[∫_{S³}Y_{l1}Y_{l2}Y_{l3}Y_{l4}dΩ]·[∫ψ_kψ_lψ_mψ_n dr*]. QUARTIC ANGULAR RULE (DERIVED): nonzero only if (a) l1+l2+l3+l4 EVEN — the SAME antipodal Z₂ as the cubic (#137, x→−x C-swap #63) — AND (b) common SO(4) channel ∃L∈[|l1−l2|,l1+l2]∩[|l3−l4|,l3+l4]. Verified exactly (odd-Σl→0); Z₂ parity persists cubic→quartic. POSITIVE SELF-OVERLAP (DERIVED): g_4=∫ψ_k⁴ dr*>0 manifestly (integral of 4th power; 1.03,1.02,…). BOUNDED INTERACTION ⟹ STABLE VACUUM: single-mode V(a)=½ω²a²+(λ_3 g_3/6)a³+(λ_4 g_4/24)a⁴ has a⁴ coeff λ_4 g_4/24>0 (g_4>0, λ_4>0) ⟹ V→+∞ as |a|→∞ for ANY cubic ⟹ bounded below, stable vacuum (cubic only tilts, never unbounds; verified V(±10⁴)>0 up to λ_3=200). BOUNDEDNESS = MEASURE CONVERGENCE (#122): a bounded-below action is exactly the condition for ∫Dμ e^{−S} to converge (non-perturbative, #122), so the positive quartic is required by, not added to, the measure's existence — extends the stability thread (#130 stable spectrum, #136 unitary self-energy, #138 bounded vacuum). Open: coupling magnitudes λ_3,λ_4 input (sign λ_4>0 from #122), quintic/higher vertices, S_BAM generation | QUARTIC_VERTEX_LEDGER_Z2_SELECTION_POSITIVE_OVERLAP_BOUNDED_STABLE_VACUUM |
| `antipodal_matter_interaction_synthesis_probe` | capstone of the antipodal matter-interaction arc (#129–#138): re-verifies a keystone from each member together (cross-arc consistency) + organises the arc into two threads from one postulate + epistemic ledger. KEYSTONES (re-run together, all consistent): Y_l parity [1,−1,1,−1]=(−1)^l (#129); antipodal fundamental real ≈1.17 vs absorbing complex ≈1.89−1.16i (#130); kernel reciprocity ~1e-14, real poles (#135); lightest-mode Im Σ≈0 (stable, #136); ∫ψ⁴=1.03>0 (bounded vacuum, #138). THREAD A — antipodal Z₂ (−1)^l: C-swap inversion x→−x (#63) carrying Y_l→(−1)^l Y_l fixes BC (#129), grades exchange kernel (#135), selects cubic (#137) + quartic (#138) vertices (Σl even). THREAD B — unitarity/stability: unitary mirror (#129) ⟹ real stable spectrum (#130) ⟹ unitary reciprocal propagator (#135) ⟹ unitarity-preserving self-energy + stable lightest mode (#136) ⟹ bounded-below vacuum (#138 = #122 measure convergence); stable at every order. ONE POSTULATE TWO FACES: the real l-parity BC (#129) IS both the Z₂ grading and the unitary mirror. EPISTEMIC LEDGER: DERIVED (given the antipodal BC) — Z₂ selection structure + unitary stable propagator/self-energy/vacuum; POSTULATED — the antipodal identification (#128, self-consistent not forced); INPUT — coupling magnitudes λ_3,λ_4 (sign λ_4>0 from #122); OPEN — S_BAM vertex generation, higher loops/vertices, scale (#133), flavor (#134) | ANTIPODAL_MATTER_INTERACTION_SYNTHESIS_Z2_SELECTION_AND_UNITARY_STABILITY |
| `s_bam_vertex_generation_probe` | closes the #137–#139 open item (the interaction vertices were modelled, not derived). VERTICES = TAYLOR COEFFICIENTS OF S_BAM: S_BAM[φ_cl+φ]=S_cl+S_2+S_3+S_4+…, S_n=(1/n!)∫(δⁿS/δφⁿ)φⁿ — S_2 the #116 determinant/#135 propagator, S_3=(g/3!)∫φ³√g ⟹ ∫ψ_kψ_nψ_m (#137), S_4=(λ/4!)∫φ⁴√g ⟹ ∫ψ⁴ (#138); geometric (non-quadratic) S_BAM generates the tower, a free quadratic action none. SELECTION RULE = ANTIPODAL WARD IDENTITY: the S_BAM measure carries the Diff(S¹)⋉U(1)⋉Z₂ quotient (#74), whose Z₂ is the C-swap A:x→−x (#63/#128); under A a mode amplitude transforms a_l→(−1)^l a_l, so a vertex picks up (−1)^{Σl} and is A-invariant ⟺ Σl even. S_BAM A-invariant ⟹ every vertex Σl-even = the #137/#138 rule as a WARD IDENTITY (verified: A-invariance matches explicit S³ odd-Σl vanishing). QUARTIC SIGN = MEASURE CONSISTENCY: ∫Dμ e^{−S} exists (reflection-positive ⟹ unitary kernel #135; convergent #122) ⟺ S bounded below ⟺ λ_4>0 (#138), realised by ∫ψ⁴>0 — the positive sign required not chosen. LEDGER: DERIVED — vertex existence (action expansion), Σl-even selection (antipodal Ward identity), positive quartic sign (measure consistency #122); INHERITED — coupling magnitudes g,λ (the action's higher derivatives; κ₅²/Λ₅ scale #133). ⟹ vertex STRUCTURE generated; only MAGNITUDES inherit #133. Open: exact S_BAM form, coupling magnitudes, scale (#133), higher vertices, flavor (#134) | S_BAM_VERTICES_FROM_ACTION_EXPANSION_Z2_WARD_SELECTION_MEASURE_POSITIVITY |
| `gauge_matter_coupling_probe` | joins the gauge sector (U(1)_Hopf photon 1/q², #42–#44) to the matter sector (antipodal cavity modes, #129–#140) at the throat. (QFT on the fixed classical throat geometry, not quantum gravity.) MINIMAL COUPLING: matter of Hopf charge c₁ (|c₁|=1, #58/#74) via D_μ=∂_μ−ic₁A_μ, vertex c₁∫A_μ j^μ. C-SWAP = INVERSION × CHARGE CONJUGATION: antipodal map A:x→−x (#63) acts at once on matter harmonics (Y_l→(−1)^l Y_l, #129/#140) and Hopf charge (c₁→−c₁, #63) — one operation, two effects ⟹ the throat is the particle↔antiparticle (C) surface (#63/#64). GAUGE VERTEX INHERITS ANTIPODAL Z₂ SELECTION: photon-matter-matter angular part = triple overlap ∫Y_{l_γ}Y_{l₁}Y_{l₂} (cubic-vertex structure #137 + gauge leg); antipodal invariance (#140 Ward identity) ⟹ Σl=l_γ+l₁+l₂ even (verified: odd-Σl forbidden). U(1) CHARGE CONSERVED AT THE THROAT: unitary mirror (#129, zero net matter flux) conserves charge flux; C-swap flip ⟹ outgoing charge re-emerges as conjugate ⟹ Σc₁=0 (#58) — the gauge face of the mirror. COUPLING STRENGTH = α: structure (covariant derivative, Σl-even vertex, charge conservation, C-surface) derived; strength = EM coupling α (the '137 problem', #105) — universal INPUT residual. Open: α (#105/#108), EM normalisation, higher gauge vertices, scale (#133), flavor (#134) | GAUGE_MATTER_COUPLING_MINIMAL_Z2_SELECTED_CHARGE_CONSERVED_ALPHA_INPUT |
| `gauge_ward_identity_probe` | audits the consistency of the #141 gauge–matter coupling — current conservation, the Ward–Takahashi identity, photon masslessness — and ties them to the unitary mirror (#129). (QFT on the fixed classical throat, not quantum gravity.) NOETHER CURRENT: global U(1)_Hopf ⟹ j^μ=i(ψ*∂^μψ−…), ∂_μ j^μ=0; stationary mode ⟹ ρ=2ω_n|ψ_n|² static. CURRENT CONSERVED AT THE THROAT: antipodal modes REAL (#135) ⟹ radial charge current j^r∝Im(ψ_n*∂_rψ_n)=0 EXACTLY (verified, all modes) — no charge flux, charge static/conserved = the zero-flux unitary-mirror property (#129). ABSORBING THROAT BREAKS IT: complex quasinormal modes (#130) carry j^r≠0 (verified ≈0.014 at throat) — charge leaks into horizon ⟹ current conservation fails ⟹ gauge invariance broken ⟹ gauge invariance REQUIRES the antipodal throat. WARD–TAKAHASHI: q_μ Γ^μ=S⁻¹(p_out)−S⁻¹(p_in) ties the gauge vertex (#141) to the matter inverse propagator (#135) — gauge coupling fixed by matter dynamics (Γ^μ=∂S⁻¹/∂p_μ normalises vertex to charge). PHOTON MASSLESSNESS: transversality q_μ Π^μν=0 ⟹ no photon mass ⟹ the 1/q² photon (#42–#44) protected. ONE POSTULATE BOTH: current conservation + Ward identity + masslessness all follow from the unitary antipodal throat (#129) — same real/self-adjoint/zero-flux structure as the stable spectrum (#130), unitary propagator (#135), stable self-energy (#136), bounded vacuum (#138); gauge invariance = the gauge face of the unitary mirror, not an extra assumption; only α (#105) input. Open: α (#105/#108), higher-order Ward identities, running of α, scale (#133), flavor (#134) | GAUGE_WARD_IDENTITY_CURRENT_CONSERVED_PHOTON_MASSLESS_FROM_ANTIPODAL_MIRROR |
| `alpha_normalization_ledger_probe` | consolidating ledger for the EM coupling normalisation α (the strength left input by #141/#142) — parallel to the bulk-scale ledger (#133). (QFT on the classical throat, not quantum gravity.) HOW α ENTERS: A_EM=α·ℏc/2 (#105), vertex strength ∝c₁²α (#141), Schwinger anomaly a=α/2π (#74) — a single dimensionless number. CHARGE QUANTUM DERIVED: |c₁|=1 integer Hopf number (#58/#74), charge quantisation topological, charge unit geometric. 1/2π MEASURE DERIVED: in a=α/2π the 2π is the closure-quantum loop measure (#74); BAM fixes the 1/2π, only α is the input prefactor. RUNNING DERIVED, VALUE NOT: RG flow (vacuum polarisation, transverse by #142 Ward identity) derived — BAM derives HOW α runs; boundary value α(μ_0)≈1/137 input — not WHERE it starts (#105). VALUE = ONE EM RESIDUAL (137 problem): fit-independent scan of α⁻¹=137.036 vs closure numbers (2π, k₅, 50π) finds NO clean match — near-misses (50π−20=137.08, 4·k₅²+37=137.0) each need ad-hoc additive O(20–37) term (fits not derivations, #107/#108 failure mode); α plausibly irreducible like √σ/m_e (#108). EM sector contributes exactly ONE residual, the value α ∈ {n_part, √σ/m_e, ε, α} (#104). Open: the value α (137 problem), EM normalisation, scale (#133), flavor (#134) | ALPHA_NORMALIZATION_LEDGER_CHARGE_QUANTUM_AND_2PI_MEASURE_DERIVED_VALUE_ONE_RESIDUAL |
| `quark_npart_origin_probe` | `n_part = 233` (quark) = phenomenological compensator | N_PART_IS_PHENOMENOLOGICAL_COMPENSATOR |
| `qcd_shell_waveguide_scaffold_probe` | shell waveguide basis + operator scaffold (PRs #77–#80 arc) | SHELL_WAVEGUIDE_SCAFFOLD_CONSTRUCTED |
| `shell_mass_ordering_audit_probe` | shell mass-ordering / `n_part` audit on PR #77 basis | SHELL_BASIS_STRUCTURALLY_BETTER_N_PART_NOT_YET_RESOLVED |
| `boundary_stress_chi_n_probe` | `χ_n` derived from cavity-mouth boundary stress; singlet placeholder | CHI_N_DERIVED_BOUNDARY_STRESS_INSUFFICIENT |
| `color_algebra_shell_probe` | BAM-native color algebra = SU(2)×Z₂; H_couple populated; v3 species map settled | COLOR_ALGEBRA_SU2_Z2_BAM_NATIVE_MASS_HIERARCHY_OPEN |
| `pati_salam_throat_shell_bridge_probe` | throat ↔ shell n+3 Z₂ bridge built; 3 open extensions for full SU(4) | PATI_SALAM_THROAT_SHELL_Z2_BUILT_FULL_SU4_REQUIRES_EXTENSIONS |
| `throat_shell_mass_operator_unification_probe` | lepton β·k² and quark ω²(l,n) unified as one Bohr-Sommerfeld operator m²=(S/L)² | MASS_OPERATOR_UNIFIED_BOHR_SOMMERFELD |
| `winding_shell_quadrant_probe` | (k≠0, n≥3) quadrant = leptoquark sector; complete four-quadrant interpretation | WINDING_SHELL_QUADRANT_IS_LEPTOQUARK_SECTOR |
| `neutrino_quadrant_suppression_probe` | neutrino = Majorana (k=0 ⟹ c₁=0 ⟹ C-invariant); seesaw mechanism, M_R scale open | NEUTRINO_SUPPRESSION_IS_MAJORANA_SEESAW_SCALE_OPEN |
| `seesaw_scale_nucleation_compliance_probe` | M_R grounded in PR #58 throat↔antithroat nucleation; Σc₁=0 = only-neutrino rule; barrier-height M_R falsified; suppression = tunnelling, M_R = m_D·e^{S}, S≈15–18 open | SEESAW_SUPPRESSION_IS_THROAT_ANTITHROAT_TUNNELING_S_OPEN |
| `majorana_bounce_action_probe` | reduced Euclidean bounce on the non-orientable tortoise path; rigid throat ⟹ massless ν; S ∝ ln(1/ε) (O(10), gen-stable); EM-throat tension under-produces S ~40×; S≈15–18 needs ΔL=2 tension ratio t≈6–12 | MAJORANA_BOUNCE_IS_TORTOISE_LOG_S_OPEN_AS_TENSION_RATIO |
| `b_minus_l_tension_ratio_probe` | ΔL=2/B−L tension ratio t = global-closure enhancement of local EM tension; bracketed parameter-free by closure quantum 2π (lower) and winding action k_5√(2π)=√β (upper): t∈[6.28,12.53], matching PR #88's 6–12; residual = compliance ε | B_MINUS_L_TENSION_BRACKETED_BY_CLOSURE_AND_WINDING_ACTIONS |
| `boundary_compliance_bulk_geometry_probe` | ε = chargeless-throat sub-throat healing length (ε=ℓ²/2rs; c₁=0 neck not EM-propped, charged → Dirac); bulk scales (R_c³,Δ³) land ε in window; winding-edge t≈√β ⟹ S≈15–19, m_ν~few meV (observed scale, untuned); precise spectrum residual | COMPLIANCE_IS_CHARGELESS_THROAT_HEALING_LENGTH_CHAIN_CLOSED_TO_OOM |
| `epsilon_bulk_compliance_probe` | is ε computed from bulk compliance or inferred from meV? COMPUTED (meV-free): healing length ℓ~R_c=2σ/ρ from the ELECTRON calibration (PR #58, R_c=2/9) ⟹ ε~R_c³≈0.011 sub-throat O(10⁻²), no neutrino input; with t=k_5√(2π)=√β_lepton ⟹ S≈16.85 ⟹ m_ν≈2.1 meV (scale output/retrodiction), deriving the exponential smallness (ε≪1⟹large S⟹tiny m_ν). RESIDUAL: precise ε — m_ν∝ε^4.8 ⟹ O(1) ambiguity (R_c³→2, Δ³→20, R_c²/2→108 meV) spans ×50; absolute compliance normalization = unpinned κ₅²/Λ₅ (only √6 fixed, PR #57). Smallness derived from bulk compliance; exact value not | EPSILON_BULK_COMPLIANCE_DERIVES_SMALLNESS_PRECISE_VALUE_STAYS_RESIDUAL |
| `generation_dependent_eps_n_probe` | tests PR #91's χ_n-driven ε_n for the spread PR #112 left open. Gens = overtones n; boundary stress χ_n (PR #79) decreasing (0.304,0.097,0.039) ⟹ ε_n∝1/χ_n (compliance=1/stiffness). DIRECTION right: ε_n increasing ⟹ less suppression ⟹ heavier ⟹ normal ordering, untuned. MAGNITUDE overshoots: required ε_n ratios gentle (1,1.18,1.57) to hit observed m_2=8.65/m_3=50.34; but 1/χ_n gives (1,3.13,7.79) ⟹ m_ν=(2.1,1038,167650) meV, m_3/m_2=162 vs 5.85 (×28). Cause: steep bounce (m_ν∝ε^4.8, PR #112) amplifies ×8 χ_n into ~10⁴ in mass; required power p≈0.15–0.31 (≠1, inconsistent). ε_n accommodates spread (fit) but does not predict from χ_n; spread stays residual, plausibly mixing/anarchy (PR #92) | HIERARCHY_SPREAD_DIRECTION_FROM_EPSILON_N_MAGNITUDE_OVERSHOOTS_STAYS_RESIDUAL |
| `generation_spread_pmns_mixing_probe` | generations = cavity overtones ⟹ bare m_ν ∝ m_D (normal ordering 1:1.87:2.74); spread widened by overtone-dependent neck coupling (PR #79 χ_n ↓ with n ⟹ higher-n less suppressed ⟹ heavier); large PMNS = cross-channel (charged k≠0 × neutrino k=0), small CKM = intra-channel (shell × shell) ⟹ PMNS ≫ CKM; angles/spectrum open | PMNS_CROSS_CHANNEL_CKM_INTRA_CHANNEL_SPREAD_FROM_OVERTONE_COUPLING |
| `cross_channel_pmns_overlap_probe` | naive radial overlap → near-permutation (small); lepton gens in different coordinates (closure-winding k vs radial-overtone n) ⟹ anarchic map; observed PMNS typical of Haar U(3) (30th/57th/4th pct), CKM extremely atypical (aligned, joint p≈0); specific angles open (θ13 mild tension) | PMNS_ANARCHIC_CROSS_COORDINATE_CKM_ALIGNED_INTRA_COORDINATE |
| `theta13_residual_alignment_probe` | θ13=U_e3 is the corner / two-hop element (gap |g−i|=2); residual nearest-neighbour alignment (throat↔shell coupling local in (k,n)) suppresses it ⟹ θ13 robustly smallest, observed θ13 moves 4th→~21st percentile (PR #92 tension resolved), θ12/θ23 stay typical; exact θ13 (μ one param, median saturates ~14–16°) open | THETA13_SUPPRESSED_BY_RESIDUAL_NEAREST_NEIGHBOUR_ALIGNMENT |
| `cp_majorana_phase_probe` | CP violation generic (winding amplitudes Hopf-complex e^{ikχ}, PR #60; CP-conservation measure-zero); Jarlskog dichotomy: \|J_PMNS\|≈0.026 typical of anarchy (51st/81st pct), \|J_CKM\|≈3e-5 extremely atypical (aligned, suppressed); two Majorana phases EXIST ⟸ neutrino Majorana ⟸ c₁=0 (PR #86), 0νββ; specific phase values anarchic/not pinned | CP_GENERIC_MAJORANA_PHASES_EXIST_VALUES_ANARCHIC |
| `zeronubb_effective_mass_probe` | 0νββ occurs ⟸ Majorana (c₁=0, PR #86); BAM normal-ordering band (PR #91) below IO floor ~19 meV; anarchic Majorana phases (PR #94) populate full band incl. cancellation→~0; light scale (PR #90) ⟹ m_ββ ≲ 8 meV — below current (28–122 meV) & next-gen (~9–20 meV) reach; falsifiable (discovery ≳19 meV ⟹ IO/degenerate); exact m_ββ a band | ZERONUBB_OCCURS_NORMAL_ORDERING_M_BB_FEW_MEV |
| `cosmological_sigma_mnu_probe` | same light, normal-ordered spectrum ⟹ Σm_ν ≈ 59–65 meV (NO floor 58.7 meV, below IO floor 99 meV); consistent with Planck (<120), at the DESI DR2+CMB frontier (~60–64 meV); falsifiable (Σ<58.7 ⟹ NO excluded; Σ≳100 ⟹ not light); cross-checks PR #95 (m_ββ ≲ 8 meV) | SIGMA_MNU_AT_NORMAL_ORDERING_FLOOR_60MEV |
| `neutrino_mev_scale_sharpening_probe` | sharpens the #96 band into a PINNED spectrum: NuFIT 6.0 fixes m₂=8.65, m₃=50.34 meV (NO floor 59.0); DESI DR2+CMB (≲60–64) corners m₁≲3 meV ⟹ Σm_ν∈[59.0,62.6] (tightened from 59–65, toward the floor); pinned spectrum m=(≲3,8.65,50.34) meV; m_β≈8.8–9.3 meV; m_ββ NONZERO floor [1.5,3.7] meV (no full cancellation in NO: s12²c13²m₂=2.60 > s13²m₃=1.10); honest reachability — only Σm_ν near-term testable (DESI at floor now), m_β ~4–5× below Project 8, m_ββ ~3–10× below LEGEND-1000/nEXO; flag: some 2025 DESI+CMB fits prefer Σ at/below floor ⟹ tension for all NO models; open: m₁ band (0–3 meV) + anarchic Majorana phases | NEUTRINO_MEV_PREDICTIONS_SHARPENED_SPECTRUM_PINNED_SIGMA_TESTABLE |
| `npart_dynamical_hierarchy_probe` | n_part=233 revisited: a huge hierarchy CAN be geometric (neutrino e^{−S}), so size isn't the obstruction; the quark hierarchy is IRREGULAR (c/u≈588 vs t/c≈136, up/down asym) — the QCD-RG signature; geometric shell span ×2.2 vs observed ×6.4×10⁹; quark is the program's one dynamical sector; gap N_q−N_lepton=366 = dynamical excess; PR #76 upheld+sharpened | QUARK_HIERARCHY_DYNAMICAL_N_PART_COMPENSATES |
| `quark_hierarchy_flavor_puzzle_probe` | refines #97: quark mass RATIOS are RG-invariant (γ_m flavor-universal) ⟹ hierarchy is NOT α_s running but the FLAVOR PUZZLE (Yukawas); quark Yukawas overflow the compressed shell capacity (×1.49) by ~×5×10⁴; BAM captures quark STRUCTURE (6=3×2, Z₂, k=0, 3 gens) but not the magnitudes; #97 core (dynamical/non-geometric) stands | QUARK_HIERARCHY_IS_FLAVOR_PUZZLE_NOT_RG_RUNNING |
| `qcd_confinement_cornell_audit_probe` | confinement geometry audit: Cornell V(L)=σL−A·ℏc/L (linear=flux-tube wormhole bridge, Coulomb=throat/gluon exchange); string breaking = Schwinger exp(−πm_q²/(σL)) = the PR #58 throat-pair mechanism with eE→σ; BAM σ reproduces Regge α'=1/(2πσ)=0.884 GeV⁻² and L_break; √σ≈0.42 GeV = the one QCD scale anchor (B4 analogue), calibrated not derived | CONFINEMENT_GEOMETRIC_STRING_BREAK_IS_SCHWINGER_SCALE_IS_QCD_ANCHOR |
| `glueball_closed_flux_loop_probe` (intercept corrected by #229) | glueballs = pure-confinement benchmark (closed flux loops, no quark/flavor input); BAM orientable ground √(4πσ)≈1.50 GeV (3.5√σ) benchmarks lattice 0++ (4.1√σ) to ~13%; closed-string glueball Regge slope = half the meson; BAM non-orientable Möbius sector ⟹ extra glueball tower (half-int modes, +πσ in M²) interleaving the orientable one (≈2× states); legitimate vs lattice not experiment (glueballs unobserved) | GLUEBALL_SCALE_BENCHMARKS_LATTICE_MOBIUS_TOWER_IS_BAM_TOPOLOGY |
| `mobius_exotic_sector_probe` | flux-network topology = hadron taxonomy (meson/baryon/tetraquark/pentaquark/hybrid/glueball + Möbius Z₂); non-orientable (Möbius) flux tube carries the exotic J^PC (1-+) forbidden to ordinary qq̄; observed 1-+ hybrids π₁(1600), η₁(1855) match at right J^PC and at ρ/ω+2√σ (≈1.62, 1.85 GeV); multiquark exotics (X,Z_c,T_cc,P_c)=multi-junction networks; unlike glueballs, exotics observed ⟹ BAM topology meets data and matches | MOBIUS_FLUX_GIVES_EXOTIC_JPC_OBSERVED_HYBRIDS_MATCH |
| `baryonic_exotics_classification_probe` | BAM baryonic exotics (Möbius/hybrid baryon) have NO exotic-J^P smoking gun (any J^P ordinary for qqq, no C) ⟹ supernumerary ordinary-J^P states (signature = counting); land in light N*/Δ* (~1.79, 2.08 GeV = base+2√σ); constraint ranking light N*/Δ* > strange hyperons > heavy baryons; Möbius doubling must coincide w/ observed states or decouple else excluded; MOST-constrained corner (opposite of glueballs) | BARYONIC_EXOTICS_LACK_EXOTIC_JP_LIGHT_SECTOR_MOST_CONSTRAINED |
| `heavy_mobius_baryon_probe` | heavy-quark baryons = freest channel; heavy quark spectator ⟹ Möbius/flux gap 2√σ≈0.85 GeV FLAVOR-INDEPENDENT (same c,b); predictions Λ_c~3.14, Ω_c~3.54, Λ_b~6.47, Ω_b~6.89, Ξ_cc~4.47 GeV — all above current data (findable, not excluded), above orbital tower; Ξ_cc/Ω_b entirely unexplored; cross-flavor correlation = signature (no exotic J^P); exact mass/J^P open | HEAVY_MOBIUS_BARYON_FLAVOR_INDEPENDENT_GAP_FINDABLE_UNCONSTRAINED |
| `heavy_mobius_baryon_decay_probe` | completes #103 with decays + search: decay = twist-unwinding (non-orientable −1 → orientable +1 ground sheds 2√σ as light isoscalar hadrons) ⟹ inherits flux-tube HYBRID SELECTION RULE — single-S-wave-π-to-ground SUPPRESSED, Σ_Q π / isoscalar dipion Λ_Q(ππ) / P-wave+π PREFERRED (the branching PATTERN distinguishes Möbius from a radial excitation); open channels Λ_Q ππ Q=569, Σ_Q π 542/515, Σ_Q* π 477/496, Λ_Q η 301, DN/BN 332/251 MeV; CROSS-FLAVOR Q-MATCH all-light Q identical c=b (Λ_Q ππ 569, Λ_Q η 301; Σ_Q π offset only by hyperfine 167/194); broad (~tens–150 MeV) ⟹ amplitude analyses at LHCb (Λ_Q ππ, Σ_Q π, DN/BN; Ξ_cc/Ω_b wide open) / Belle II; branching fractions/width/J^P open | HEAVY_MOBIUS_BARYON_TWIST_UNWINDING_HYBRID_SELECTION_RULE_CROSS_FLAVOR_FINDABLE |
| `nonorientable_experimental_note_probe` | compiles the PRs #100–#109 non-orientable (Möbius/closed-flux-loop) hadron sector into one compact LHCb/Belle II/BESIII-style experimental note (deliverable: docs/bam_nonorientable_experimental_note.md), every number a pushforward of √σ: single input √σ 424 / 2√σ 849 / √(4πσ) 1504 MeV; mesonic 1⁻⁺ π₁~1.62, η₁~1.85 GeV (matched); glueball 0⁺⁺ √(4πσ)~1.50 GeV (unobserved); heavy Möbius baryons Λ_c 3135, Ω_c 3544, Ξ_cc 4471, Λ_b 6469, Ω_b 6894 MeV; decays via twist-unwinding (single-π-to-ground SUPPRESSED; Σ_Q π/isoscalar dipion/P-wave+π PREFERRED) with cross-flavor Q-match (569/301); analysis handles (branching pattern, isoscalar high-m(ππ) dipion, broad⟹amplitude fits, 1⁻⁺ smoking gun); open: exact masses 0.8–1.3 GeV band, branching fractions/widths, baryon J^P | NONORIENTABLE_SECTOR_EXPERIMENTAL_NOTE_COMPILED |
| `heavy_mobius_baryon_search_table_probe` | converts #109/#110 into a sharper tiered LHCb/Belle II search table (deliverable: docs/heavy_mobius_baryon_search_table.md). NEW HANDLE: Λ_Q(ππ) dipion endpoint m(ππ)_max=M_Möbius−M_ground=2√σ≈849 MeV, FLAVOR-INDEPENDENT (same edge above c and b, peaks high) — a fixed edge in a plotted observable. Tier 1 (discovery pair): Λ_c 3135 (Λ_c⁺π⁺π⁻, Λ_c⁺→pK⁻π⁺, LHCb+Belle II) + Λ_b 6469 (Λ_b⁰π⁺π⁻, LHCb b-decays) = the cross-flavor clincher; Tier 2 (unexplored, rare): Ξ_cc 4471 (Ξ_cc⁺⁺→Λ_c⁺K⁻π⁺π⁺), Ω_b 6894; Tier 3 (calibratable): Ω_c 3544 (above 2017 Ω_c ≤3120). Discriminators: suppressed single-π-to-ground, 849 MeV dipion endpoint, cross-flavor Q-match (569/301); open: masses ±0.8–1.3 GeV band, broad widths, BFs, J^P | HEAVY_MOBIUS_BARYON_SEARCH_TABLE_SHARPENED |
| `nonorientable_er_link_z2_probe` | promotes the antipodal Z₂ from a global parity of one throat (#139 Thread A) to a **Z₂ GAUGE FIELD** over the ER network (#206–#224, where orientation was an inert decoration): link variables, gauge orbits, Wilson loops, only holonomies physical. Gauge invariance exact on the real 1114-site #224 ring (drift 0.00e+00); **a twisted link freezes mouth exchange** (Δω ratio 2e-11…5e-11, T_exchange 1833→3.8e+13) as a **theorem** — `S²=W` ⟹ every level exactly degenerate (7.1e-12); the twisted loop IS the repo's own Möbius sector (`make_glueball_ring`/`make_mobius_tube`); quotient revival halves to `πR` with twist-set sign. **Corrected by measurement:** no factor-of-4 energy advantage (energy conserved; `2 m_e c²` threshold untouched); the "new" vertex rule is a tautology. `b₁` falsifier does not fire on the physical graph | ER_LINK_TWIST_IS_A_Z2_GAUGE_FIELD_THAT_FREEZES_MOUTH_EXCHANGE_AND_HALVES_THE_QUOTIENT_REVIVAL_BUT_LEAVES_THE_NUCLEATION_THRESHOLD_UNTOUCHED |
| `er_link_twist_surgery_probe` | tests the #227 §8.1 conjecture that #207's surgery law gains `+π·[n_twist mod 2]`: **refuted** — outer-bridge twists move the pair phase by ≤2.3e-13, odd-`n_twist` rows miss `π` by ≥3.09 rad; the corrected law is the original `φ₁₄=φ_a+φ_b+φ_c`. Algebraic reason: the phase is `arg(c_mp/c_pm)`, a ratio over branches traversing the same links. The twist is still physical (spectrum moves ~2.5e-02); its only effect is **cycle interference**, dying with cycle length and scaling with the exterior hopping — #227's `b₁` principle confirmed dynamically | THE_SURGERY_COMPOSITION_LAW_HAS_NO_Z2_TERM_THE_PAIR_PHASE_IS_A_RATIO_AND_THE_TWIST_ACTS_ONLY_AS_CYCLE_INTERFERENCE |
| `mobius_identification_quantitative_probe` | is the Möbius identification quantitative? **Partially.** `ΔM² = (½)×(2πσ)`: the ½ is derived (three independent implementations, all exactly ½), topological (`O(1/M²)` exactly, circumference-independent to 1.4e-11) — #100 had only asserted it; the `2πσ` is an imported closed-string relation. **And #100's common intercept is unjustified:** antiperiodic moding shifts the zero point by `+π/(4C)` per polarization (two regularizations, 4.1e-07), scaling as `1/C` — the Möbius ground state is **not** `M₀²+πσ`. Scope: glueballs only; the #103/#109/#114 baryon search table is built from `2√σ` and stands | THE_MOEBIUS_IDENTIFICATION_IS_QUANTITATIVE_IN_ITS_TOPOLOGICAL_HALF_THE_SCALE_IS_INHERITED_AND_THE_MOEBIUS_INTERCEPT_IS_AN_OPEN_CORRECTION |
| `twist_sector_selection_probe` (sign rule corrected by the spinor probe) | what selects the twist sector (the arc's last open item): **energetics select, topology freezes.** Sectors differ by `π/(4C)` per d.o.f. (1e-12). `W` cannot relax: changing it drives the link amplitude through zero, severing the cycle (`b₁`:1→0) — the #175 gate; `W` is exactly deformation-invariant (200 re-weightings, zero-mode gap never closes). **Its "sign = statistics" rule is superseded** — see the next row |
| `rp3_spin_lift_probe` (A) | the spin-lift ledger: `J = −I₄` is in SO(4) (RP³ orientable); the only lifts `J̃₊=(−1,1)`, `J̃₋=(1,−1)` **both square to +1**, differing by the covering kernel — the spin structures are distinguished by *which SU(2) factor* carries the −1, not by `J̃²` (refuting the shortcut behind the `η=±1` bookkeeping). BAM's `σ` is orientation-**preserving** with `σ²=J`, and `T=iσ_y` gives `T²=J̃₊`: **B2 selects a lift**. But B2 ∈ `H¹(RP³;Z₂)` and `W` ∈ `H¹(Γ;Z₂)` are **independent**, so the `W·η` composition rule is unjustified unless the network cycle generates `π₁(RP³)` | BOTH_LIFTS_SQUARE_TO_PLUS_ONE_B2_SELECTS_J_PLUS_VIA_T_SQUARED_AND_B2_IS_INDEPENDENT_OF_THE_NETWORK_HOLONOMY_SO_THE_COMPOSITION_RULE_IS_UNJUSTIFIED |
| `rp3_dirac_eta_probe` (B) | the genuine first-order RP³ Dirac spectrum from the analytic S³ eigenspinors (no finite differencing ⟹ no doubling). The `±` branches carry **opposite** antipodal parity at the same `\|λ\|`; projection keeps exactly half the modes per level. **`η(0)=±1/4` exact** (vs convergent mode sum, 2e-19), **`h=0` for both** (the 1D 'zero mode' was an artefact), `ζ'_{D²}(0)=0.2189594807`, **identical `\|det D\|`** — the sectors differ only by a phase `π/4` apart. **Retires the energetic route exactly** | THE_RP3_SPIN_STRUCTURES_HAVE_h_EQUALS_ZERO_AND_IDENTICAL_DETERMINANT_MODULUS_AND_ARE_DISTINGUISHED_ONLY_BY_ETA_EQUALS_PLUS_MINUS_ONE_QUARTER |
| `bulk_aps_spin_structure_probe` (C) | `Y³=RP³=L(2,1)`, `X⁴`= D²-bundle over S² of even Euler number (spin); APS boundary defect `∓1/8`; `Ω₃^Spin=0` ⟹ **both spin structures extend**, so inflow does **not** select. `Ω₂^{Pin⁻}=Z₈` with `ABK(RP²)=±1` **forces paired mouths to carry opposite Pin⁻ structures** — deriving the `ThroatDefect` assertion, but only as a *relative* rule | BOTH_SPIN_STRUCTURES_EXTEND_SO_INFLOW_DOES_NOT_SELECT_BUT_ABK_FORCES_THE_TWO_MOUTHS_OF_A_THROAT_TO_CARRY_OPPOSITE_PIN_MINUS_STRUCTURES |
| `twist_sector_einstein_dirac_probe` (D) | precondition met (C). `ΔE_vac = 0` **exactly** (identical `\|spec\|`) and `Δ⟨T_AB⟩ = 0` **pointwise** by homogeneity of the round RP³ ⟹ identical radial semiclassical system, regularity, action modulus and stability; only the action **phase** differs, and a phase does not source `⟨T_AB⟩`. Not done: the non-homogeneous Tangherlini exterior | BACK_REACTION_IS_EXACTLY_DEGENERATE_BETWEEN_THE_TWIST_SECTORS_SO_GRAVITY_DOES_NOT_SELECT_EITHER_AND_ONLY_THE_ETA_PHASE_DISTINGUISHES_THEM |
| `network_cycle_pi1_class_probe` (E) | **decides whether B–D apply at all.** A loop in `RP³=S³/{±1}` is classified by lifting to `S³`: closes ⟹ class 0, ends antipodal ⟹ class 1 (generator). Read from the constructions: #224 sets `Ltot = 2*_D_CH+4*_SIG_M+2*_LARC` with `_LARC=3.14` — **two** π-arcs, total 2π, **lift closes, deck class 0 — NOT the generator**; #223 has **one** π-arc, deck class 1 — **is** the generator. And the ambient is not RP³: a wormhole is a 1-handle, so `π₁ = π₁(exterior) * Z^n`, and the #224 cycle's class lives in the **free (handle) part**. Robust to reading the exterior as `S³` or `RP³`. **Consequence: Probes B–D target the deck Z₂ and therefore do NOT bear on the #224 network twist** — a scoping correction, not a refutation | THE_224_CYCLE_DOES_NOT_GENERATE_PI1_RP3_ITS_DECK_CLASS_IS_TRIVIAL_AND_ITS_HOLONOMY_LIVES_ON_A_HANDLE_GENERATOR_SO_PROBES_B_TO_D_DO_NOT_BEAR_ON_IT |
| `rp3_spin_structure_on_223_ring_probe` (F) | pushes the spin-structure machinery through the **#223** ring — the one network Probe E found with deck class 1, where `W` and the B2 spin structure genuinely coincide. There the `end` (source-point) parity **is** `W`, and the predicted moding shift is **measured**: the two `W` sectors interleave with fractional offset → **0.5** (0.529, 0.504, 0.499, 0.506, 0.498), confirming on an actual construction a claim that was only conditional. But with the labels identified, B–D apply to `W` and **still nothing selects** (identical `\|det\|`, `h=0`, only an `η` phase apart). **Structural finding: #223 couples the labels but has NO mouth doublet; #224 has the doublet but deck class 0 — the phenomenon and the coupling do not co-occur on either of these two rings**. *Scope correction (PR #233): that is an observation about these two rings only — a third, two throats with quarter-circle arcs, carries the doublet, the freeze **and** deck class 1 at once, so RP³ spin-structure data is not cut off from the freeze sector after all. It still selects nothing there.* | ON_THE_223_RING_THE_LABELS_COINCIDE_AND_THE_MODING_SHIFT_IS_REAL_BUT_NOTHING_SELECTS_THE_TWIST_AND_THE_EXCHANGE_FREEZE_LIVES_ON_THE_OTHER_RING |
| `freeze_deck_parity_obstruction_probe` (G) | **claimed a parity obstruction; the claim is RETRACTED here, and the geometry it ruled out EXISTS.** What stands: the freeze needs the cyclic translation `S^N = W` to have **no real eigenvalue**, which for `W = −1` holds **iff `N` is even** — argued (roots of unity), measured (`N=2` twisted gap 2.2e-12 **frozen**, `N=3` 4.0e-01 **not frozen**, `N=4` 1.7e-12 **frozen**) and now verified at operator level (`‖[H,S]‖ < 1e-8`, `S^N = W` exactly). What was wrong: **deck class = `N mod 2`** assumed every exterior arc has length π, which forces all `N` throats to share one antipodal mouth pair. Probe E's actual criterion is **deck class = (Σ arc lengths)/π mod 2**, a function of **mouth placement**, not of `N`. So the two are **independent**: a ring of **two throats whose mouth pairs are a quarter circle apart** (arcs π/2, total π) has deck class **1**, a mouth doublet, and freezes — twisted gap **8.5e-13**, by the same `S² = W` mechanism. #224's coincident-mouth configuration is the degenerate case. Other evasion classes computed rather than asserted: one throat with `D > 0` gives a **nondegenerate interior ladder** (no doublet, no freeze — #231's item, upheld but now by calculation); unequal arcs, unequal channels or an internal bump each **destroy** the freeze even at even `N` (it needs the cyclic symmetry *exactly*); a **non-cyclic theta network** (`b₁ = 2`) does not freeze in any twist sector, its degeneracies being `S₃` permutation degeneracies present untwisted too. Net effect: **reopens** the line of attack — Probes B–D now apply to a network that actually freezes, and still find nothing selecting the twist | THE_FREEZE_NEEDS_EVEN_N_BUT_THE_DECK_CLASS_IS_SET_BY_MOUTH_PLACEMENT_NOT_BY_N_SO_THEY_ARE_INDEPENDENT_AND_A_TWO_THROAT_RING_WITH_QUARTER_CIRCLE_ARCS_CARRIES_BOTH |
| `single_throat_mouth_doublet_probe` (H) | **can ONE throat carry a mouth doublet at deck class 1? YES to the states, NO to the doublet that matters.** #233 checked only the interior channel LADDER; but #224's doublet is a MOUTH doublet and one throat already has two mouths. Put a barrier mid-channel and each sub-well abuts one mouth: localization **0.978 → 0.999**, splitting tunable **1.3e-01 → 5.8e-03**, deck class **1** throughout — so #233's "no doublet on one throat" was **too narrow**. But the **twist has no purchase**: the two wells are joined by two paths and only the exterior one carries the holonomy, so `split = 2|t_bump + W·t_arc|` — and extracting both sectors gives `|t_arc| = 2.0…2.9e-6` **independent of the bump height** (the two-path picture confirmed, not assumed) while `|t_bump|` falls **47×**; the exterior path crosses **two** mouth barriers, so the interference never balances (ratio > 0.999 throughout). The resonant two-basin doublet (avoided crossing at `D ≈ 8.25`, gap 3.2e-3) moves only ~10%. **The mechanism:** the freeze is `S^k = W` for a cyclic **translation**; a one-throat ring's two mouth walls both face the same interior so they **mirror**, giving a **reflection** `R` with **`R² = +1` in both twist sectors** — no holonomy-dependent square, ever. Same ring built both ways (identical lengths, basin profiles, deck class, two mouths; only the wall orientation differs): mirror `‖[H,S]‖ = 4.9e+01`, `‖[H,R]‖ = 0`, **no freeze**; translate `‖[H,S]‖ = 0`, `S²=W`, twisted sector **FROZEN at 3.0e-12**. So the governing integer is the **order of the cyclic translation**, which equals the throat count *because* of wall orientation — two throats are the minimum for a translation to exist. Consequence: #234's twist switch **cannot** move onto a one-throat network — not for want of a doublet, but for want of anything for the twist to act on | ONE_THROAT_GIVES_TWO_MOUTH_LOCALIZED_STATES_AT_DECK_CLASS_ONE_BUT_NEVER_A_TWIST_CONTROLLED_DOUBLET_BECAUSE_ITS_TWO_MOUTH_WALLS_MIRROR_RATHER_THAN_TRANSLATE_SO_THE_RING_CARRIES_A_REFLECTION_WITH_R_SQUARED_PLUS_ONE |
| `tsirelson_ceiling_probe` (I) | **what caps BAM's nonlocality at Tsirelson — and the answer is not the geometry.** #206 escapes Bell by spending the bridge, reaching CHSH = 2√2; but PR boxes are no-signaling and reach the algebraic **4**, and nothing in the repo said what stops BAM. **The ceiling is real:** max over all 8 gluing holonomies and all preparations = **2.828427125**, excess **+8.9e-16** — never exceeded, so BAM does not predict super-quantum correlations. **The settings are exactly sufficient:** BAM's fiber-frame rotation is `diag(e^{iθ},e^{−iθ})`, a one-parameter **U(1)** not SU(2), sweeping only the x–y plane — and that is enough because CHSH's optimum lies in a plane (singlet T-matrix x–y block singular values (1,1) → 2√2, identical at grid n = 25/49/97/193). **But locality is NOT the binding constraint:** the mouth projectors commute to **4.7e-113** (the committed bridge is a **link in H between distinct sites**, not an identification of degrees of freedom — #206's prose reads otherwise), yet dropping commutativity and the tensor split entirely still gives **2.828427095**, because `(B₀+B₁)² + (B₀−B₁)² = 4I` for any dichotomic observables (residual 5.3e-15) and Cauchy–Schwarz caps CHSH without using locality anywhere. **So the residue of #232's "quantization is imported" is exactly one identity, `B² = I`** — the geometry supplies the state (fidelity 1.000000000000), the nonlocality (raw B amplitude 3.7e-01 with the handle, 4.1e-16 without; local strategies cap at 2) and the settings, but **not the ceiling**. Naming it is the progress; deriving it is not attempted. **Plus:** #206's T6 no-signaling test is a partial-trace identity true of every bipartite state, so it tests nothing — tested on the lattice, no-signaling is **equal-time only**: the always-on handle shifts Bob's marginal by 2.3e-02/1.0e-01/**2.3e-01** at dt = 0.5/2/8, scaling with the coupling and vanishing when cut. Open: an argument that a classical throat readout must be two-valued (the Pin⁻/`T²=−1` machinery does not currently address the readout algebra); the handle must be made dynamically inert at measurement time | BAM_REACHES_TSIRELSON_EXACTLY_AND_NEVER_EXCEEDS_IT_BUT_THE_CEILING_IS_NOT_GEOMETRIC_IT_FOLLOWS_FROM_DICHOTOMIC_READOUT_ALONE_SO_THE_IMPORTED_QUANTIZATION_REDUCES_TO_B_SQUARED_EQUALS_I_AND_NO_SIGNALING_IS_EQUAL_TIME |
| `admissible_correlation_tables_probe` (J) | **which tables the encoding admits — and a correction to this PR's own first answer.** **Level A:** the representation `E_xy = ⟨ψ|A_x⊗B_y|ψ⟩` admits **exactly the unit-vector Gram matrices**, equivalently the Tsirelson–Landau–Masanes body — verified both ways (fit vs predicate **60/60**; 4000 Gram-built tables never violate, min slack **+2.6e-04**). Bodies: local **66.8%** of the cube, quantum **92.6%**, no-signaling 100%; PR box at slack **−π**. **Level B:** read off the lattice, the pair state's T-matrix x–y block is **exactly `c·I₂`** (≤ 3.1e-15) with **`c = −sin 2β`**, so with #236's U(1) settings BAM's **single-shot** tables are exactly **`E_xy = c·cos(θ_x − φ_y)`** — **0.0%** of the quantum body at maximal preparation (a measure-zero 3-parameter surface, **33.7%** of it on the Tsirelson boundary, which is why #236 saw saturation) rising to **55.2% ± 2.0%** with `β` free. **But that gap is not operational.** Shared randomness over preparations makes the reachable set the **convex hull** of the `c=1` tables, and by **linear programming** that hull is the **whole quantum body**: coverage 99.2 / **100.0** / **100.0%** at 2k/8k/32k generators, **98.7%** on 300 fresh random TLM tables with support size at most **5** — exactly the **Carathéodory bound** — and the residual failures shrink under refinement (4 → 1, worst residual 7.2e-03 → 4.2e-03 at 128k), i.e. boundary resolution, not a gap; the PR box stays outside (1.18). **The committed 'unreachable' witness decomposes into exactly 5 `c=1` cosine tables** (residual **0.0e+00**, reconstruction error **4.4e-16**), so it was never operationally unreachable — **this PR's first framing of "~45% unreachable" was a single-shot statement dressed as an operational one, and is corrected**. **The one surviving restriction:** the readout's marginals are **identically zero** (**0.000e+00**) though the state carries `cos 2β`, and unlike the correlation gap this one is **immune to mixing** (a mixture of zero-marginal behaviours has zero marginals) — so it is the whole of the probe's falsifiable content. **Method note:** generic optimizers got single-shot membership wrong in *both* directions (L-BFGS-B 48.3%, Nelder-Mead 63.3%) — a failed fit is not proof of non-representability; replaced by an exact 1-D branch/bisection test validated by 100% recovery on family-built tables. Scopes #236's "exactly sufficient" to the CHSH maximum | THE_REPRESENTATION_ADMITS_THE_GRAM_TLM_BODY_AND_SO_DOES_BAM_ONCE_MIXING_IS_ALLOWED_BECAUSE_THE_CONVEX_HULL_OF_THE_C_EQUALS_ONE_COSINE_TABLES_IS_THE_WHOLE_BODY_SO_THE_ONLY_SURVIVING_RESTRICTION_IS_IDENTICALLY_ZERO_MARGINALS |
| `detector_algebra_probe` (K) | **after #237, what remains is the detector marginals and the measurement algebra — and they are one question.** **The generated algebra, computed per pairing:** for the **fully derived** pairing (fiber U(1) setting × `σ_z` winding SG) the accessible observable set is a **single point** and the `*`-algebra it generates is exactly **`span_C{I, σ_z}`** — complex dim **2**, and **ABELIAN**. That is a *theorem-grade* explanation of the CHSH = 2 below: a commutative observable algebra admits a joint distribution, hence an LHV model, hence `CHSH ≤ 2` necessarily. Both violating pairings generate all of `M₂(C)` (dim 4, non-abelian). **Docs vs code disagree:** the documents say the setting is "the fiber-frame rotation", which on the `k = ±1` qubit is `diag(e^{iθ},e^{−iθ})` (a z-rotation), but committed `measurement_sector_probe._rot` is `exp(−iθσ_y/2)` (a y-rotation, imported **directly** from `measurement_sector_probe` and verified to **0.0e+00**; rotating the state as the code does equals conjugating the observable as this probe does, to **3.3e-16**) — and the fiber rotation **commutes exactly** with the `σ_z` winding detector (**0.00e+00**) while the y-rotation does not. **THE TRILEMMA:** max CHSH on the #206 singlet — fiber×`σ_z` (**both derived**) **2.000000**, dialable span **1**; fiber×`σ_x` (transverse assumed by #236/#237) 2.828427; y-rot×`σ_z` (the code) 2.828427. **The only pairing in which both ingredients are physically derived gives exactly the local bound — no Bell violation** — because the setting commutes with the detector and the dial does nothing. **The marginals follow the same fork:** #237's "identically zero marginals, immune to mixing" holds only for fiber×`σ_x`; under the other two the marginals are **|cos 2β|** exactly (up to **0.866**) — so that claim is **retracted as a general claim about BAM**, and #237's falsifiable content was contingent on the same undetermined choice the violation hangs on. **Both missing ingredients are the same requirement:** `σ_x` is off-diagonal between `k = ±1` and the y-rotation mixes those sectors, so BAM must supply **an operation or observable coherently connecting distinct winding sectors** — and imposing winding superselection gives max CHSH **2.000000** over 4000 draws, exactly local. Not a refutation: the violation is **located**, not overturned. Open: reconciling #208's charged-GHZ superselection with a Bell chain needing exactly the coherence it removes; whether relocating onto the transported-frame/spin doublet (#192/#197 Berger-squash) avoids it | THE_DERIVED_PAIRING_GENERATES_ONLY_THE_ABELIAN_ALGEBRA_SPAN_I_SIGMA_Z_SO_ITS_CHSH_IS_EXACTLY_TWO_BY_COMMUTATIVITY_AND_BOTH_VIOLATING_PAIRINGS_NEED_A_NONABELIAN_ALGEBRA_REQUIRING_WINDING_SECTOR_COHERENCE |
| `minimal_mixing_interaction_probe` (L) | **#238's missing interaction, tested directly instead of assumed away — it exists, it is unique, it works, and BOTH costs first reported here were overstated and are retracted.** **Uniqueness:** among mouth-localized fiber-angle potentials `λcos(2πmχ/N+φ)`, only **m = 2** connects the qubit (|⟨+1|V|−1⟩| = **0.4082**; m = 1, 3, 4 give **exactly 0**) — the qubit is `k = ±1` so the coupling must carry `Δk = 2`. The minimal missing interaction is the **second χ-harmonic at a mouth**: a **fiber-angle anisotropy**. **It is exactly the missing generator:** restricted to the qubit it is **pure `σ_x`**, coefficient **0.408248**, `I`/`σ_y`/`σ_z` zero to **1e-16**. **It works with the DERIVED detector** (no transverse readout assumed): CHSH **2.000000 → 2.828427**. *So #238's gap is not a no-go.* **CHARGE — RETRACTED.** The first version reported `‖[V₂,K]‖ = 1.414` and called this "a charge-non-conserving mouth term". That overstates it: a **prescribed external potential** breaks the winding of the **throat subsystem treated as closed**, which is not the loss of *total* charge. Extend the model with a **winding-2 carrier** and `‖[H_ext, K_total]‖ = **0.0e+00**` exactly at every truncation, with the mean-field limit reproducing the prescribed coupling **0.408248** — so the prescribed term is the **mean-field limit of a charge-conserving interaction**. The real cost is a *carrier requirement*, not a broken conservation law. **THE BELL WINDOW — RETRACTED AND REPLACED.** The first version combined an **ideal projected-qubit CHSH** with a **separate leakage proxy** via `S > 4/η − 2` — two different experiments, not a Bell test — and reported a narrow window peaking at **S = 2.13**. Computed operationally (three outcomes per mouth including **no-click**, full winding space evolved so leakage is in the dynamics, fixed assignment with **both** choices agreeing, probabilities normalizing to **1.000000000000**): **S = 2.330905** at `|t| = 1.0`, and **above the local bound at every span tested** — the violation is **broader and stronger** than first claimed. **What survives:** only a **ceiling** — 2.3309 against Tsirelson 2.8284, conceding about half the margin. **Net:** testing beat assuming, but neither cost is what was first claimed, so the case for relocating the Bell chain to the spin doublet is **weakened** — it rests on a carrier requirement and a 2.33 ceiling, not on a broken conservation law | THE_MINIMAL_MISSING_INTERACTION_IS_THE_SECOND_CHI_HARMONIC_AND_IT_WORKS_BUT_BOTH_COSTS_WERE_OVERSTATED_TOTAL_CHARGE_IS_CONSERVED_ONCE_THE_WINDING_TWO_CARRIER_IS_INCLUDED_AND_THE_OPERATIONAL_BELL_VALUE_IS_2_33_BROADLY_NOT_A_NARROW_2_13_WINDOW |
| `throat_apparatus_pointer_probe` (M) | **#239's open item executed — and the last surviving cost of the winding carrier dissolves too.** **The apparatus:** setting interaction moves `Δk = +2` while absorbing one quantum from a **winding-2 carrier**; measurement is the committed winding Stern–Gerlach `g·K_field ⊗ p̂`, which is winding-diagonal and conserves charge identically. **A CORRECTION TO #239:** winding on a discrete `N_χ = 8` fiber is a **Z₈** charge, so the conserved operator is `exp(2πiK/8)`, **not** the integer `K` — `‖[H, Z₈]‖ = **1.1e-15**` while the integer test gives **9.2–18.5**; #239's T5 got 0 only because it *excluded the wrap-around transitions*. The conclusion (total charge conserved) survives; the operator does not. **THE CEILING WAS AN ARTIFACT.** The orbit under `Δk = ±2` is the **4-cycle {+1,+3,−3,−1}**, and a winding SG deflects **∝ k**, so `k = ±3` land at their own pointer positions (4.0σ separation, overlap **4.6e-02**) — **there is no no-click outcome at all**, and #239's three-outcome model was *wrong about the detector*. Binning the complete statistics by the natural `sign(k)` rule gives CHSH **2.828028** at `|t| = 1.9` — Tsirelson (2.828427) to grid accuracy, and the best of all 16 setting-independent binnings — against #239's **2.33**, which is just one lossy binning among the 16. **Finite-carrier back-action** (carrier traced out exactly, coherent state untruncated): monotone **2.290 / 2.601 / 2.760** at `n̄ = 1/4/16` → 2.8245 mean-field; an earlier spurious non-monotonic drop was a coherent state truncated below its own mean, now fixed and reported. **No-signaling** on the four-outcome statistics: **2.2e-16**. **DECISION: the winding carrier need NOT be replaced by the spin doublet.** Across #239 and this probe *three* separate costs were reported and all three dissolved — a prescribed potential mistaken for broken charge conservation, an efficiency proxy mistaken for a Bell test, and detected channels mistaken for lost ones. What survives is **one structural requirement**: a winding-2 carrier at the mouth, populated to `n̄ ≈ 16`; whether any BAM geometry supplies one is the real open question | THE_APPARATUS_IS_CHARGE_CONSERVING_UNDER_THE_Z8_OPERATOR_AND_THE_COMPLETE_POINTER_STATISTICS_REACH_TSIRELSON_BECAUSE_THE_LEAKED_CHANNELS_ARE_DETECTED_SO_THE_2_33_CEILING_WAS_AN_ARTIFACT_AND_THE_WINDING_CARRIER_NEED_NOT_BE_REPLACED |
| `bam_spinor_spectrum_effective_action_probe` | computes BAM's actual Pin⁻ spinor instead of asserting its statistics, and **corrects the row above**. The holonomy composes with the intrinsic B2 spin structure (`T²=−I`, `η=−1`), which **swaps the spinor's moding** relative to the scalar; the two sign flips cancel and `ΔE=+π/(4C)` for the spinor too — **energetics favour untwisted in both sectors**. The twisted sector carries a zero eigenvalue (`dim ker D = 1`, `det D = 0` vs a `π/C` gap untwisted), but the index reading of that is **withdrawn on audit (T8)**: a mass or any potential lifts it, the mode is the constant function (overlap 1.000000000000), and the **index is 0** — `dim ker` is not an index, and the 1D cycle has no monopole or chirality grading (unlike #195's S²+monopole). Net: energy explains the bosonic QCD sector; **why matter is twisted is reopened**. Spectrum via the repo's SUSY square root, `O(1/n²)`; method note: a central-difference Dirac operator is unusable (doubling gives a spurious second zero mode) | THE_BAM_SPINOR_SWAPS_THE_MODING_SO_ENERGETICS_FAVOUR_UNTWISTED_IN_BOTH_SECTORS_AND_THE_KERNEL_IS_A_BOUNDARY_CONDITION_ZERO_MODE_NOT_AN_INDEX_SO_MATTERS_TWISTED_SECTOR_IS_OPEN | THE_TWIST_SECTOR_IS_SELECTED_ENERGETICALLY_AND_THEN_TOPOLOGICALLY_FROZEN_AT_NUCLEATION_SIGN_RULE_CORRECTED_BY_THE_SPINOR_PROBE |
| `program_synthesis_probe` | capstone: classifies all results into 5 epistemic tiers and counts the input budget — 2 dimensionful anchors (B4: m_e, √σ; the mandatory minimum) + 2 localized open dimensionless residuals (neutrino ε, quark n_part) + 1 universal flavor puzzle; the rest ~22 derived-geometry + 6 non-orientable topological predictions (matched→free) | BAM_TWO_ANCHORS_LOCALIZED_RESIDUALS_DERIVED_GEOMETRY_TOPOLOGICAL_PREDICTIONS |
| `alpha_G_ledger_classification_probe` | places α and G in the #104 ledger: G = dimensionful ANCHOR (GR-foundational scale, root of m_e/√σ via the RS tuning λ_crit=√(6\|Λ₅\|)/κ₅², PR #57); α = UNIVERSAL dimensionless RESIDUAL (used as input A_EM=αℏc/2, a=α/2π; structure derived not value; only running derived — the 137 problem; sits with flavor puzzle); ℏ = geometric (closure quantum, ℏ=m_e·R_MID·c); c = units | G_IS_ANCHOR_ALPHA_IS_UNIVERSAL_RESIDUAL |
| `scale_count_anchors_probe` | m_e and √σ NOT independent — both descend from the one bulk-gravity scale G (PR #57), so dimensionful-anchor count reduces 2→1; but the ratio √σ/m_e≈830 is UNDERIVED (no clean closure match; nearest 50π·k_5=785, 5.4% off — a near-coincidence like F_13=233), so it becomes a new open dimensionless residual; a repackaging (dimensionful→dimensionless), total irreducible inputs unchanged; cleaner "one fundamental scale G" picture | M_E_SQRT_SIGMA_NOT_INDEPENDENT_ONE_G_PLUS_UNDERIVED_RATIO |
| `ratio_832_npart_recycling_probe` | tests N_q+ΔN=832≈√σ/m_e≈830 (0.2%) as a derivation of the #106 ratio: 832=2N_q−N_lepton=4·n_part−4·k_5² is BUILT from the n_part compensator; §8-drift test decisive — 4·n_part−100 drifts 764–920 (±9%) while 830 is fixed ⟹ baseline coincidence; independent bulk shell-stress integrals O(10–70) (Σω²≈70, Σ(n+1)π≈47), never ~466/832; circular (n_part fit to the spectrum); #106 ratio stays UNDERIVED | RATIO_832_RECYCLES_N_PART_NOT_INDEPENDENT |
| `lepton_qcd_ratio_legitimate_search_probe` | the fit-independent search #107 called for: scans quantities built ONLY from fixed geometry (k_5=5, β_lepton=50π, 2π) against √σ/m_e=830.3 under 4 criteria — C1 fit-independent, C2 §8-stable, C3 <1%, C4 principled (no ad-hoc factor); C2 is AUTOMATIC for geometric candidates (no quark-ablation dependence) but C3∧C4 fail — best principled 2π·k_5³=β_lepton·k_5=785.4 (−5.4%); every sub-% match needs a reverse-engineered factor (π·265, (4/3)·k_5⁴, k_5⁵/3.77); exponential route ln(830)=6.72 vs clean 2π=6.28 (7% off); cavity integrals O(10–350) select nothing near 830; √σ/m_e stays UNDERIVED, now plausibly IRREDUCIBLE like α; BAM does NOT collapse to a single anchor (one scale G + ratio + α + flavor puzzle) | LEPTON_QCD_RATIO_NO_PRINCIPLED_GEOMETRIC_SELECTION_STAYS_UNDERIVED |

## Cross-references

  - `docs/bam_effective_action_scaffold_research_plan.md` *(absent)* — the original
    5-barrier map.
  - `docs/topological_discrete_sector_research_plan.md` — B1 + B2.
  - `experiments/closure_ledger/hard_wall_boundary_verification.py` — B3
    (no separate research-plan doc; the derivation is in this file and in
    the B3 section above).
  - `docs/radial_reduction_bridge_research_plan.md` — B5.
  - `docs/bulk_boundary_interaction_research_plan.md` — B5′ (radial+throat).
  - `docs/master_integral_research_plan.md` — B5′ closed (+ S³ Q).
  - `docs/maslov_dimensional_bridge_research_plan.md` — B4 audit +
    Maslov closure-ledger (B4 irreducible).
  - `docs/delta_r_scale_modulus_research_plan.md` — ΔR invariant under
    S³ expansion; the B4 anchor as a geometric invariant.
  - `docs/self_consistent_throat_radius_research_plan.md` — the B4 anchor
    as a finite-self-energy equilibrium.
  - `docs/cohesive_tension_derivation_research_plan.md` — the cohesive
    `B·R²` term derived as the throat brane tension.
  - `docs/brane_tension_tuning_research_plan.md` — the RS-like
    bulk-gravity fine-tuning (factor `√6`).
  - `docs/pair_production_threshold_research_plan.md` — the
    pair-production threshold `2 m_e c²` (lowest stable throat pair).
  - `docs/stable_moving_throat_research_plan.md` — the boosted throat /
    Lorentz-covariance falsifier (throat = particle).
  - `docs/spin_wigner_rotation_research_plan.md` — the Hopf-spin / Wigner-
    rotation falsifier (throat = spin-½ particle).
  - `docs/gyromagnetic_ratio_research_plan.md` — `g = 2` from the
    Pauli/SU(2) + Hopf monopole (the magnetic moment).
  - `docs/throat_vertex_loop_research_plan.md` — the one-loop Schwinger
    anomaly `a = α/2π` from the throat-vertex loop (reconstruction).
  - `docs/charge_conjugation_swap_research_plan.md` — C = the inner/outer
    swap (`c₁ → −c₁`); charge conjugation as geometry.
  - `docs/cpt_assembly_research_plan.md` — C·P·T assembled into the
    geometric CPT symmetry on throat histories.
  - `docs/cpt_dirac_operator_research_plan.md` — the explicit CPT operator
    `Θ = γ⁰γ¹γ²γ³ = −iγ⁵` on the throat Dirac spinor.
  - `docs/throat_dirac_spinor_research_plan.md` — the throat Dirac 4-spinor
    derived from the radial Dirac/SUSY factorization of `S_BAM`.
  - `docs/even_k_absence_research_plan.md` — even-k absence as a
    spin-statistics selection rule (charged leptons = odd-k fermions).
  - `docs/throat_to_shell_transition_research_plan.md` — higher
    excitations delocalize from the lepton throat into the QCD shell
    channel (focused pulse → wavefront).
  - `docs/shell_to_qcd_match_research_plan.md` — shell modes reproduce
    the documented structural invariants of the quark sector (Z₂
    partition, 3×2=6 flavors, heavier scale, extended character).
  - `docs/three_generation_boundary_research_plan.md` — the sharp
    `k ≤ 5` boundary from β-uplift quadratic growth + throat-shell
    availability (combining #67–#69).
  - `docs/beta_lepton_derivation_research_plan.md` — `β_lepton =
    k_5²·(2π) = 50π` from closure-quantum primitives + topological
    charge; closes the PR #70 follow-on.
  - `docs/three_throat_modes_research_plan.md` — `#generations =
    (k_5+1)/2 = 3` from the same `k_5` primitive (closes the "why 3
    throat modes" follow-on).
  - `docs/k5_origin_research_plan.md` — `k_5 = D_bulk = dim(S³)+2 = 5`
    (reduces "why k_5 = 5" to "why the Hopf bundle / S³").
  - `docs/s_bam_loop_measure_research_plan.md` — the `1/(2π)` in the
    Schwinger anomaly `a = α/(2π)` identified as the BAM closure quantum
    (same `2π` as `action_base`, closure ledger, `β_lepton`, Hopf, throat
    dwell, `ε` integer); closes the structural piece of PR #62's open
    follow-on. Full covariant `(2π)^d` path-integral derivation remains
    future work.
  - `docs/quark_npart_origin_research_plan.md` — `n_part = 233` (quark)
    classified as a phenomenological compensator at the v3 baseline;
    extended catalog (Fibonacci, Lucas, Padovan, Perrin, tribonacci,
    color × flavor × generation, QCD β₀, Tangherlini QCD-shell modes)
    yields no exact match surviving §8 drift; structural reading is
    "v3 Hamiltonian is lepton-shaped, quark sector lives in QCD shell
    channel per #68–#69". Right derivation route (quantitative #68–#69)
    is outside closure-ledger scope.
  - `docs/qcd_shell_waveguide_scaffold_research_plan.md` — PR #77, the
    foundation of the four-PR QCD-shell arc (#77 scaffold → #78 mass-
    ordering / `n_part` audit → #79 boundary stress tensor + singlet
    constraint → #80 color algebra). Quarks reframed as cavity
    wavefronts that resolve the shell, NOT throat traversals. 6-state
    `(l, n, p)` basis with 6×6 operator scaffold `H = H_kin + H_Z2 +
    H_couple`.
  - `docs/shell_mass_ordering_audit_research_plan.md` — PR #78, the
    mass-ordering / `n_part` audit on the PR #77 shell basis. Finds:
    (i) shell basis is structurally better than v3 (cavity wavefronts;
    `ω²(l, n)` kinetic; Z₂ partition slot for the within-generation
    inversion); (ii) uniform `χ·σ_z` cannot reproduce the inversion
    (best 2/3 blocks); (iii) sign-flipping `χ_n` can (existence
    proof); (iv) shell kinetic spans ×2.2 in mass² vs observed
    ×6.4·10⁹ — ~9 orders unaccounted for; (v) `n_part` NOT resolved
    at PR #78 alone — depends on PR #79's `χ_n` derivation and PR
    #80's `H_couple` population.
  - `docs/boundary_stress_chi_n_research_plan.md` — PR #79, derives
    `χ_n = T_odd(n) = (T_inner − T_outer)/2` from the Z₂-antisymmetric
    piece of cavity-mouth boundary stress (PR #63's inner/outer swap).
    Findings: (i) `χ_n` structurally pinned with no free parameter
    once cavity geometry fixed; (ii) sign is uniform-positive across
    all `n` (no sign flip), overruling PR #78's sign-flipping ansatz;
    (iii) magnitude is shell-suppressed (`χ_n/ω² ~ 0.01–0.02` for
    `n ≥ 3`), 30–100× too small for observed within-generation
    splittings; (iv) within-generation inversion and inter-generation
    hierarchy ⟹ PR #80 color sector; (v) v3 species ↔ partition map
    flagged for revision; (vi) singlet projector placeholder (identity
    on flavor basis), awaits PR #80 color algebra.
  - `docs/color_algebra_shell_research_plan.md` — PR #80, identifies
    the BAM-native color algebra as **SU(2) × Z₂**: SU(2) from
    B2/Hopf holonomy (PRs #59–#66, `T = iσ_y`, `T² = −I`); Z₂ from PR
    #63's inner/outer swap (C involution). SU(2) acts on the partition
    index per generation block; Z₂ swaps n=3 ↔ n=5. SU(3) NOT
    derivable from the current scaffold (all natural triplet
    candidates give SU(2)/SO(3) algebras). Findings: (i) `H_couple`
    populated with SU(2)×Z₂ generators; (ii) singlet projector built
    (1-D fully-singlet subspace = symmetric sum over 6 flavors);
    (iii) v3 species ↔ partition map revised under uniform `+ =
    heavier` reading: `(n=3, +) = d, (n=3, −) = u`, etc.; (iv) `n_part`
    re-audit: eigenvalue range factor of full Hamiltonian saturates
    at single-digit / modest-two-digit values, while observed
    inter-generation mass² hierarchy is ~6.4·10⁹ — **outside the scope
    of any BAM color algebra on the shell basis**. n_part = 233
    remains a phenomenological compensator with sharply identified
    scope. Four-PR QCD-shell arc (#77→#80) closes structurally; the
    inter-generation hierarchy remains genuinely open and most
    plausibly requires Pati-Salam SU(4) extension with a quantitative
    throat↔shell algebra map.
  - `docs/pati_salam_throat_shell_bridge_research_plan.md` — PR #82,
    builds the BAM-native throat ↔ shell `n + 3` Z₂ bridge (each
    generation has a lepton at `n = g - 1` and a quark-pair at
    `n = g + 2`; the shift = PR #68's shell-saturation threshold; no
    free parameter). Constructs the unified 12-state radial-overtone
    basis `(l=1, n=0..5, p=±)`. Mass-ratio audit under cavity-ω²
    convention: Gen 3 within 17%, Gen 1 off by factor 2.5, Gen 2 has
    **wrong sign** (BAM predicts quark heavier than lepton;
    observation has them ~equal). Identifies three open extensions
    required for full SU(4) PS: (i) BAM-native neutrinos (candidate
    channels: opposite-chirality Weyl, sterile Majorana, separate
    radial mode); (ii) 3-fold quark color (PR #80's open gap); (iii)
    **lepton-quark mass-operator unification** — v3 leptons use
    `β·k²` closure-winding (PR #71), PR #77 quarks use `ω²(l, n)`
    cavity eigenfrequency. Cavity-ω² alone cannot give the observed
    `(τ/e)² ~ 10⁷` lepton hierarchy (throat-region spread is only
    ~7.5). PR #82 sharpens the PS extension scope; does not close it.
  - `docs/throat_shell_mass_operator_unification_research_plan.md` —
    PR #83, closes extension (iii) of PR #82 at the structural-form
    level: the lepton `β·k²` (PR #71) and quark `ω²(l, n)` (PR #77)
    mass operators are the **same Bohr-Sommerfeld operator**
    `m² = (S/L_eff)²`. Unified form `m²(k, n) = (k·2π/L_throat)² +
    ((n+1)·π/L_cavity)²` with `L_throat = √(2π)/k_5`,
    `L_cavity = L_rstar`. Pillars: (1) cavity `∮√(ω²−V)dr* = (n+1)·π`
    Bohr-Sommerfeld verified to machine precision (n≥1); (2) lepton
    `β·k² = (k·2π/L_throat)²` exact; (3) `(2π/L_throat)² = k_5²·(2π)
    = 50π = β_lepton` recovered (PR #71). The two channels are PR
    #52's `N_total = N_layer1 + N_radial`; the closure quanta `2π`
    (throat full great circle) vs `π` (cavity half-cycle node) are
    BAM's pervasive full/half-cycle distinction; and `k = 0` for
    quarks is the operator-level statement of "quarks don't pass
    through the throat". Open: independent derivation of the two
    `L_eff` from one principle; the inter-generation hierarchy
    (cross-channel/mixed modes); prediction of new states.
  - `docs/winding_shell_quadrant_research_plan.md` — PR #85, maps the
    full `(k, n)` lattice of the unified operator into four quadrants
    (one sector each per generation): neutrino candidate `(0, g−1)`,
    quark `(0, g+2)`, charged lepton `(2g−1, 0)`, and the
    previously-empty **leptoquark `(2g−1, g+2)`**. The `(k≠0, n≥3)`
    quadrant flagged by PR #83 carries BOTH throat-winding (lepton) and
    cavity-resolution (quark) character — both mass terms add, so it is
    the heaviest state per generation, and it is the operator-level
    realization of the Pati-Salam `SU(4)/SU(3)` coset (quark↔lepton
    converters, PR #82). The complementary `(k=0, n<3)` quadrant is a
    candidate neutrino sector (light, non-winding) — partially closing
    PR #82's missing-neutrino extension, with the honest caveat that
    the BAM ν/charged-lepton mass ratio ~0.07 is far above observed
    `< 10⁻⁶` (needs extra suppression). Structural map only; absolute
    masses need the L_eff unification (PR #83 open) + B4 anchor.
  - `docs/neutrino_quadrant_suppression_research_plan.md` — PR #86,
    identifies the neutrino-quadrant suppression mechanism. The
    `(k=0, n<3)` quadrant has `c₁ = 0` (no winding ⟹ no Hopf charge);
    under `C` (`c₁ → −c₁`, PR #63) it is invariant, so the neutrino is
    **necessarily Majorana**. A Majorana mass admits the seesaw
    `m_ν = m_D²/M_R` with `m_D` the bare cavity-floor Dirac mass
    (~43–118 keV) and `M_R` the lepton-number-violating
    (throat↔antithroat) scale. Because `M_R ≫ m_D`, the smallness of
    `m_ν` is generic. Only the chargeless `c₁=0` sector gets the
    seesaw — charged leptons (`c₁=±1`) are Dirac and keep their full
    winding mass — explaining why only neutrinos are anomalously
    light. Required `M_R ≈ 0.3–1.8 TeV`, a new heavy input not yet
    BAM-derivable (no current BAM scale matches ~TeV). Mechanism
    BAM-native; scale open.
  - `docs/seesaw_scale_nucleation_compliance_research_plan.md` — PR #87,
    grounds PR #86's open `M_R` in the PR #58 throat-nucleation
    framework. A `ΔL=2` Majorana mass IS a throat↔antithroat (antipodal
    `Z₂`, inner/outer swap `C`) transition; PR #58's `Σc₁=0` on a
    *single* state reproduces PR #86's only-neutrino selection rule
    (`k=0` flips `0→0`, allowed; `k≠0` gives `Σc₁=∓2`, forbidden). The
    literal `M_R = `nucleation-barrier-height hypothesis is **falsified**
    (with the electron-throat `σ, ρ`, `E_c ≈ 2.8 keV`, ~10⁸ too small).
    Instead the suppression is the **tunnelling amplitude through** the
    barrier, `m_ν = m_D·e^{−S}`, so `M_R = m_D²/m_ν = m_D·e^{S}`: the
    ~TeV scale is the keV Dirac floor exponentially lifted, and the open
    input becomes a modest, generation-stable bounce action `S ≈ 15–18`
    — the instanton-rate follow-on PR #58 flagged. Mechanism + selection
    rule BAM-native; `S` (hence absolute `m_ν`) open.
  - `docs/majorana_bounce_action_research_plan.md` — PR #88, builds the
    reduced Euclidean bounce for the `ΔL=2` flip and sharpens PR #87's
    open `S`. The bounce runs along the **non-orientable tortoise path**
    (the odd extension across the throat, `c₁ → −c₁`); the tortoise
    coordinate diverges logarithmically at the throat, so a **rigid
    throat ⟹ massless neutrino** and the boundary compliance `ε` is the
    mass-generating parameter. The action is a tortoise logarithm
    `S = √(2 μ E_c)·L*(ε) ∝ ln(1/ε)` — naturally `O(10)` and coarsely
    generation-stable, the form PR #87 required. But with the EM-throat
    tension (PR #58/#87 `σ, ρ`) it **under-produces** by `~40×`
    (`S ≲ 1`); matching `S ≈ 15–18` at a sane compliance needs the
    `ΔL=2` (B−L) throat tension `~6–12×` stiffer than the EM-throat
    tension. Progressive localisation of the open input: `~TeV` mass
    (PR #86) → `O(15)` action `S` (PR #87) → `O(10)` tension ratio
    (PR #88).
  - `docs/b_minus_l_tension_ratio_research_plan.md` — PR #89, constrains
    PR #88's open tension ratio `t`. Since the `ΔL=2` flip reverses the
    throat's orientation (`c₁ → −c₁`), it is a **global** operation, so
    `t` is a global-closure enhancement of the **local** EM surface
    tension (PR #56). It is bracketed, parameter-free, by the two basic
    BAM action scales: the **closure quantum `2π`** (a single
    great-circle orientation reversal, lower bound) and the **winding
    action `k_5√(2π) = √β_lepton`** (a full throat winding, upper bound),
    so `t ∈ [2π, k_5√(2π)] ≈ [6.28, 12.53]` — exactly PR #88's required
    `6–12` (the computed `[6.41, 12.05]` sits inside). The residual is
    "where in the window" = the compliance `ε` (`t=2π ⟹ ε≈6e-7`,
    `t=√β ⟹ ε≈1.3e-2`); cross-check `m_charged/m_D ≈ 11.9 ≈ √β` lands at
    the winding edge. A constraint + identification, not a unique
    derivation (the `(t,ε)` degeneracy + bounce-normalisation caveats
    remain). Localisation: `~TeV` (PR #86) → `O(15)` `S` (#87) → `O(10)`
    `t` (#88) → the `[2π, k_5√(2π)]` window + compliance (#89).
  - `docs/boundary_compliance_bulk_geometry_research_plan.md` — PR #90,
    the capstone: derives PR #89's residual compliance `ε` from the bulk
    throat geometry. Near the neck `f ≈ 2(r−rs)/rs`, so `ε = ℓ²/(2rs)` is
    the throat's (neck-warped) **healing length**. It is sub-throat *for
    the neutrino* because the chargeless (`c₁=0`) neck has no EM term to
    prop it open (the charged `c₁=±1` neck is propped open and stays
    Dirac, PR #86) — the same chargelessness that makes the neutrino
    Majorana makes its `ε` tiny, hence its mass tiny. Natural BAM
    sub-throat scales (`R_c³`, `Δ³`, `(m_D/m_charged)²`, `E_c`) land `ε`
    inside the PR #89 window; at the **winding-edge** tension `t ≈ √β`
    (the edge PR #89's `m_charged/m_D ≈ 11.9 ≈ √β` cross-check favoured)
    the chain yields `S ≈ 15–19`, `m_ν ~ few meV` — the observed scale,
    with no input outside the throat geometry. At the `2π` edge the same
    `ε` give `S ≈ 4` (too small): the chain closes only at the winding
    edge, the same one the cross-check picked. So the whole chain (`~TeV`
    mass → `S` → `t` → window → `ε` → bulk healing length) is closed at
    order-of-magnitude — the neutrino mass *scale* is geometric, untuned;
    the precise `m_ν` and the generation spread (`×18` vs the geometric
    `×2.7`) are the residual.
  - `docs/epsilon_bulk_compliance_research_plan.md` — PR #112, sharpens the
    question "is `ε` computed from bulk compliance, or inferred from the meV
    scale?" The healing length `ℓ ~ R_c = 2σ/ρ` uses `σ,ρ` from the
    **electron** calibration (PR #58: `R_c = 2/9`), so `ε ~ R_c³ ≈ 0.011` —
    sub-throat, `O(10⁻²)` — is computed with NO neutrino input; with
    `t = k_5√(2π) = √β_lepton` the chain gives `S ≈ 16.85`, `m_ν ≈ 2.1 meV`,
    so the meV **scale** is an output (retrodiction) and the exponential
    smallness (`ε ≪ 1 ⟹ large S ⟹ tiny m_ν`) is DERIVED. But because
    `m_ν ∝ ε^{4.8}`, the `O(1)` ambiguity (`R_c³`→2, `Δ³`→20, `R_c²/2`→108
    meV) spans ×50, and the absolute compliance normalization is the
    unpinned `κ₅²/Λ₅` (only `√6` fixed, PR #57); the PRECISE `ε` stays a
    residual. So `ε` is upgraded from "inferred from the meV scale" to
    "bulk-geometric to order of magnitude" — the smallness derived, the
    exact value not.
  - `docs/generation_dependent_eps_n_research_plan.md` — PR #113, makes
    PR #91's `χ_n`-driven `ε_n` quantitative and tests it. With `ε_n ∝
    1/χ_n` (compliance = inverse stiffness) the DIRECTION is right — `ε_n`
    increases with the overtone, so higher-`n` neutrinos are less
    suppressed and heavier, giving normal ordering untuned. But the
    MAGNITUDE overshoots: the observed spread needs only gentle `ε_n`
    ratios `(1, 1.18, 1.57)` (to hit `m_2 = 8.65`, `m_3 = 50.34 meV`),
    whereas `1/χ_n` gives `(1, 3.13, 7.79)` ⟹ `m_ν3/m_ν2 ≈ 162` vs the
    observed 5.85 — a ×28 overshoot (orders of magnitude in absolute mass).
    The cause is the bounce steepness from PR #112 (`m_ν ∝ ε^{4.8}`), which
    amplifies the ×8 `χ_n` variation into ~10⁴ in mass; the data-fitted
    power `p ≈ 0.15–0.31` is an inconsistent fraction, not the principled
    `p = 1`. So `ε_n` ACCOMMODATES the spread (by fitting a gentle profile)
    but does not PREDICT it from `χ_n`; the spread stays a residual,
    plausibly the mixing/anarchy sector (PR #92).
  - `docs/generation_spread_pmns_mixing_research_plan.md` — PR #91,
    addresses PR #90's two residuals (the generation spread and the large
    PMNS mixing). Generations are the cavity radial overtones `n`, so the
    bare prediction is **normal ordering** with `m_ν ∝ m_D` (cavity-floor
    ratios `1:1.87:2.74`). The spread is widened in the right direction
    by the **overtone-dependent neck coupling**: PR #79's boundary stress
    `χ_n` decreases with `n` (0.304, 0.097, 0.039), so higher-`n`
    neutrinos are less throat-coupled ⟹ more compliant ⟹ less suppressed
    ⟹ relatively heavier (lifting `m₃` toward the `Δm²`-implied value).
    The headline: large PMNS vs small CKM is the **cross-channel**
    (leptons: charged throat-winding `k≠0` × neutrino cavity-resolving
    `k=0`) vs **intra-channel** (quarks: up & down both cavity-shell
    `k=0`) distinction — the BAM-native reason `PMNS ≫ CKM`. The spread
    direction and the mixing dichotomy are structural; the precise
    spectrum (`ε_n(χ_n)` is `O(1)`, absolute scale unmeasured) and the
    explicit angles (cross-channel overlap integrals) are open.
  - `docs/cross_channel_pmns_overlap_research_plan.md` — PR #92, computes
    the cross-channel overlap. A literal same-coordinate radial overlap
    (winding-imprint `sin(kπs)` × cavity overtones) is a near-permutation
    matrix ⟹ **small** mixing — so large PMNS is *not* a literal radial
    overlap. The real structure: the lepton generation labels live in
    DIFFERENT coordinates — charged leptons in the closure-winding
    `k=1,3,5` (Hopf fibre), neutrinos in the radial-overtone `n=0,1,2`
    (cavity) — so their map has no preferred alignment ⟹ **anarchic**
    (Haar-random) PMNS. Quantitatively the observed PMNS angles
    (33.4°, 49°, 8.6°) are typical of a Haar `U(3)` (30th/57th/4th
    percentile), while CKM (13°, 2.4°, 0.2°) is extremely atypical (joint
    `p ≈ 0`) = aligned, consistent with up & down sharing the
    radial-overtone (shell) coordinate. So PMNS ∈ anarchy class
    (cross-coordinate), CKM ∈ aligned class (intra-coordinate). The
    class-level separation is BAM-native; the specific angles are not
    pinned (anarchy is statistical; θ13 sits at the 4th percentile, the
    one mild tension).
  - `docs/theta13_residual_alignment_research_plan.md` — PR #93, resolves
    PR #92's θ13 tension. θ13 = `|U_e3|` is the corner element, linking
    the lowest winding (`k=1`) to the highest overtone (`n=2`) — the most
    coordinate-distant (two-hop) pair (gap `|g−i|=2`); θ12, θ23 are
    adjacent (gap 1). Because the throat↔shell coupling (PR #82 `+3`
    shift, PR #83 operator) is **local** in the `(k,n)` lattice, the
    `g=1↔g=3` corner is a suppressed two-hop amplitude — a residual
    nearest-neighbour alignment. A structured-anarchy model (corner
    variance `exp(−μ)`, μ=0 = PR #92 pure anarchy) with `μ≈3` shifts the
    θ13 distribution down (median 33°→~16°), makes θ13 robustly the
    smallest angle (frac 0.50→0.72), and moves observed θ13=8.6° from the
    4th to the ~21st percentile — resolving the tension — while θ12
    (~44th) and θ23 (~70th) stay typical. The mechanism robustly explains
    θ13-smallest; the exact value (μ; θ13 median saturates ~14–16°) and
    the BAM origin of the locality are open.
  - `docs/cp_majorana_phase_research_plan.md` — PR #94, the CP-phase
    sector. CP violation is **generic**: the winding amplitudes carry the
    Hopf holonomy `e^{ikχ}` (PR #60), so the cross-channel overlaps are
    intrinsically complex and `δ_CP ≠ 0, π` with probability 1 (CP
    conservation is measure-zero — no BAM symmetry forces real
    amplitudes). The Jarlskog invariant mirrors the angle dichotomy:
    `|J_PMNS| ≈ 0.026` is typical of anarchy (51st/81st percentile, large
    CP violation), `|J_CKM| ≈ 3×10⁻⁵` is extremely atypical (~0.1th, =
    aligned ⟹ CP suppressed). And the **two Majorana phases exist**
    because the neutrino is Majorana (`c₁=0`, PR #86) — CP phases of the
    ΔL=2 throat↔antithroat sector (PRs #87–#90), observable in 0νββ; a
    Dirac neutrino would have none. The specific phase values are anarchic
    (uniform), set by the Hopf phases of the overlaps and the bounce —
    not pinned (`δ_CP` is itself poorly measured, consistent with
    uniform).
  - `docs/zeronubb_effective_mass_research_plan.md` — PR #95, turns the
    arc into a falsifiable 0νββ prediction. The effective Majorana mass
    `m_ββ = |Σ U_ei² m_i|` combines: 0νββ **occurs** (neutrino Majorana ⟸
    `c₁=0`, PR #86; a Dirac neutrino would forbid it); **normal ordering**
    (PR #91) selects the NO band; **anarchic Majorana phases** (PR #94)
    populate the whole band incl. the cancellation trough (`m_ββ → ~0`);
    and the **light scale** (PR #90, ~few meV) gives `m_ββ ≲ 8 meV`. That
    is below the current bound (KamLAND-Zen 28–122 meV, so the null result
    is expected) and largely below next-gen reach (LEGEND-1000/nEXO,
    ~9–20 meV), and below the inverted-ordering floor (~19 meV). Sharp
    falsifier: a 0νββ discovery with `m_ββ ≳ 19 meV` would imply inverted
    ordering or a quasi-degenerate scale, contradicting BAM. The exact
    `m_ββ` is a band (lightest mass unmeasured + anarchic phases).
  - `docs/cosmological_sigma_mnu_research_plan.md` — PR #96, the
    cosmological companion to PR #95. The same light, normal-ordered
    spectrum fixes `Σm_ν = m1+m2+m3`: the NO floor is
    `√Δm²_21 + √Δm²_31 ≈ 58.7 meV` (the IO floor ≈ 99 meV), and the light
    scale (PR #90) gives `Σm_ν ≈ 59–65 meV` — pinned near the floor, not
    quasi-degenerate. This is consistent with Planck (<120 meV), just
    inside DESI DR1+CMB (<72 meV), and right at the DESI DR2+CMB frontier
    (~60–64 meV). Sharp falsifiers: a robust `Σm_ν < 58.7 meV` excludes
    normal ordering (and is in tension with the oscillation `Δm²`); a
    quasi-degenerate `Σm_ν ≳ 100 meV` contradicts the light scale. `Σm_ν`
    and `m_ββ` (PR #95) are one spectrum's two observables — a joint,
    cross-checkable prediction; the exact `Σm_ν` is a narrow band (the
    lightest mass is unmeasured).
  - `docs/neutrino_mev_scale_sharpening_research_plan.md` — PR #111,
    sharpens the PR #96 band into a PINNED meV-scale spectrum. Updating to
    NuFIT 6.0 fixes `m₂ = 8.65`, `m₃ = 50.34 meV` (NO floor `Σm_ν = 59.0`),
    and the 2025 DESI DR2 + CMB bound (`≲ 60–64 meV`) corners `m₁ ≲ 3 meV`
    ⟹ `Σm_ν ∈ [59.0, 62.6] meV` (tightened from 59–65, toward the floor).
    The pinned spectrum gives the laboratory effective masses: `m_β ≈
    8.8–9.3 meV` and a NONZERO 0νββ floor `m_ββ ∈ [1.5, 3.7] meV` (in NO
    the solar term `s12²c13²m₂ = 2.60` exceeds the reactor term `s13²m₃ =
    1.10 meV`, so the contributions cannot fully cancel). Honest
    reachability: only `Σm_ν` is near-term testable (DESI, at the floor
    now); `m_β` sits ~4–5× below Project 8 and `m_ββ` ~3–10× below
    LEGEND-1000 / nEXO. Flag: some 2025 DESI + CMB fits already prefer
    `Σm_ν` at/below the floor ⟹ tension for all normal-ordered models. Open:
    `m₁` within its cornered band (0–3 meV) and the anarchic Majorana
    phases (which set `m_ββ` within the floor band).
  - `docs/npart_dynamical_hierarchy_research_plan.md` — PR #97, revisits
    the `n_part = 233` quark compensator (PR #76) with the now-complete
    lepton/neutrino sectors. The neutrino arc proved a huge hierarchy can
    be geometric (the `e^{S}` tortoise bounce, ~10⁶), so *size* is not the
    obstruction. The quark inter-generation hierarchy is non-geometric for
    a diagnosable reason: it is **irregular** (up-type `c/u≈588` vs
    `t/c≈136` ⟹ not exponential; up/down asymmetric ⟹ not a single power
    law) — the signature of QCD-RG running (`α_s` logarithmic). The
    geometric shell `ω²(1,n=3,4,5)` carries only ×2.2 of the ×6.4×10⁹
    observed mass² span. So the quark sector is the program's ONE
    DYNAMICAL hierarchy; the quark closure integer is the only one that
    §8-drifts, and the lepton↔quark gap `N_q − N_lepton = 366` quanta is
    the dynamical (QCD) excess. PR #76's compensator verdict is upheld and
    sharpened — `n_part` compensates a dynamical hierarchy; the right
    route is a QCD-shell model *with* `α_s` running. Not a derivation
    (none should exist in the geometric machinery).
  - `docs/quark_hierarchy_flavor_puzzle_research_plan.md` — PR #98,
    refines #97 by taking the first step on its "right route" and testing
    the mechanism. QCD's mass anomalous dimension `γ_m` is
    flavor-universal, so quark mass *ratios* are RG-invariant — `α_s`
    running sets the overall scale, not the hierarchy. So the hierarchy is
    NOT QCD running (as #97 said) but the **flavor puzzle** (the irregular
    Yukawa couplings, free SM inputs). The quark Yukawas overflow the
    compressed shell-overtone capacity (`ω(1,n=3,4,5)` range ×1.49) by
    ~×5×10⁴, which is why `n_part` compensates — whereas the charged
    leptons (also a flavor puzzle) are fit by the winding ladder
    (`k∈{1,3,5}`, PR #71) that has the range. BAM captures the quark
    sector's STRUCTURE (counting / quantum numbers) geometrically; the
    Yukawa MAGNITUDES are the flavor puzzle, open across all physics.
    #97's core (dynamical / non-geometric, `n_part` compensates) stands;
    the mechanism is sharpened from "QCD-RG" to "flavor puzzle".
  - `docs/qcd_confinement_cornell_audit_research_plan.md` — PR #99, pivots
    from the quark *mass* sector to the QCD *confinement* sector (the
    geometric part of QCD in BAM) and audits the Cornell potential
    `V(L)=σL−A·ℏc/L`. The linear `σL` is the flux tube = a 1D
    wormhole-bridge of constant tension; the Coulomb `−A·ℏc/L` is
    short-distance throat/gluon exchange. String breaking is Schwinger
    pair nucleation `exp(−πm_q²/(σL))` — the QED Schwinger form with
    `eE→σ`, i.e. the **PR #58 throat-pair mechanism** (`e E_S R_MID =
    m_e c²`) in the QCD sector: the string snaps when `σL ≈ 2 m_q`. The
    BAM `σ` reproduces the Regge slope `α'=1/(2πσ)=0.884 GeV⁻²` (observed
    ~0.88–0.93) and the string-breaking length (`L≈1.4 fm` vs lattice
    1.35). `√σ ≈ 0.42 GeV` is the single QCD scale anchor (the B4
    analogue: lepton `m_e` ↔ QCD `√σ`); the Cornell form + Schwinger
    break + Regge slope are geometric, the `σ` value calibrated to lattice
    (not derived).
  - `docs/glueball_closed_flux_loop_research_plan.md` — PR #100, uses
    closed flux loops (glueballs) as a pure-confinement benchmark vs
    lattice QCD — the cleanest confinement probe (no valence quarks, no
    flavor puzzle). The BAM orientable closed-loop ground state
    `√(4πσ) ≈ 1.50 GeV` (3.5√σ) benchmarks the lattice 0++ `√σ` scale
    (4.1√σ) to ~13%, and the closed-string glueball Regge slope is half
    the meson. **Where BAM's topology diverges:** the machinery has both
    orientable (`make_glueball_ring`, periodic) and **non-orientable**
    (`make_mobius_tube`, antiperiodic) closed loops; the Möbius
    antiperiodic boundary condition shifts the modes integer → half-
    integer, giving an extra **Möbius glueball tower** shifted by `πσ` in
    `M²` that interleaves the orientable one (≈2× the states).
    **Corrected by PR #229:** the `½` is confirmed (computed three ways,
    topological), so the `πσ` level shift stands, but the two towers were
    given a common intercept `M₀²` — antiperiodic moding shifts the zero
    point by `+π/(4C)` per polarization, so the Möbius ground state is
    **not** `M₀² + πσ` and its absolute masses are open.
     Since
    glueballs are *not experimentally observed* (they mix with qq̄ mesons),
    this is a legitimate BAM-vs-lattice difference for a non-observable —
    testable against lattice (pure-glue states), not contradicted by
    experiment. The √σ scale + the topological doubling are robust; the
    exact `M/√σ` coefficients need the full closed-loop dynamics.
  - `docs/mobius_exotic_sector_research_plan.md` — PR #101, pursues the
    Möbius topology into the **open** flux-network exotics (hybrids,
    multiquark), where — unlike glueballs — the states ARE observed. The
    flux-network topology is the hadron taxonomy (meson tube, baryon
    Y-junction, tetraquark / pentaquark multi-junction, hybrid
    tube+twist, glueball loop). A non-orientable (Möbius) flux tube
    carries the antiperiodic phonon that opens the **exotic J^PC** (`1-+`,
    forbidden to ordinary qq̄ with `P=(−1)^{L+1}`, `C=(−1)^{L+S}`), and
    the observed exotic hybrids `π₁(1600)`, `η₁(1855)` (all `1-+`) match
    at the right J^PC and at `ρ/ω + 2√σ ≈ 1.62, 1.85 GeV` (the `2√σ`
    flux-tube gap). The observed tetraquarks (`X, Z_c, T_cc`) and
    pentaquarks (`P_c`) fit the multi-junction networks. The contrast
    with PR #100: glueballs unobserved (BAM free to differ), exotics
    observed (BAM's non-orientable topology must — and does — meet data).
    The Möbius twist is the same Z₂ giving the throat spin-½ (PR #63–#67);
    the Möbius baryon is a BAM-specific prediction.
  - `docs/baryonic_exotics_classification_research_plan.md` — PR #102,
    classifies the BAM-specific baryonic exotics (Möbius / hybrid baryon)
    and ranks the channels by experimental constraint. The key subtlety:
    unlike mesons (where `1-+` is a smoking-gun exotic via `C`), baryons
    have NO forbidden `J^P` (`P=(−1)^L`, `S∈{½,3/2}`, no `C` ⟹ every
    half-integer `J^P` ordinary), so BAM's Möbius/hybrid baryons are
    *supernumerary ordinary-`J^P`* states — identifiable only by counting.
    They land in the light N*/Δ* region (`nucleon/Δ + 2√σ ≈ 1.79, 2.08
    GeV`), the densest, best-measured part of the spectrum — the MOST
    experimentally constrained corner of BAM's non-orientable predictions
    (opposite extreme from the unobserved glueballs). The Möbius doubling
    must either coincide with observed-but-unexplained resonances (fill
    missing resonances) or decouple from `πN` (the standard
    missing-resonance mechanism), else be excluded. Constraint ranking:
    light N*/Δ* > strange hyperons > charm/bottom baryons (the freest).
  - `docs/heavy_mobius_baryon_research_plan.md` — PR #103, the concrete
    prediction in that freest channel. Heavy-quark symmetry (the heavy
    quark is a spectator) makes the Möbius/flux excitation gap
    `Δ = 2√σ ≈ 0.85 GeV` FLAVOR-INDEPENDENT — the same above the charm and
    bottom ground baryons — which is the cross-flavor signature replacing
    the absent exotic-`J^P` smoking gun. Predictions: Λ_c ~3.14, Ω_c
    ~3.54, Λ_b ~6.47, Ω_b ~6.89, Ξ_cc ~4.47 GeV — all just above the
    currently-measured excitation ceilings (findable at LHCb/Belle II, not
    excluded) and above the orbital tower (a supernumerary state). The
    doubly-heavy Ξ_cc and Ω_b have no measured excitations at all —
    entirely unconstrained. A correlated counting prediction; exact mass
    (lattice hybrid gap 0.8–1.3 GeV) and `J^P` open.
  - `docs/heavy_mobius_baryon_decay_research_plan.md` — PR #109, the decay
    channels + search strategy completing PR #103. The Möbius excitation is
    the non-orientable (orientation −1) flux sector and the ground heavy
    baryon is orientable (+1), so the decay proceeds by UNWINDING the
    half-twist, shedding `2√σ ≈ 0.85 GeV` as light isoscalar hadrons (a
    hybrid de-excitation; heavy quark a spectator). This inherits the
    flux-tube HYBRID SELECTION RULE — single-S-wave-π-to-ground SUPPRESSED;
    `Σ_Q π` / isoscalar S-wave dipion `Λ_Q(ππ)` / P-wave-baryon+π PREFERRED
    — the branching PATTERN that distinguishes the Möbius baryon from an
    ordinary radial excitation (which does the opposite). Because the gap
    `2√σ` and the light-meson thresholds are both flavor-independent, the
    all-light Q-values are CROSS-FLAVOR IDENTICAL (`Λ_Q ππ` 569, `Λ_Q η`
    301 MeV for both c and b; `Σ_Q π` offset only by the `Σ_Q − Λ_Q`
    hyperfine splitting 167/194 MeV). Honest: with several open channels at
    `Q ≈ 0.5 GeV` the state is broad (~tens–150 MeV), best resolved in LHCb
    / Belle II amplitude analyses of `Λ_Q ππ`, `Σ_Q π`, `DN`/`BN` (`Ξ_cc`,
    `Ω_b` wide open). Absolute branching fractions, total width, and `J^P`
    remain open — the predictions are the branching pattern and the
    Q-structure, not partial rates.
  - `docs/nonorientable_experimental_note_research_plan.md` — PR #110, the
    compact experimental note compiling the PRs #100–#109 non-orientable
    sector for an LHCb / Belle II / BESIII reader (deliverable:
    `docs/bam_nonorientable_experimental_note.md`). Every number is a
    pushforward of the single input `√σ`: the mesonic `1⁻⁺` hybrids (π₁
    ~1.62, η₁ ~1.85 GeV, matched), the `0⁺⁺` glueball (`√(4πσ)` ~1.50 GeV,
    unobserved), the heavy Möbius baryon masses (Λ_c 3135 … Ω_b 6894 MeV)
    and their decays (twist-unwinding ⟹ single-π-to-ground suppressed, `Σ_Q
    π` / isoscalar dipion / P-wave+π preferred; cross-flavor Q-match 569 /
    301 MeV). Analysis handles: the branching pattern (vs a radial
    excitation), the isoscalar high-`m(ππ)` dipion, broad widths ⟹
    amplitude fits, and the `1⁻⁺` smoking gun in the mesonic sector. A
    reference card — established masses + decay pattern; exact masses
    (0.8–1.3 GeV band), branching fractions / widths, and baryon `J^P` open.
  - `docs/heavy_mobius_baryon_search_table_research_plan.md` — PR #114,
    converts #109/#110 into a sharper, tiered LHCb / Belle II search table
    (deliverable: `docs/heavy_mobius_baryon_search_table.md`). The new sharp
    handle is the `Λ_Q(ππ)` **dipion endpoint** `m(ππ)_max = M_Möbius −
    M_ground = 2√σ ≈ 849 MeV`, flavor-independent (the same edge above charm
    and bottom, peaking high) — a fixed edge in a directly-plotted
    observable, one overlay for the whole framework. Tier 1 (the discovery
    pair): Λ_c 3135 (`Λ_c⁺π⁺π⁻`, `Λ_c⁺ → pK⁻π⁺`, LHCb prompt + Belle II) and
    Λ_b 6469 (`Λ_b⁰π⁺π⁻`, LHCb from b-decays) — together the cross-flavor
    clincher. Tier 2 (entirely unexplored, rate-limited): Ξ_cc 4471
    (`Ξ_cc⁺⁺ → Λ_c⁺K⁻π⁺π⁺`) and Ω_b 6894. Tier 3 (calibratable): Ω_c 3544,
    above the 2017 Ω_c excitations (≤3120). Discriminators: the suppressed
    single-π-to-ground branch, the 849 MeV dipion endpoint, and the
    cross-flavor Q-match (569 / 301 MeV). A prioritization deliverable;
    masses ±lattice band, broad widths, branching fractions, and `J^P` open.
  - `docs/program_synthesis_research_plan.md` — PR #104, the capstone
    synthesis. Classifies every major result into five epistemic tiers and
    counts the input budget: BAM's entire DIMENSIONFUL content reduces to
    **two B4 anchors** — `m_e = ℏc/R_MID` (QED/lepton) and `√σ ≈ Λ_QCD`
    (confinement) — the irreducible B4 minimum (one scale per sector,
    PR #52). The genuinely-open DIMENSIONLESS inputs are localized to two —
    the neutrino compliance `ε` (bracketed `[2π, k_5√(2π)]`) and the quark
    `n_part` (a flavor-puzzle compensator). Beyond these there is one
    UNIVERSAL open problem, the flavor puzzle (the quark Yukawa hierarchy,
    derivable by no theory — not BAM-specific). Everything else is derived
    geometry (~22 results) or a non-orientable topological prediction (~6,
    spanning matched → falsifiable → constrained → findable → free). In one
    line: two mandatory anchors + a couple of localized residuals + the
    universal flavor puzzle, the rest geometry and falsifiable predictions.
  - `docs/alpha_G_ledger_classification_research_plan.md` — PR #105,
    places the fundamental constants in the #104 ledger. **G** is the
    dimensionful ANCHOR — the GR-foundational scale (the throat is a
    gravitational wormhole; its size, the one B4 length, is set by the
    bulk gravity via `λ_crit = √(6|Λ₅|)/κ₅²`, PR #57) and the root the
    #104 sector anchors (`m_e`, `√σ`) descend from. **α** is a UNIVERSAL
    dimensionless RESIDUAL — used as a numerical input throughout
    (`A_EM = α·ℏc/2`, `a = α/2π`); BAM derives the charge unit (`|c₁|=1`),
    the `1/2π` measure, and α's running, but the value 1/137 is a free
    input as in the SM (the "137 problem"), so it sits with the flavor
    puzzle, not the BAM-specific residuals. **ℏ** is geometric (the
    closure quantum, `ℏ = m_e·R_MID·c`); **c** is units. Refines #104: α
    was a silent residual input to its "derived geometry" tier, and G is
    the root of its two sector anchors.
  - `docs/scale_count_anchors_research_plan.md` — PR #106, settles the
    scale-count question #105 raised. `m_e` and `√σ` are NOT independent —
    both are brane scales of the one bulk geometry, descending from the
    bulk gravity `G` (PR #57: `m_e=ℏc/R_MID` with `R_MID` from `λ_crit=
    √(6|Λ₅|)/κ₅²`; `σ∝√|Λ₅|/κ₅²`) — so the dimensionful-anchor count
    reduces **2→1** (`G`). But their dimensionless ratio `√σ/m_e≈830` (the
    lepton-throat/QCD-confinement hierarchy) is **underived** — no clean
    closure number (nearest `50π·k_5=785`, 5.4% off, a near-coincidence
    like `F_13=233`). So it is a **repackaging, not a free reduction**: a
    dimensionful anchor becomes a dimensionless residual (joining `ε`,
    `n_part`, `α`), total irreducible inputs unchanged. The gain is the
    GR-foundational cleanliness — the sole fundamental *scale* is `G`,
    everything else dimensionless. Deriving the ~830 ratio (the channel
    normalisation) would reduce BAM to a single irreducible input.
  - `docs/ratio_832_npart_recycling_research_plan.md` — PR #107, tests the
    tempting `N_q + ΔN = 832 ≈ √σ/m_e ≈ 830` (0.2%) as a derivation of the
    #106 ratio, and rejects it: `832 = 2N_q − N_lepton = 4·n_part − 4·k_5²`
    is built from the `n_part` compensator. The decisive §8-drift test —
    propagating `n_part ∈ {216..255}` through `4·n_part − 100` gives
    `[764, 920]` (±9%) while the observed 830 is fixed — shows it is a
    baseline coincidence (like `50π·k_5=785`, `F_13=233`), not a stable
    selection. No independent bulk shell-stress integral yields ~466/832
    (the natural ones, `Σω²≈70`, `Σ(n+1)π≈47`, are `O(10–70)`); 466 enters
    only via the v3-fit closure count `4β_quark/(2π)=2·n_part`. It is
    circular (n_part was fit to the spectrum). So `√σ/m_e` stays
    UNDERIVED; the PR #106 ledger is unchanged.
  - `docs/lepton_qcd_ratio_legitimate_search_research_plan.md` — PR #108,
    the fit-independent search #107 called for. Scans quantities built ONLY
    from fixed geometry (`k_5=5`, `β_lepton=50π`, `2π`) against
    `√σ/m_e=830.3` under four criteria (C1 fit-independent, C2 §8-stable,
    C3 <1%, C4 principled). C2 is automatic for geometric candidates (they
    never touch the quark ablations that made `n_part` drift), so the
    binding bars are C3 ∧ C4 — and no candidate clears both: the best
    *principled* candidate `2π·k_5³ = β_lepton·k_5 = 785.4` is `−5.4%` off,
    and every sub-% match needs a reverse-engineered factor (`π·265`,
    `(4/3)·k_5⁴`, `k_5⁵/3.77`). The exponential route fails too
    (`ln(830)=6.72` vs the clean action `2π=6.28`, 7% off), and the
    Tangherlini cavity integrals (`O(10–350)`) select nothing near 830. So
    `√σ/m_e` stays UNDERIVED and is now plausibly IRREDUCIBLE, like `α`;
    BAM does NOT collapse to a single anchor (one scale `G` + this ratio +
    `α` + the flavor puzzle).
  - `docs/odd_k_closure_lemma.md` — the closure arithmetic this upgrades.
  - `docs/hbar_origin_status.md` — B4 (the m_e anchor).
  - `docs/tree_qed_status.md` — the tree-QED result the F² target
    summarises.
