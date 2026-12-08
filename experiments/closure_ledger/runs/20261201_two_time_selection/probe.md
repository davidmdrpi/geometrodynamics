# Two-time single-record selection on #382's splitter: registered run against `4aa166e`

**Verdict: UNRESOLVED_NUMERICALLY**

* V validation: pass (worst 1.7e-15)
* N numerics: FAIL (probability 2.5e-04, least-action selection stable True, minimal-action change 2.6e-02)
* H Born from measure-weighted selection: FAIL
* D least action selects the larger-weight arm: FAIL (17 mismatches in 150 cells)

| prior | σ² | cells with P_acc ≥ 0.05 | max \|P(L|single) − p_Born\| | worst cell | pass |
|---|---|---|---|---|---|
| gaussian | 0.05 | 119 | 0.2513 | ([4, 36], 'antipodal', 0.16666666666666666, 0, 2) | no |
| gaussian | 0.1 | 134 | 0.4160 | ([4, 36], 'antipodal', 0.25, 3, 2) | no |
| gaussian | 0.25 | 140 | 0.4591 | ([4, 36], 'antipodal', 0.25, 3, 1) | no |
| gaussian | 0.5 | 164 | 1.0000 | ([36, 36], 'antipodal', 0, 3, 1) | no |
| gaussian | 1 | 165 | 1.0000 | ([36, 36], 'antipodal', 0, 3, 1) | no |
| gaussian | 2 | 168 | 1.0000 | ([36, 36], 'antipodal', 0, 3, 1) | no |
| gaussian | 4 | 168 | 1.0000 | ([36, 36], 'antipodal', 0, 3, 1) | no |
| ring | 0.05 | 116 | 0.2513 | ([4, 36], 'antipodal', 0.16666666666666666, 0, 1) | no |
| ring | 0.1 | 125 | 0.2513 | ([4, 36], 'antipodal', 0.16666666666666666, 0, 2) | no |
| ring | 0.25 | 137 | 0.5017 | ([4, 36], 'antipodal', 0.25, 0, 2) | no |
| ring | 0.5 | 125 | 0.4983 | ([4, 36], 'antipodal', 0.25, 3, 1) | no |
| ring | 1 | 121 | 0.9326 | ([4, 36], 'antipodal', 0.08333333333333333, 0, 1) | no |
| ring | 2 | 102 | 1.0000 | ([36, 36], 'antipodal', 0, 3, 1) | no |
| ring | 4 | 91 | 1.0000 | ([36, 36], 'antipodal', 0, 3, 1) | no |

Run time 1192 s.
