# A passive converter for the two signed channels

Freeze on d3b360b after the #406 review. The previous growth, approximate speed thresholds and launch results are known. No new capture fits. Use the primary geometry, 64 radial modes per sector and real displacement forces on all three contacts.

## Mechanical construction

Diagonalize the #406 real converter matrix. Retain its positive eigenvalue. Replace the negative eigenvalue −b by a spring attached to a freely moving internal mass, initially at rest with zero displacement. Use two real quadratures for the complex spatial projection. Choose the conformal resonance Ω = √2 ω₀ and stiffness b in the inherited normalization, so the eliminated response b ω²/(ω²−Ω²) equals −b at ω₀ = 1024(1−0.802). Keep all coefficients fixed across speeds and both arms. This is a constitutive assumption. As a static control keep the old off-diagonal element g and use both diagonal elements equal to g, the smallest trace compatible with a nonnegative matrix.

## Decisions before evolution

- Derive the exact speed for loss of frozen positive energy of the old converter. Check for actual growth separately. Prove positivity of the replacement for every subluminal frozen velocity and check the full doubled matrices at 0, 0.802, 0.954082 and 0.97. Require maximum imaginary part below 1e−7 in the replacement. Test the frequency response at the design carrier and compare a free hard packet interacting with each isolated converter at 0.802.
- Repeat the #406 dynamical expanding test at 0.802 with real positive birth amplitudes. Apply the same 0.005 midpoint tolerances and include residual converter action with the unprepared modes. Also test the ideal clean contraction using the #406 conditional phase from zero birth phase at 0.802, 0.796 and 0.808. These are known orbits. Run the static control on the primary contraction. Keep the 90% current receiver fraction at reunion and throughout 0.05 dwell and both 5% recoil tests. Include both auxiliary amplitudes in total action. Report action drift and the work and momentum balances.
- Compare 32768 and 65536 steps for the dynamical converter, doubling again as needed for changes below 0.005 in #406 observables, work-corrected energy error below 2e−5 and momentum error below 1e−8. Check the primary contraction with independent continuous integration. A stable isolated converter alone does not establish stability of the whole moving network or closure.
