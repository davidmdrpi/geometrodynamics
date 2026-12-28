# Background subtraction in the smooth launch

The #448 review reports that dropping C₀ and δ at launch removes the
momentum spike and dropping M₀ alone does not. Reproduce both controls
through t=2 for the two smooth phases. These are diagnostic changes
to #447, never candidate solutions for the certified data.

Keep the #447 Fourier reference and all its launch corrections. Evaluate
the absolute wave residual of this reference and add it to the eight
perturbation equations. Keep the absolute Hamiltonian in the checks.
Compare with suppressing the wave residual at fixed reference and
fixed launch. Use the #448 sine scheme with 128 modes, γ=5, cap 0.012.
Require the original constraint gates and a reduction of at least 100
in peak scaled momentum through t=2. Check both phases with the cap
halved. If successful, follow to b/2 with the same reference in the
patch and compare both degrees with the #447 hull before enlarging it.
Report all failures. Numerical propagation is separate from the
initial constraint and final interval proofs.
