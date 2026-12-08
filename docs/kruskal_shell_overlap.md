# The cold shell at proper time 1.12

The global #373 standing shell gives a contracting center at proper time 1.12. At 0.5% loading the signed velocity is −0.00249725849 and the central mass gain is 2.68198185e−8. A second integration starting on two intersecting null segments reproduces this event without returning to the global slice. The left segment follows by the exact reflection symmetry of this preparation. The experiment supplies neither a late-time tail nor extension data beyond the initial development.

## Where the exterior data come from

Let the initial slice label be $p$, with $r_I^2=b+(b-a)p^2$. The scalar-gradient support ends at $p_e=\sqrt3$. On the outgoing ray launched from this edge, the initial data in its causal past on the exterior side are exactly electrovac with mass $\mu_0+\Delta\mu_{\rm shell}$. This holds for the sampled interval while the incoming initial foot stays on the same static side of the cosmological bifurcation. The scalar flux there vanishes by domain of dependence. Scattering inside this ray is fully dynamical and is retained in the integration.

In this electrovac exterior use the cosmological Kruskal chart with $U_c$ proportional to $\exp(\kappa_c u_s)$ and $V_c$ proportional to $-\exp(-\kappa_c v_s)$, where the subscript $s$ denotes static null coordinates. On $U_c=U_e$, $V_c/V_e=\exp[-\kappa_c(v_s-v_{s,e})]$ and $2[r_*(r)-r_*(r_e)]=v_s-v_{s,e}$. The three exact horizon roots enter the tortoise inversion. Carry $\log(r_c-r)$ explicitly. The metric ratio $F/(U_cV_c)$ is finite at the simple cosmological horizon. The exterior quadrature costs no grid points outside the last outgoing shell ray.

Before matching, the initial slice supplies the same beta(9,9) cumulative mass and vanishing time derivative of the scalar as #373. Beyond the edge the sampler uses $v_s-v_{s,e}=A(p-p_e)$ with $A=(dr_I/dp)_e/F_e$. Each exterior step advances in $V_c$ with its stage-dependent Jacobian. Outgoing rays keep their initial null label. The evolution never remaps the narrowing outgoing pulse onto a fixed areal grid. The interior replay uses the logical null labels from the extraction data.

## Field equations and checks

Let $\nu=r_u$, $k=-\Omega^2/(4\nu)$, $F=1-\mu/r^2+Q^2/r^4-r^2/2$, $\zeta=r^{3/2}\psi_u$ and $\theta=r^{3/2}\psi_v$. At each cone integrate

$$
(\log k)_u=\frac{\zeta^2}{3r^2\nu},\qquad
\theta_u=-\frac{3kF\zeta}{2r}.
$$

Along each outgoing ray advance $r_v=kF$, $(\log(-\nu))_v=k F_{,r}|_\mu$, $\zeta_v=-3\nu\theta/(2r)$ and $\mu_v=\theta^2/(3k)$. The corner cone starts in exact inner electrovac. Composite Simpson integrals and RK4 use the prescribed initial-slice values on newly entering rays. The exterior supplies the segment $u=\sqrt{0.3}$. Its transverse partner exchanges the null derivatives of radius and exchanges and negates those of the scalar. The independent interior evolution computes the center velocity as $(r_u+r_v)/\Omega$ and separately integrates the timelike acceleration.

For $H=\log\Omega^2$ the unused equation is $H_{uv}=\Omega^2 C/2-\zeta\theta/r^3$, with $C=1/2+3\mu/r^4-10Q^2/r^6$. Evaluate $H_v=(\log k)_v+kF_{,r}|_\mu$ by a directional difference of the reconstructed lapse and a numerical spatial derivative. Divide the residual by $\nu$ and convert the incoming derivative to the #376 advanced-time normalization. Maxima below exclude two exterior endpoint nodes on each side. The analytic vacuum patch satisfies the equation exactly. Different meshes sample the peak differently, so convergence within each solver is the relevant comparison. The radius constraint also checks $r-r_e=\int\nu\,du$ separately.

## Matched events and refinement

The control is the archived #376 cold cone at the same central proper time. It gave an exterior residual of 1.04e6 at 1.12. Density below counts steps per unit logical label. The transmitted mass rate uses that same fixed logical label on all five grids.

| Density | Exterior max residual | Interior max residual | Transmitted mass rate | Center velocity |
|---:|---:|---:|---:|---:|
| 64 | 313.5 | 0.01540 | 2.123879e−13 | −0.00249732670 |
| 128 | 20.67 | 0.007661 | 2.121917e−13 | −0.00249727535 |
| 256 | 1.306 | 0.003821 | 2.121492e−13 | −0.00249726251 |
| 512 | 0.08007 | 0.001910 | 2.121386e−13 | −0.00249725929 |
| 1024 | 0.005152 | 0.000955 | 2.121361e−13 | −0.00249725849 |

At 1.12 the finest exterior mass gained along the outgoing extraction ray is 1.33968675771e−8. Integrating the incoming constraint from the exterior gives 1.33968675719e−8. The center radius is 0.6298708482 and the independent velocity integral gives −0.00249725906. Moving both extraction rays 20% closer to the initial bifurcation changes the density-256 center velocity by 4.91e−10. The vacuum control at density 256 agrees with the exact timelike orbit at the sampled clocks to 3.55e−9 in radius and 4.78e−9 in velocity.

At 1.13 the finest center velocity remains negative but the exterior residual reaches 3.34. The finite label cutoff is $p=8$, at central proper time 1.13146 on the finest run. All supplied cosmological labels lie strictly before $V_c=0$. The equations here use $\nu<0$, so crossing a zero of the incoming expansion would require a patch that remains regular there. The test establishes contraction at 1.12 and supplies finite characteristic data for that interval. The fate of the loaded neck at the vacuum turnaround clock 1.561023 remains open.

## Replay

The gzipped CSV contains the radius, mass, metric and both scalar and radius gradients in the declared labels. Its right and left columns are the two intersecting segments. On the left the radius, mass and lapse equal the right-hand values. The following commands rebuild the complete archive or replay the published pair alone.

~~~sh
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.gravity.kruskal_shell_probe --workers 4
OPENBLAS_NUM_THREADS=1 python -m experiments.closure_ledger.gravity.kruskal_shell_probe --replay-segments
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -p 'test_kruskal_shell.py'
~~~
