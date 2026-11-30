# Scalar decay at the fixed exterior sphere

Ledger label `EXPLORATORY_FIXED_SPHERE_DECAY`. This exploratory follow-up to #379 uses the #373 standing shell at a load of 0.005 of the electrovac mass gap. The original archive kept the two null derivatives on the *moving* extraction ray. To measure the scalar derivative at fixed areal radius we repeated the exterior evolution with a passive observation of the scalar at the clock sphere. The exterior end times are the same as in #379.

## Observable and fits

At the sphere defined by $R^2=b+0.18(b-a)$ the ingoing clock reads $v_R=T$. In the notation of #379 the measurement is

$$
D_R(T)=\left.\partial_T\psi\right|_R
       =\left.N(X+w\Phi)\right|_R .
$$

The observer interpolates the coordinate-time derivative to the same physical radius on every grid. Subtracting the constant scalar mode is unnecessary because its derivative vanishes. All fits use equally spaced time samples and ordinary least squares on $\ln|D_R|$. The fitted $\alpha$ is the negative slope. We normalize it by the initial reference $\kappa_-$ in the same exterior clock convention. Each row uses a common time window across resolutions. The 99% markers use the incoming cone's originating sphere time from the parent 1,536-cell run. The exterior simulation continues beyond those markers on both geometries. As a reproduction check, the new 1,536-cell ray histories agree with the original archives at every common sample. The maximum absolute differences in ray mass are $6.7\times10^{-19}$ warm and $7.0\times10^{-23}$ cold (rounded upward).

![Log scalar amplitude and rolling fits at the warm and cold fixed spheres](../experiments/closure_ledger/runs/20261129_fixed_tube_tail/fixed_sphere_decay.png)

The vertical dotted line marks the 99% cone's sphere reading. The two black lines show the fits immediately before and after that reading. Each point in the lower panels fits the preceding 10% of that reading. The horizontal references are $1/2$ and $1$. A signed zero in the early pulse can create a sharp dip on a log plot. The tabulated late intervals have no sign changes.

| Neck | Exterior cells | Fixed-sphere interval | Effective $\alpha$ | Effective $\beta$ | $R^2$ |
|---|---:|---:|---:|---:|---:|
| Warm | 1,536 | 94.44–116.24 | 0.0441992 | 1.23257 | 0.999164 |
| Warm | 1,536 | 116.24–145.30 | 0.0376483 | 1.04988 | 0.999776 |
| Warm | 1,536 | 145.30–165.00 | 0.0351933 | 0.98142 | 0.999981 |
| Cold | 3,072 | 517.39–636.79 | 0.0076464 | 1.17911 | 0.999701 |
| Cold | 3,072 | 636.79–795.99 | 0.0068950 | 1.06326 | 0.999906 |
| Cold | 3,072 | 795.99–880.00 | 0.0066194 | 1.02075 | 0.999995 |

The cold final-window exponent changes by 0.00002 from 1,536 to 3,072 cells. Moving the same fine-grid fit from the last fifth before the checkpoint to the post-checkpoint interval changes it by 0.0425. An exponential approximates each late interval well. The window dependence leaves the asymptotic spectral gap unresolved.

The post-checkpoint scalar amplitude falls by 0.694 e-folds warm and 0.556 e-folds cold. A high $R^2$ over this interval provides limited leverage for distinguishing a single quasinormal mode from a sum of decays.

## Where the cold mass changes

The standing-shell exterior produces two intersecting null segments by reflection. At each exterior resolution we replay those same data at null spacings 0.16, 0.32 and 0.64 in both interior directions. The coarser replays decimate the same sampled ray. Across exterior grids the RK time step follows the original CFL prescription. Varying the exterior thus tests the full exterior discretization, including its time step and the representation of the shell.

| Exterior cells | Ray spacing | Center mass at 75% | Center mass at 99% | Loaded $U$ at 99% | Loaded minus vacuum $U$ |
|---:|---:|---:|---:|---:|---:|---:|
| 768 | 0.16 | 2.58988606e-08 | 2.58991555e-08 | -1.005193259e-04 | +6.932206e-07 |
| 768 | 0.32 | 2.58988611e-08 | 2.58991561e-08 | -1.005189182e-04 | +6.936283e-07 |
| 768 | 0.64 | 2.58988578e-08 | 2.58991529e-08 | -1.005172923e-04 | +6.952542e-07 |
| 1,536 | 0.16 | 2.67636483e-08 | 2.67639845e-08 | -1.004218459e-04 | +7.907006e-07 |
| 1,536 | 0.32 | 2.67636490e-08 | 2.67639852e-08 | -1.004214396e-04 | +7.911069e-07 |
| 1,536 | 0.64 | 2.67636436e-08 | 2.67639798e-08 | -1.004198187e-04 | +7.927278e-07 |
| 3,072 | 0.16 | 2.68178396e-08 | 2.68181766e-08 | -1.004102599e-04 | +8.022866e-07 |
| 3,072 | 0.32 | 2.68178400e-08 | 2.68181769e-08 | -1.004098524e-04 | +8.026941e-07 |
| 3,072 | 0.64 | 2.68178368e-08 | 2.68181738e-08 | -1.004082314e-04 | +8.043151e-07 |

At matched ray spacing 0.32, the successive changes in center mass are 3.231% and 0.202% of the finer value. On the 3,072-cell exterior, a fourfold change in interior spacing changes the 99% mass by 0.000010%. At 75% of the turnaround clock the 3,072-cell center already has 99.99874% of its 99% gain. The 1,536-to-3,072 grid difference there is 99.999% of the difference at 99%. This locates the dominant mass discrepancy in the earlier exterior feed.

At the cold checkpoint, exact electrovac $U=-1.0121254652e-04$. The loaded correction at common spacing changes by 1.44% on the last exterior refinement. The finest interior replay gives +8.02287e-07, against the leading-order #375 prediction of +8.027e−7. The center is still contracting. Finite-grid differences measure sensitivity and do not bound the full continuum error.

Using the three archived values at common spacing 0.32, the ratio of successive center-mass differences is 15.9587. A single-power Richardson estimate gives $2.6821800\times10^{-8}$, compared with the directly computed $2.6818177\times10^{-8}$ on the fine grid. The analogous ratio for the velocity correction is 8.4126 and gives $+8.04257\times10^{-7}$. The mass extrapolation uses the actual archived differences. It corrects the $2.68185\times10^{-8}$ extrapolation quoted in review. Three resolutions cannot independently certify the assumed single power.

The maximum exterior mass-constraint defect on the final cold slice falls from about $1.00\times10^{-10}$ in the parent 1,536-cell run to $6.59\times10^{-12}$ at 3,072 cells.

## What the exponent can decide

If the transmitted late-time derivative obeys the same decay in an advanced coordinate $v$ and the regular inner coordinate satisfies $|V|\propto e^{-\kappa_- v}$, then the change of variables gives

$$
\int |\partial_V\psi|^2\,dV
\;\propto\;\int e^{(\kappa_--2\alpha)v}\,dv .
$$

This is the local square-integrability test. It gives the familiar threshold $\beta=1/2$ and an integrand that approaches a constant at equality for a pure exponential. Pointwise $|\partial_V\psi|$ instead scales as $e^{(\kappa_--\alpha)v}$. The fixed sphere lies outside the event horizon. Transport of its tail to the Cauchy horizon and nonlinear control of the metric are further hypotheses. These data decide neither bounded tidal curvature nor extendibility, mass inflation at infinite advanced time, or a turnaround of the loaded neck. Background on the spectral-gap comparison and on characteristic nonlinear mass bounds is available in [Cardoso et al.](https://arxiv.org/abs/1711.10502) and [Costa et al.](https://arxiv.org/abs/1707.08975).

## Reproduce

From the repository root, the following commands regenerate the signed fixed-sphere and outgoing-ray CSVs, the mass replays, window fits, and figure. The analysis JSON includes both integrated mass paths, all six fit windows, sign changes, and log residuals.

~~~sh
export OPENBLAS_NUM_THREADS=1
for cells in 768 1536; do
    python -m experiments.closure_ledger.gravity.fixed_tube_tail 0.05 "$cells"
done
for cells in 768 1536 3072; do
    python -m experiments.closure_ledger.gravity.fixed_tube_tail 0.01 "$cells"
done
python -m experiments.closure_ledger.gravity.fixed_tube_tail_analysis --workers 4
MPLBACKEND=Agg python -m experiments.closure_ledger.gravity.plot_fixed_tube_tail
python -m unittest discover -s tests -p 'test_fixed_tube*.py'
~~~

The archive contains all five fixed-sphere series and their five corresponding outgoing-ray traces. They are numeric CSV tables, with gzip compression on some files. The replay reader accepts both formats. The plain-text versions retain every original sample and round-trip to identical binary64 values.
