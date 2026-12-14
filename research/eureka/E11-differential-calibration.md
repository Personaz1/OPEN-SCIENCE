# E11 — Sharp differential calibration bound for positive gravitational spectra
2026-12-14. Base: 622e99a28583c2fe936931d1387e46ff7313fd62.
Status: conditional analytic deduction and numerical cross-check; partial reproduction of published summary statistics. No new empirical exclusion or established novelty.

## Model and calibration
Keep the static linear attractive positive Yukawa spectrum of E09-E10, with the bare Newton coefficient G>0 and nonnegative measure dnu(mu). For a point source M define the apparent Newton coefficient A(r)=r^2 |acceleration(r)|/M = G[1+ integral (1+mu*r) exp(-mu*r) dnu]. Assume finite forces at the two calibration radii r0=a R and R with 0<a<1. Set x=mu R, K_a(x)=(1+a*x) exp(-a*x), and denote the measured A(R)>0 by G_eff. The observed one-sided differential bound is
    A(a R)/A(R)-1 <= epsilon, epsilon>=0.
The model predicts that the difference is nonnegative. This must be an actual point-force ratio with nuisance effects removed; the Eot-Wash closest surface separation is not this observable.

Define a probability measure p = (G/G_eff)[delta_0 + K_1 dnu] in x-space. Its normalization follows exactly from A(R)=G_eff; the delta_0 is the massless Newton term, and any extra zero-mass atom may be absorbed into it. No independent absolute value of bare G is required. Then
    E_p[L_a] <= epsilon,
    L_a(x) = K_a(x)/K_1(x)-1 = exp((1-a)x)(1+a*x)/(1+x)-1.
For positive source mass M supported at distances at least R from the target point, the E07 trace identity and monotonicity of exp(-mu*r)/r yield
    tr(Delta T)/3 <= G_eff M/(3 R^3) E_p[H],
    H(x)=x^2/(1+x).
The geometry bound is attained by placing the mass at R in a uniform ideal shell. It concerns the isotropic part of the additional tidal tensor in a static weak-field model, not the complete acceleration or tensor.

## Exact nonlinear bound
For x>0:
    H'(x)=x(x+2)/(1+x)^2,
    L_a'(x)=(1-a) exp((1-a)x) x(1+a+a*x)/(1+x)^2 > 0.
L_a increases continuously from 0 to infinity. Hence f(l)=H(L_a^{-1}(l)) is defined on l>=0, is increasing and continuous, and its derivative is
    H'/L_a' = (x+2) exp(-(1-a)x)/[(1-a)(1+a+a*x)].
The x derivative of its logarithm is
    (1-a)[1/((x+2)(1+a+a*x))-1] < 0.
Thus f is strictly concave, including its continuous extension at zero. Its right derivative at zero is 2/(1-a^2). Jensen's inequality, with finite expectation of L_a (which also bounds the expectation of H by the tangent), gives
    tr(Delta T)/3 <= G_eff M/(3R^3) f(epsilon)
                  <= 2 G_eff M epsilon/[3 R^3(1-a^2)].
Equivalently f(epsilon)=x_epsilon^2/(1+x_epsilon), where x_epsilon is the unique nonnegative solution of L_a(x_epsilon)=epsilon.
For epsilon>0, the second inequality is strict. An independent proof of the linear bound follows from
    K_a-K_1 = x^2 integral_a^1 s exp(-s*x) ds,
so x^2 exp(-x)/(K_a-K_1) <= 2/(1-a^2).

## Sharpness and scope
If G/G_eff is allowed to approach zero, the nonlinear bound is the supremum at fixed epsilon and G_eff: take p=p0 delta_0+(1-p0)delta_{x_*}, where L_a(x_*)=epsilon/(1-p0) and p0>0 tends to zero. This corresponds to a positive bare Newton coefficient and a single nonnegative extra atom, with weight (1-p0)/(p0*K_1(x_*)). In the limit Jensen is saturated. For strictly positive prescribed G/G_eff, the exact sharper bound in this class is (1-p0) f(epsilon/(1-p0)); apply Jensen to the remaining probability distribution after removing the known Newton atom. If G/G_eff has a measured positive lower bound, use that bound on p0 (the expression decreases with p0 by concavity). At p0=1 the additional measure vanishes; if epsilon=0 only massless components remain and the trace vanishes. The near-extremal construction is not necessarily physically admissible given independent long-distance measurements of gravity, finite source densities, or other constraints. The theorem does not cover sign-indefinite spectral response, nonlinear screening, arbitrary relativistic theories or apparatus torque kernels.

## Numerical cross-check
Actual isolated-container run of verify_e11.py (NumPy, SciPy), seed 20261214: 6000 random finite probability measures at six radius ratios, each containing a Newton atom; all satisfied both nonlinear and linear inequalities. Maximum objective/nonlinear bound ratio 0.9954554726758683. 24 near-extremal synthetic spectra with p0=1e-8 passed relative tolerance 1e-7. 100 independent quadratures of the kernel difference gave maximum relative discrepancy 2.1094237467877974e-15. These numerical tests are not experimental data, formal proofs, or novelty evidence.

For a=.5 the dimensionless f(epsilon):
| epsilon | nonlinear bound | linear bound |
|---:|---:|---:|
| .0001 | .000265693885321678 | .000266666666666667 |
| .01 | .0256503542872353 | .0266666666666667 |
| .1 | .231918030683971 | .266666666666667 |
| 1 | 1.54293277210269 | 2.66666666666667 |
At epsilon=.01, the nonlinear upper bound is about 3.81 percent tighter. All values are illustrative; no real epsilon is assigned.

## Primary experimental audit
Lee et al., PRL 124, 101101 (13 March 2020), https://doi.org/10.1103/PhysRevLett.124.101101 ; https://arxiv.org/pdf/2002.11761. Primary PDF text and pages 3 and 4 (one-indexed) visually inspected. Report: 95 measurements of three torque harmonics; 17 experimental parameters of which five were floated with penalty terms; separation uncertainty enters the denominator through the predicted torque derivative; Newtonian chi-square=275.0, degrees of freedom=285, published p=.654. Recomputed scipy.stats.chi2.sf(275.,285)=.6538902311984716 (rounded publication inputs), reproducing p=.654. Tested 66 single-Yukawa ranges from 5 micrometers to 9 mm, with nuisance parameters allowed to vary. Gravitational-strength single-Yukawa range constrained below 38.6 micrometers at stated 95% confidence. Do not equate any of these with a simultaneous positive-spectrum constraint. The experiment uses extended patterned bodies and calibrated harmonic torques, not point-force ratios.
Dissertation: https://hdl.handle.net/1773/45542 ; official group index https://www.npl.washington.edu/eotwash/inverse-square-law ; https://digital.lib.washington.edu/bitstreams/6013936a-da00-42b7-ba0a-4dff0cb05bf8/download#page=2 . Indexed record located, full PDF retrieval failed in this iteration. APS supplemental URL https://journals.aps.org/prl/supplemental/10.1103/PhysRevLett.124.101101 also failed to open. No full torque table transcribed, no covariance reconstructed, and no fit reproduced beyond the p-value. Earlier interrupted E11 draft's eight-row confidence-level comparison is not independently verified here and is not used. No new experimental bound.

## Decision
Do not spend further iterations on hypothetical point-force data. Retrieve the actual supplemental torque table and Fourier-Bessel geometry inputs, then reconstruct a simultaneous likelihood or rigorously justified conservative confidence set including calibration nuisance parameters. If inaccessible, report the empirical blocker and switch to experiments with public response data. The mathematical bound removes one calibration assumption, not the empirical blocker. No independent peer review or scientific priority determination. No paid resources or user's machine used.
