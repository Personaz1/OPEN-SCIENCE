# E10 — Multikernel bounds on positive gravitational response spectra
2026-12-14. Base revision 3c1d5d590d9fc111630e3dc3a8c0bc57cf20d43d.
Status: conditional mathematical result with exact-arithmetic computational certificate for synthetic inputs; no scientific novelty or observational claim.

## 1. Generalized moment formulation
Keep the static linear attractive positive Yukawa spectral measure dnu of E09, normalized to the long-range Newtonian coefficient G. For M of positive source mass outside radius R, the maximal isotropic tidal coefficient is bounded by GM/(3R^3) times the objective J=integral x^2 exp(-x) dnu, x=mu R. Ideal mass at R in a uniform shell attains the geometry part of this bound. This ignores material density, backreaction and supporting stress.

Suppose m point-source relative force upper bounds integral K_i(x)dnu<=epsilon_i are known at radii r_i=a_i R, where K_i=(1+a_i*x) exp(-a_i*x). Assume all epsilon_i>0 and the smallest radius a_0 satisfies 0<a_0<1. Set dw=K_0 dnu, g_i=K_i/K_0, H=x^2 exp(-x)/K_0. Then w is a finite nonnegative measure with mass<=epsilon_0. Other constraints are integral g_i dw<=epsilon_i and the objective is integral H dw. All g_i are continuous and bounded, with g_i decreasing for a_i>a_0 since d(log K_a)/dx=-a^2*x/(1+a*x), whose magnitude increases with a. H tends to zero at infinity. Equal-radius constraints can be combined using the smallest epsilon.

Weak duality: for any nonnegative y_i satisfying
    H(x)<= y_0 + sum_{i>0} y_i*g_i(x)   for every x>=0,
one has J<=sum_i y_i epsilon_i. This pointwise certificate applies to discrete, continuous, mixed and even infinite-total-weight dnu with finite calibration moments. It also works for more general known experiment kernels if the pointwise inequality is checked and the moments exist; sign-changing kernels and correlated errors require a different compactness/likelihood analysis.

For these point-force kernels, the normalized measure problem has no duality gap. Compactify [0,infinity] by including the limits of H and g_i. The set of attainable (remaining moments, objective) for w of mass<=epsilon_0 is epsilon_0 times the compact convex hull of {0,(g_1(x),...,g_(m-1)(x),H(x))}. An atom at infinity contributes zero objective and nonnegative moments, so may be discarded, leaving a feasible optimum on the original half-line. The zero measure satisfies all inequalities strictly because all epsilons are positive; standard finite-dimensional convex separation (equivalently Slater duality of this compact convex moment image) yields nonnegative optimal multipliers for the remaining constraints. Maximizing the resulting Lagrangian over measures of mass<=epsilon_0 gives y_0=max(0,sup_x[H-sum y_i*g_i]), yielding the stated dual. Caratheodory's theorem gives an optimal representative with at most m+1 atoms (counting the zero vertex if used). No need to posit a single mediator. This is an application of established generalized moment theory, not a new duality theorem.

Redundancy: since g_i<=1 for a_i>=a_0, any constraint epsilon_i>=epsilon_0 is redundant. A weaker sufficient test is whether the E09 one-atom optimum already satisfies all other constraints; if it does, E09 remains sharp. A grid LP over point masses gives a feasible lower bound, but its dual values alone are NOT a continuum upper bound. To certify the latter, enclose H above and each g_i below on each interval, and bound the tail analytically. Nonnegative coefficients make this sufficient. This can be implemented with exact integer interval arithmetic for rational radii.

## 2. Synthetic benchmark, not experimental data
Choose a_0=1/4, a_1=3/4, normalize epsilon_0=1, epsilon_1=3/10. Physical small tolerances can be represented by scaling both epsilons by the same factor. Then
    H=x^2 exp(-3x/4)/(1+x/4),
    g_1=(1+3x/4)exp(-x/2)/(1+x/4).
A SciPy HiGHS grid LP on [0,40], step .01, estimated J=0.4338381297853542 with multipliers y_0=.08525866 and y_1=1.16193158. These floating-point values only guided the choice of a conservative rational certificate:
    y_0=854/10000, y_1=1162/1000.
The Python standard-library verifier verify_e10.py proves H<=y_0+y_1*g_1 over the entire half-line with exact Fraction and integer operations. Alternating Taylor sums bracket the two exponential step factors; outward fixed-point rounding preserves valid enclosures at every node. On each interval [l,r], use H<=r^2 exp(-3l/4)/(1+l/4) and g_1>=g_1(r), with the correct directed enclosures. There are 200000 intervals on [0,20] at spacing .0001. For x>=20, H<=4x exp(-3x/4)<=80 exp(-15)<y_0, also checked with integer arithmetic. This proves J<=.434 exactly. For a lower bound, take w of mass one at x=3.764: directed bounds verify g_1<=.3 and H>=.4337. Thus
    .4337 <= sup J <= .4340.
The certified width is .0003 (about .069% of the upper bound). The floating grid estimate is within the interval. Independently using the closed-form E09 optima gives single-constraint values .5996950668521168 and .452626828393922 respectively; the joint certified upper bound is about 4.12% tighter than even the better individual bound. These individual comparisons are floating evaluations of analytical expressions, not exact interval certificates. For actual inputs all dimensions and normalization factors must be restored.

Executed verify_e10.py in the isolated container:
    200000 exact interval checks passed; tail certified
    atomic g upper: 0.299941492162022 H lower: 0.4337708582292757
    certified joint bracket: 0.4337 0.434
No dependencies beyond Python standard library. The certificate is computationally checked, not a Lean/Coq formalization. No paid resources or user's machine used.

## 3. Literature and empirical blocker
Generalized moment geometry is established: Winkler (1988), https://doi.org/10.1287/moor.13.4.581; Pinelis, https://arxiv.org/abs/1204.0249 (abstracts checked). A recent mathematical lead is https://arxiv.org/abs/2606.21391 (abstract only; not used in proof). Eot-Wash official experimental overview https://www.npl.washington.edu/eotwash/inverse-square-law and results https://www.npl.washington.edu/eotwash/results were inspected at search-result level. Real torsion-balance data constrain geometry-dependent torques, not the ideal point-source force at a single radius. Published single-Yukawa exclusion curves do not by themselves establish a simultaneous confidence region for an arbitrary positive spectral measure, especially when responses change sign or fitted nuisance parameters correlate. No real data were fitted. Do not claim a new laboratory bound.

## 4. Next
Obtain actual force/torque residual data and corresponding experimental response kernels with covariance or a documented conservative simultaneous confidence region. For sign-changing kernels normalize by a demonstrably positive dominating kernel, if available, and model both signs of residual constraints; otherwise explicitly test for unbounded spectral directions. Investigate calibration-independent differential measurements, because the fitted Newton coefficient may absorb long-range spectral components. Until experimental inputs are recovered, prioritize this blocker over generating more toy optimization results. E10 is a mathematical tool, not a quantum gravity theory or a gravity-control mechanism. No independent peer review or scientific priority determination.
