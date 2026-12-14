# E08 — From a scalar-tensor RG wedge to a tidal bound
2026-12-14. Base: 186732f1c716c143492004a4a3d57c1988537430.
Status: conditional analytic deduction from a published approximation, numerical cross-check, no novelty claim.

## Source and assumptions
Bonanno and Glaviano, Fifth-Force Constraints from UV-Complete Scalar-Tensor Gravity, PRL 136, 201501 (20 May 2026), DOI 10.1103/q1gq-sgy3, https://arxiv.org/abs/2605.10338 (v2, 3 June 2026; PDF dated 4 June). Read equations 5–11, table I and figure 2. They study a proper-time functional RG truncation with a broken O(N) scalar multiplet and an assumed infrared matching prescription. The numerical data are not openly available (data availability statement). This is not a demonstration that nature has this UV completion. The paper compares to a 2009 experimental compilation, not a new combined likelihood or a verified comprehensive 2026 experimental envelope.
Related sources, abstracts/publisher pages inspected: https://doi.org/10.1140/epjc/s10052-026-15635-x (proper-time functional flow); https://arxiv.org/abs/2601.20820 (broken-phase UV basin); https://doi.org/10.1103/s1x9-ct53 (17 November 2026, momentum-dependent gravitational form factors; not a verification of the fifth-force wedge); https://arxiv.org/abs/2604.11167 (CHRONOS projected sensitivity at 8 m, not a measured exclusion).

## Derivation
Use the article's dimensionless IR variables x=x0, g=g0, f=f1, l4=lambda4, with x,g>0, f>0 and l4>0. Let H=hbar*c/k0 in meters when k0 is expressed as energy. Eq. 11 gives
a=alpha_Y=2*x*g*f^2/(1+6*x*g*f^2), 
mu^2=1/lambda_Y^2=4*x*l4/[H^2*(1+6*x*g*f^2)].
Thus 0<a<1/3 and f^2=a/[2*x*g*(1-3*a)].
The article's eq. 7 for positive large f reads l4,cr=A/f-B/f^2+O(f^-3) with A=8*pi^2/[3*(N-1)*(N-7+sqrt(3*(11+N)))] and B positive for integer 2<=N<16. In particular l4<A/f is a necessary bound for sufficiently large positive f if the stated expansion is valid with finite remainder. We explicitly CONDITION on l4<=A/f; no quantitative onset threshold is known and no conclusion for all finite or negative f is claimed. This does not independently establish a regular RG trajectory or sufficiency of this inequality.
Substituting gives
mu^2 <= C*(1-3*a)^(3/2)/sqrt(a), where C=4*x*A*sqrt(2*x*g)/H^2.
Equivalently a/(1-3*a)^3 <= C^2*lambda_Y^4.
For a<<1 the upper boundary is a approximately C^2*lambda_Y^4. A rigorous looser consequence within the assumed sector is a<=C^2*lambda_Y^4.
Combining with the positive-source trace identity of E07,
tr(T)/3 <= G_* M a mu^2 exp(-mu R)/(3 R)
          <= G_* M C sqrt(a)*(1-3*a)^(3/2)/(3 R).
The last factor has a unique interior maximum at a=1/12 (logarithmic derivative 1/(2a)-9/[2(1-3a)]). Thus
The maximum factor sqrt(1/12)*(3/4)^(3/2)=3/16 exactly. Hence the final bound is
    tr(T)/3 <= G_* M C/(16 R).
This is a loose range-independent upper bound because exp(-mu R)<=1; it is not an achievable engineering design. It bounds only the positive isotropic Yukawa tidal coefficient, not the complete Newtonian acceleration or tidal tensor. G_* is the long-distance tensor coefficient, taken numerically equal to G_N for illustration. If the observational definition of G_N differs, rematch consistently.

## Numbers and sensitivity
Use N=4, x=1, g=1e-56, k0=1 eV (the paper's illustrative IR values), H=1.973269804e-7 m. A=2.3658304261449077, B=2.064608155755339, C=3.437048509558271e-14 m^-2. These are not measurements. For the leading upper envelope:
| lambda_Y (m) | alpha_Y upper bound (numerical) |
|---:|---:|
|0.5|7.38331403566e-29|
|1|1.18133024571e-27|
|1000|1.18133024571e-15|
|1000000|0.00116894558148|
For M=1000 kg, R=1 m, G_*=6.67430e-11 SI, range 0.5 m, E07 yields tr(T)/3 <=8.89215116851e-37 s^-2. E07's illustrative a=.001 estimate was 1.20435770787e-11 s^-2, a factor 1.3544e25 larger. At any range the conditional upper bound is 1.43374330421e-22 s^-2; this remains below Earth's characteristic radial tidal coefficient (~3.08e-6 s^-2) by ~16 orders of magnitude, comparing magnitudes only. The unconstrained upper-envelope maximum of a*mu^2 is 6.44446595542e-15 m^-2 at a=1/12. Actual empirical restrictions can only tighten this envelope where the model applies.
The scaling C^2 is proportional to x^3*g*k0^4*A^2. IR parameter choices matter: if the same physical v and gravitational coupling are held fixed, x=v^2/(2*k0^2) and g proportional to k0^2, so x^3*g*k0^4 is independent of k0 under those matching assumptions. This is an algebraic consistency check, not a proof of matching-scale invariance of the RG flow.

## Reproduction code
Executed in isolated container with NumPy and SciPy. 10000 random positive large-f points satisfying the two-term leading envelope checked. Independent numerical maximization using log(f) reproduces the maximum of a*mu^2 with relative error 3.55e-15. It tests algebra only, not RG dynamics.
```python
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from math import sqrt, pi, exp
N=4; x=1.; g=1e-56; H=1.973269804e-7; G=6.67430e-11
D=N-7+sqrt(3*(11+N))
A=8*pi*pi/(3*(N-1)*D)
B=4*pi*pi*(2+N+2*sqrt(3*(11+N)))/(9*(N-1)*D**2)
C=4*x*A*sqrt(2*x*g)/H**2
peak=3*C/16
for L in [.5,1,1e3,1e6]:
    f=exp(brentq(lambda z:z+np.log1p(6*x*g*exp(2*z))-np.log(4*x*A*L**2/H**2),0,100))
    a=2*x*g*f*f/(1+6*x*g*f*f)
    print(L,a,G*1000*a*exp(-1/L)/(3*L*L))
rng=np.random.default_rng(20261214)
f=np.exp(rng.uniform(np.log(1e8),np.log(1e35),10000))
l4=(A/f-B/f**2)*rng.uniform(.01,1,len(f))
a=2*x*g*f*f/(1+6*x*g*f*f)
mu2=4*x*l4/(H**2*(1+6*x*g*f*f))
assert np.all(a*mu2<=peak*(1+1e-12))
res=minimize_scalar(lambda t:-(2*x*g*exp(2*t)/(1+6*x*g*exp(2*t)))*(4*x*A/exp(t)/(H**2*(1+6*x*g*exp(2*t)))),bounds=(30,80),method='bounded')
assert abs(-res.fun/peak-1)<1e-10
print(peak,G*1000*peak/3, res)
```

## Audit and decision
The asymptotic boundary roughly agrees with the scale and fourth-power slope visible in the paper's Fig. 2; no curve digitization or reproduction of RG trajectories was performed. Table I does not explicitly state N in its caption; its finite-f values must not be used to infer a quantitative asymptotic error at N=4. Higher operators, anomalous dimensions, regulator family, matter sectors, screening, matching and the finite-f basin can change the result. The full empirical envelope remains unverified. No discovery, independent peer review, or evidence of fifth-force detection. The range-independent bound is not applicable outside its explicit positive large-f hypothesis.
Decision: deprioritize engineering a universal Yukawa force under this particular IR matching and UV wedge; compare genuinely different mechanisms rather than infer universal impossibility. Next reproduce a physical low-energy observable of another quantum-gravity framework (e.g. EFT one-loop long-range corrections, with gauge-invariant scattering matching) and investigate whether nonlocal form factors yield anything beyond ordinary effective-field-theory scaling. Full RG replication and comprehensive literature priority audit are still outstanding. No paid resources or user's machine used.
