# E09 — Positive spectral responses: a sharp force-to-tide inequality
2026-12-14. Base revision 56ddb6414c1b9f86b759b9becf7a97f711c81670.
Status: conditional analytical result, numerical checks executed, no peer review or established novelty.

## 1. Scope and literature
Glaviano, Asymptotically safe gravitational form factors from the proper-time flow equation, Phys. Rev. D 114, 105017 (17 Nov 2026), DOI 10.1103/s1x9-ct53, https://arxiv.org/abs/2605.29159: the curvature-quadratic proper-time RG truncation recovers IR logarithms and obtains UV power-law decay of renormalized form factors. The companion preprint https://arxiv.org/abs/2606.13098 treats the background graviton propagator and discusses nonpositive spectral density and pole structure in its approximation. Primary abstract and accessible equation-level text inspected, not independently replicated. Absence of extra real wrong-sign poles is not by itself a general proof of interacting unitarity, causality or a physical source response.
Briscese et al., JHEP 08 (2024) 204, https://doi.org/10.1007/JHEP08(2024)204 distinguish generalized nonlocal spectral representations from standard local ones. Fehre et al., PRL 130 (2023) 081501, https://doi.org/10.1103/PhysRevLett.130.081501 and Pawlowski et al., Phys. Lett. B 880 (2026) 140844, https://doi.org/10.1016/j.physletb.2026.140844 investigate Lorentzian spectral functions. Assant et al. https://arxiv.org/abs/2606.19321 is a further 2026 lead. These do not imply that a dressed gauge-dependent graviton propagator alone equals the measured static interaction. The following mathematical bound is for an explicitly assumed *positive source-to-source static response*. No claim is made that every cited theory satisfies it.

## 2. Positive spectral class and sharp inequality
Assume a static linear response of universal nonrelativistic test bodies, with potential per unit test mass
    Phi(r) = -GM/r [1 + integral_(0,infty) exp(-mu*r) dnu(mu)]
for a point source. Here dnu is a nonnegative dimensionless measure of inverse range mu (units m^-1); no finite total weight is required. Normalize G to the massless long-range term; absorb any zero-mass atom into G when appropriate. Assume convergence at a calibration distance r0>0. The relative additional *attractive* radial force is
    F(r)=integral (1+mu*r) exp(-mu*r) dnu(mu).
Assume a point-source force constraint F(r0)<=epsilon, with known Newtonian normalization and other forces removed. A real extended-source experiment must be translated into this observable first; a published exclusion curve for one Yukawa mediator is not automatically a simultaneous bound on an arbitrary spectrum.

For an arbitrary positive external source distribution dM(y) of mass M, with r=|y|>=R>r0, E07 and positivity yield
    tr(Delta T)=G integral dM(y)/r integral mu^2 exp(-mu*r) dnu(mu)
    <= G M/R integral mu^2 exp(-mu*R) dnu(mu).
Set a=r0/R, x=mu R. By taking the pointwise ratio of the two kernels and then integrating the positive measure,
    tr(Delta T)/3 <= G M epsilon C(a)/(3 R^3)
where
    C(a) = max_(x>=0) x^2 exp[-(1-a)x]/(1+a*x).
For 0<a<1 the unique positive maximizer solves
    a(1-a)x^2-(2a-1)x-2=0,
so
    x*=[2a-1+sqrt((2a-1)^2+8a(1-a))]/[2a(1-a)].
The derivative of the logarithm has the sign of the negative of that quadratic. The kernel vanishes at both ends; hence this is the global maximum. At a=0 (formal total spectral mass constraint), x*=2, C=4/e^2. The result is sharp in the abstract model: take a one-atom spectral measure at mu=x*/R with weight epsilon*exp(a*x*)/(1+a*x*) and put all source mass at R. A uniform shell gives an isotropic tidal tensor with that mean eigenvalue. Finite densities, realistic support and further experimental bounds can lower the attainable effect. This is not a bound on every eigenvalue or the total tensor including Newtonian gravity.

At a=1 the kernel ratio x^2/(1+x) is unbounded, and for a>1 the exponential makes it worse. A force bound only at or outside the target separation does not bound the trace uniformly in this unrestricted positive-measure model. The same one-atom construction is an explicit counterexample; huge spectral weights may invalidate physical model assumptions, so do not claim a realizable unbounded force gradient. For a approaching 1 from below, C(a) is asymptotic to 1/[e(1-a)] and x* asymptotic to 1/(1-a). Measuring at strictly smaller separations is mathematically essential without extra spectral constraints.

Illustration: R=1 m, r0=.5 m, M=1000 kg, C=.8056179891400768, G=6.67430e-11 SI. With an assumed epsilon=1e-4 (NOT an actual experimental limit) the bound is 1.7923e-12 s^-2. The inequality is independent of the number of mediators or whether the spectrum is discrete or continuous. A real empirical envelope remains to be constructed using experiment-specific linear response kernels and correlated uncertainties.

## 3. UV and EFT consistency
For a standard unsubtracted Euclidean Stieltjes representation D(s)=Z/s+integral d sigma(t)/(s+t), s=q_E^2>0, Z>0 and d sigma>=0, sD(s)>=Z and it is nondecreasing (each s/(s+t) is nondecreasing). Thus D(s)=o(1/s) at large s is impossible under these assumptions. This is an elementary known positivity obstruction, not new quantum gravity. It does NOT disprove gauge-dependent background propagators, generalized nonlocal representations, vertex effects or asymptotic safety. A faster-decaying background propagator cannot be inserted into our positive static response without a separate justification.

Bjerrum-Bohr, Donoghue and Holstein, https://arxiv.org/abs/hep-th/0211072 eq. (44), https://doi.org/10.1103/PhysRevD.67.084033 (erratum noted in publisher record), and the independent on-shell calculation https://doi.org/10.1007/JHEP02(2014)111 establish the leading spinless long-range scattering-potential quantum term with coefficient c_q=41/(10*pi) in the stated matching convention. Restoring SI units, its relative potential correction is c_q*l_P^2/r^2 with l_P=sqrt(hbar G/c^3). Formally, a positive Yukawa continuum dnu=c_q*l_P^2*mu dmu reproduces this r^-2 relative correction, because integral mu exp(-mu*r) dmu=1/r^2. This is a Laplace identity for the asymptotic potential, not a reconstruction of a physical graviton spectrum or a valid all-energy EFT. At 1 m the relative quantum correction is about 3.4e-70; differentiating only the matched static term gives a relative force correction about 1.0e-69. The static Hessian trace divided by 3 for a 1000 kg point source at 1 m is about 4.5e-77 s^-2 within that formal approximation. It is not a gauge-invariant geodesic-deviation prediction; one must include the complete matching and observable definition. The source paper discusses coordinate ambiguity explicitly. No loop-amplitude calculation was independently reproduced in E09. Classical post-Newtonian terms, environmental perturbations, and finite-size effects have not been included in this estimate.

## 4. Executed numerical checks
Executed in isolated container on 2026-12-14 with NumPy and SciPy. 4500 random source/spectrum combinations passed. Nine independent scalar optimizations gave maximum relative discrepancy 1.745270594710746e-13 in C(a); three quadrature checks of the continuum identity and derivatives passed. The random tests are supplementary to the analytical proof, not a test of quantum gravity.
```python
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
from math import sqrt, exp

def optimum(a):
    if a==0: return 2.,4/exp(2)
    x=(2*a-1+sqrt((2*a-1)**2+8*a*(1-a)))/(2*a*(1-a)) if a>=.5 else 4/(sqrt((2*a-1)**2+8*a*(1-a))-(2*a-1))
    return x,x*x*exp(-(1-a)*x)/(1+a*x)

rng=np.random.default_rng(20261214)
worst=0.; error=0.
for a in [0,.01,.1,.25,.5,.75,.9,.99,.999]:
    x,C=optimum(a)
    res=minimize_scalar(lambda t:-t*t*exp(-(1-a)*t)/(1+a*t),bounds=(0,10/(1-a)),method='bounded')
    error=max(error,abs(-res.fun/C-1))
    print(a,x,C)
    for i in range(500):
        mu=np.exp(rng.uniform(-8,8,40)); weights=rng.lognormal(0,2,40)
        radii=rng.uniform(1,5,20); masses=rng.random(20); masses/=masses.sum()
        epsilon=np.sum(weights*(1+a*mu)*np.exp(-a*mu))
        trace=np.sum((masses/radii)[:,None]*(weights*mu**2)[None,:]*np.exp(-radii[:,None]*mu[None,:]))
        assert trace<=epsilon*C*(1+1e-12)
        worst=max(worst,trace/(epsilon*C))
print('4500 ensembles; max ratio',worst,'optimum relative error',error)
for r in [.1,1,10]:
    v=quad(lambda u:2*u*exp(-r*u),0,np.inf)[0]
    f=quad(lambda u:2*u*(1+r*u)*exp(-r*u),0,np.inf)[0]
    t=quad(lambda u:2*u**3*exp(-r*u),0,np.inf)[0]/r
    assert abs(v*r*r/2-1)<1e-10 and abs(f*r*r/6-1)<1e-10 and abs(t*r**5/12-1)<1e-10
print('continuum check 3/3')
```

## 5. Next decision
Generalize to multiple experiment kernels: maximize the desired response over a nonnegative measure subject to all measured constraints, and derive dual certificates giving rigorous upper bounds without arbitrary spectral discretization. Separately, determine whether the static trace null observable is operationally definable in GR including support and noninertial effects. Continue exploring other frameworks only through physical observables rather than reading a background propagator as a force law. No experimental data fitted in E09; full RG flow, quantum loop replication, primary literature priority and independent review remain open. No paid resources or user's machine used.
