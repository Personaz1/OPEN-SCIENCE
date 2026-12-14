# E00 audit and E03 extension — sharp compactness-constrained scalar excursion
2026-12-14. Base revision 9f51253b7a27f357db97c1b736f4d89d5f64850f.
Status: internal AI-assisted reproduction and conditional analytical result. No independent human review or scientific novelty claim.

## Audit
All three original Python scripts were transcribed from the fetched GitHub files to an isolated execution environment; git hash-object matched their respective blobs exactly: 0d79204db654404b7c3b70d9e6df616ad9a3dc41, b549f77624fb006159ba57d4fdcb2c412c8449f8, a0dc7b2ff25e9f8ab67fe96a8147d9fb5c211580. E01: 10000 samples, maximum eigenvalue discrepancy 1.1934897514720433e-15. E02 and E03: three tests each, all passed. Earlier interrupted report's additional 100-profile experiment is not relied on here.

E01: conjugation by exp(i phi ZZ/4) transforms XI to c XI-q YZ, IX to c IX-q ZY, with c=cos(phi/2), q=sin(phi/2). Partial transpose flips the second Y. In the XX=s block the remaining two Pauli terms anticommute. This reproduces the four eigenvalues (1+s ab +/- sqrt(a^2+b^2+2s ab cos(phi)))/4. The positive sector is nonnegative since a+b<=1+ab. Squaring the s=-1 negativity threshold gives the E01 inequality. The time-window condition follows from sin and sinh bounds and the small-time limit. No generic gravitational mediator conclusion.
E02: weighted Cauchy-Schwarz for radial gradients gives integral r^2 psi'^2 dr >= Delta psi^2/(1/R-1/B); nonnegative angular energy cannot lower this. The harmonic radial interpolant attains it. SI factor c^4/G has dimensions of force. The example is 7.218733150980791e46 J, not a relativistic ADM energy.
E03: the Hamiltonian constraint implies m'=r^2(1-u)psi'^2/4, hence u'=k^2(1-u)/2-u with x=log(r/R). Positivity of 1-u follows from the integrating factor; u>=0. Integrating k^2/2=(u'+u)/(1-u) and applying Cauchy-Schwarz reproduces E03. The regular static source-free obstruction follows from integrating the lapse-weighted scalar equation with vanishing boundary terms. No dynamical stability result.

## Sharp bound (conditional)
Keep exactly the Einstein-frame assumptions of E03: free canonical scalar, spherical time-symmetric initial data, flat interior, no matter/potential, x in [0,L], u(0)=0. Impose 0<=u<=U<1. Set y=-ln(1-u), Y=-ln(1-U), f(y)=exp(y)-1. Then
y'=k^2/2-f(y).
For U>0, define K0=sqrt(2 f(Y)). For any K>=K0 set
s(y)=sqrt(K^2-2 f(y)), lambda(y)=1/(K+s(y)).
Completing a square gives |k| <= lambda k^2/2+1/(2 lambda).
Because lambda f+1/(2 lambda)=K, this is |k|<=lambda(y)y'+K.
Integrating and using y(L)<=Y and lambda>0 yields
|Delta psi| <= K L + integral_0^Y dy/(K+sqrt(K^2-2 f(y))).
This holds for nonmonotone as well as monotone profiles. It is an upper bound on the allowed field contrast at prescribed maximum compactness.

Equality is attained in the relaxed class of bounded piecewise continuous controls: choose constant sign k=K+s(y), so y'=(K+s)s. The transit time is
T(K)=integral_0^Y dy/[(K+s)s].
T is finite at K0 (integrable square-root endpoint), strictly decreasing for K>K0, and tends to zero as K tends to infinity. If L<T(K0), choose the unique K>K0 with T(K)=L. Otherwise choose K=K0, reach Y at T(K0), and stay there using k=K0 (y'=0). In both cases the integrated inequality is saturated. Hence the indicated bound is the exact maximum contrast in this relaxed class. U=0 separately forces k=0. Smooth controls supported in the shell can approach the relaxed optimum: scale k down slightly to gain strict slack in u by scalar ODE comparison, smooth/cut off the endpoints, and use continuous dependence on k^2 in L1. The endpoint jumps in the relaxed extremizer are not smooth initial data; the result is a supremum for the smooth class.

For numerical evaluation change variable to s:
T=int_{sY}^K h(s) ds, J=int_{sY}^K s h(s) ds,
h(s)=1/[(K+s)(1+(K-s)(K+s)/2)],
sY=sqrt((K-K0)(K+K0)).
Maximum excursion=K L+J.

## Reproduction code (Python, SciPy)
```python
from math import sqrt, log
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

def integrals(U,K):
    K0=sqrt(2*U/(1-U))
    z=sqrt(max(0,(K-K0)*(K+K0)))
    def h(s): return 1/((K+s)*(1+(K-s)*(K+s)/2))
    return quad(h,z,K,epsabs=1e-12)[0],quad(lambda s:s*h(s),z,K,epsabs=1e-12)[0]

def limit(U,L):
    if U==0:return 0,0,0
    K=sqrt(2*U/(1-U))
    if integrals(U,K)[0]>L:
        hi=2*K
        while integrals(U,hi)[0]>L:hi*=2
        K=brentq(lambda K:integrals(U,K)[0]-L,K,hi,xtol=1e-13)
    T,J=integrals(U,K)
    return K*L+J,K,T

L=log(2); d=log(1000)/2
U=brentq(lambda U:limit(U,L)[0]-d,1e-8,.9999,xtol=1e-14)
print(U,limit(U,L))

def simulate(U,L):
    D,K,T=limit(U,L)
    def f(x,z):
        s=z[0]; return [-(K+s)*(1+(K-s)*(K+s)/2), K+s]
    z=solve_ivp(f,[0,T],[K,0],rtol=1e-12,atol=1e-14).y[:,-1]
    K0=sqrt(2*U/(1-U))
    expected=sqrt(max(0,(K-K0)*(K+K0)))
    actual_U=1-1/(1+(K*K-z[0]**2)/2)
    actual_D=z[1]+K*max(0,L-T)
    assert abs(z[0]-expected)<1e-8*max(1,expected)
    assert abs(actual_U-U)<1e-8
    assert abs(actual_D-D)<1e-8

for U0 in [.01,.1,.5,.9,.99]:
    for L0 in [.001,.03,.3,1,3]:simulate(U0,L0)
simulate(U,L)
```
Executed: 25 parameter pairs plus example passed. Initial absolute-tolerance check failed at U=.99,L=.001; corrected cancellation in sY, tightened integration tolerance and used scale-aware error for s. The physical U and D checks remain absolute.

Example: alpha=1, q=.001, B/R=2 requires |Delta psi|=3.45387763949. Minimum possible maximum compactness in relaxed class is 0.9118519993477685 (previous necessary estimate 0.9008038377587424; constant-k example 0.9253696417211373). K=4.54852872864769; T=0.10778611913904831. This is a sharp initial-slice obstruction, not a universal bound on gravity control or a proof of collapse. No static apparatus, observed effect, quantum gravity result or novelty established.

## Literature and open work
- Alberto Nicolis, On Super-Planckian Fields at Sub-Planckian Energies (2008), https://arxiv.org/abs/0802.3923 — related gravitational backreaction and excursion bounds, direct priority comparison pending.
- Aidan Herderschee and Aron C. Wall, Bounding field excursions along null geodesics with applications to cosmology (JHEP, 2026-03-03), https://doi.org/10.1007/JHEP03(2026)025 — related bound along null geodesics from Raychaudhuri; different assumptions. Publisher abstract verified, detailed comparison pending.
- Chandrasekaran https://arxiv.org/abs/2611.34924, primary abstract/revision history verified: latest v4 dated 2026-12-09; supersedes date in intake. Mogni https://arxiv.org/abs/2611.40520, primary abstract verified, 2026-11-30: challenges continuum and finite-dimensional claims. Neither adjudicated; compare current v4 to criticism before adopting.
- Full audit of earlier bibliography and recent mathematical claims remains open. Do not treat unreviewed sources as confirmed results.

Next question: investigate dynamical fate of the extremizing and smoothed initial profiles under spherical Einstein-scalar evolution, using established characteristic or polar-areal numerical methods; distinguish initial compactness from formation of trapped surfaces. First compare with published field-excursion and scalar-collapse results and reproduce a known benchmark. No paid resources used.
