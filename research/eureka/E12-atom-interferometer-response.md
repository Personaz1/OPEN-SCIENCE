# E12 — Atom-interferometer residual and extended-source response certificate
2026-12-14. Base fd382c026887bdf01d2b47fe052ec0dee7f9fae5.
Status: reproduction of a published aggregate statistic, conditional analytical result, numerical checks of an ideal geometry; no new empirical exclusion or established novelty.

## Data provenance
Panda et al., Measuring gravitational attraction with a lattice atom interferometer, Nature 631, 515–520 (2024-06-26), https://doi.org/10.1038/s41586-024-07561-3. Published abstract, indexed accepted manuscript https://par.nsf.gov/servlets/purl/10525888 and earlier preprint https://arxiv.org/pdf/2310.01344 inspected (including figure 1). The earlier preprint differs in title, authors and coverage of Yukawa bounds; do not silently substitute it for the published version. The experiment uses Cs atoms in an optical lattice and a slotted tungsten cylinder. Preprint methods give height 25.4 mm, outer diameter 25.4 mm, bore diameter 10.0 mm, rectangular slot width 5.7 mm; positional triangulation uncertainty below 1 mm. Its Newtonian calculation includes the slot and triangulated positions. Far-configuration Newtonian acceleration reported below 0.01 nm/s^2; this is not by itself a bound on the integral of absolute projected acceleration.
Data DOI cited in published paper: https://doi.org/10.5281/zenodo.10995225. Record page inaccessible to web retrieval; direct container API request failed DNS resolution. No dataset files downloaded or fitted, no license or manifest verified.

## Reproduction of aggregate statistic
Measured 33.3 +/- 5.6 stat +/- 2.7 syst nm/s^2, Newtonian prediction 35.2 +/- 1.0 nm/s^2. Under independent Gaussian errors, quadrature gives residual -1.9 +/- 6.2968245966 nm/s^2. Solving P(-B<X<B)=.95 for X normal with mean -1.9 and that standard deviation gives B=12.8833419718 nm/s^2, reproducing the preprint's rounded 13 nm/s^2 folded-Gaussian limit. This is a calculation of the authors' reported convention, not a proof of frequentist coverage for a folded-normal interval. Under the additional assumption of a Gaussian location model with known variance, a conventional one-sided 95% upper confidence bound for a positive signal is max(0, observed residual+1.6448536*sigma)=8.45735477595 nm/s^2. This alternative is not the collaboration's published limit and requires the stated uncertainty model. Use 13 nm/s^2 only as the reported aggregate amplitude bound with its own statistical interpretation; neither number provides an actual multi-spectrum fit.

## Ideal on-axis annular cylinder
For an unslotted uniform cylinder of density rho, inner radius a, outer radius b, height h, and a point sensor on-axis at distance d>0 from the nearer face, the positive axial acceleration per unit Yukawa weight is
A(mu)=2*pi*G*rho*[I(a,mu)-I(b,mu)],
I(s,mu)=[exp(-mu*sqrt(d^2+s^2))-exp(-mu*sqrt((d+h)^2+s^2))]/mu.
At mu=0, I=sqrt((d+h)^2+s^2)-sqrt(d^2+s^2).
Proof: integrate the radial part of the projected Yukawa force kernel over cylindrical radius s, using d/dr(exp(-mu*r)/r)=-(1+mu*r)exp(-mu*r)/r^2, r=sqrt(z^2+s^2); then integrate z over [d,d+h]. This formula describes the local static acceleration and does not model finite wavepacket separation or the actual phase response. The slot, far configuration, above/below averaging, spatial and temporal sensor sampling and measured density are not reproduced. A small Newtonian discrepancy is not a validation of the short-range Yukawa kernel.

For example, use the published annulus radii and height, illustrative rho=19300 kg/m^3 and d=5 mm (not a measured sensor position). Newtonian A(0)=35.9357923965 nm/s^2. At ranges 1,5,10,50,100 mm, the respective unit-weight accelerations are .0068645591, 7.16885729, 18.51977495, 34.1596448, 35.42762195 nm/s^2. Do not interpret these as reconstructed experimental response or exclusion limits. The closeness to the published Newtonian prediction is incidental given the chosen idealization.

## Extension of E09 to projected extended-source kernels
Let the calibration observable be a difference between two static force projections, with sign chosen toward the source. Assume the near configuration has nonnegative Newtonian projected contributions with all source-sensor separations <= b0, and let their sum be N>0 in acceleration units. Assume all far-configuration separations >= b0 and the sum of absolute Newtonian projected contributions is F<N. For any mu>=0, k_mu(r)=(1+mu*r) exp(-mu*r) decreases with r. Thus the near Yukawa response is >=N*k_mu(b0), and the absolute far response <=F*k_mu(b0). Their difference B(mu) satisfies B(mu)>=(N-F)*k_mu(b0)>=0. This statement remains true for positive averages of projections if the assumptions apply uniformly to all sampled points. It does not apply to arbitrary phase sensitivity functions with negative weights.
For a universal positive spectral measure, if the measured differential anomalous acceleration upper limit is L>=0, then integral B(mu) dnu<=L implies integral k_mu(b0)dnu<=L/(N-F). Consequently for an unrelated positive mass distribution M at distances >=R>b0, E09 yields
tr(Delta T)/3 <= G*M/(3*R^3) * L/(N-F) * C(b0/R),
where C(a)=max_{x>=0} x^2 exp(-(1-a)x)/(1+a*x).
This is a sufficient certificate that can handle extended sources rather than treating surface gaps as point-force separations. It assumes common universal linear response, known Newton coefficient and valid simultaneous scalar-observable upper limit; it is not generally sharp for an extended apparatus. Crucially, a bound on the *net* far Newtonian acceleration does not bound F without sign or geometry information. No value of b0, N-F, or actual empirical tidal limit is assigned to Panda et al. until all configurations and the interferometer response are reconstructed.

## Executed numerical checks
Executed in the isolated container using NumPy and SciPy on 2026-12-14; no paid resources or user's machine. 100 random ideal-cylinder distances 1–20 mm and inverse ranges 0.1–1000 m^-1 checked against direct double integration of the force; maximum relative error 4.587557829198468e-15. All satisfied the positive near-kernel lower bound. Reproduction code:
```python
import numpy as np
from scipy.integrate import dblquad
from scipy.stats import norm
from scipy.optimize import brentq
from math import sqrt, exp, expm1, pi
G=6.67430e-11
rho=19300.
a=.005;b=.0127;h=.0254

def I(d,s,mu):
    p=sqrt(d*d+s*s); q=sqrt((d+h)**2+s*s)
    return q-p if mu==0 else exp(-mu*p)*(-expm1(-mu*(q-p)))/mu

def analytic(d,mu):
    return 2*pi*G*rho*(I(d,a,mu)-I(d,b,mu))

def direct(d,mu):
    return 2*pi*G*rho*dblquad(
        lambda s,z:s*z*(1+mu*sqrt(z*z+s*s))*exp(-mu*sqrt(z*z+s*s))/(z*z+s*s)**1.5,
        d,d+h,lambda z:a,lambda z:b,epsabs=1e-13,epsrel=1e-11)[0]

rng=np.random.default_rng(20261214)
err=0
for _ in range(100):
    d=rng.uniform(.001,.02);mu=10**rng.uniform(-1,3)
    A=analytic(d,mu); D=direct(d,mu)
    err=max(err,abs(A-D)/D)
    rmax=sqrt((d+h)**2+b*b)
    assert A>=analytic(d,0)*(1+mu*rmax)*exp(-mu*rmax)*(1-1e-10)
assert err<1e-9
print(err)
mean=-1.9; sd=sqrt(5.6**2+2.7**2+1**2)
fold=brentq(lambda B:norm.cdf((B-mean)/sd)-norm.cdf((-B-mean)/sd)-.95,0,50)
print(sd,fold,mean+norm.ppf(.95)*sd)
```

## Next decision
Obtain the Zenodo file manifest and actual data; reconstruct the four measurement configurations and finite-baseline potential-difference sensitivity, then test positivity and the geometric certificate directly. If access remains blocked, stop presenting synthetic refinements as progress on empirical exclusion. The May 2026 review https://arxiv.org/abs/2605.18212 was identified at abstract level as a relevant cross-experiment comparison, not audited in full. Full Eot-Wash likelihood, experimental geometry, independent review and scientific priority remain outstanding.
