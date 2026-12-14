# E07 — Sharp positive-source Yukawa tidal bounds and a finite-baseline null observable
2026-12-14. Base revision 47b82372816d2762861bc38cc9b803a0af6450e6.
Status: conditional analytic results, numerical cross-checks, no novelty or experimental discovery claim.

## Model
Consider the static, linear, weak-field, nonrelativistic universal attractive scalar correction
Phi_Y(x)=-G_* alpha_Y integral exp(-mu |x-y|)/|x-y| dM(y),
with alpha_Y>=0, mu=1/lambda>=0, positive source measure dM of mass M, no matter within radius R of the observation point. G_* is the coefficient of the tensor Newtonian term, not necessarily the locally fitted Newton constant. For canonical Einstein-frame scalar psi=sqrt(8 pi G_*) phi in natural units with quadratic potential and matter metric exp(2 b psi)g_E, alpha_Y=2 b^2 at linear order (background A=1). The source is nonrelativistic ordinary matter; neglect support stresses, scalar stress backreaction (quadratic), screening, strong gravity, relativistic corrections, and test-mass self-gravity. Use the acceleration gradient T=-Hessian Phi_Y, with units s^-2. It measures relative acceleration of nearby initially comoving slow test particles to leading order in the static matter-frame weak-field limit. It is not a new independent gravitational field law.

## 1. Sharp mass bound
For a source element at distance r and unit direction n, write x=mu r. Its contribution is
dT=G_* alpha_Y exp(-x) dM/r^3 [(x^2+3x+3)nn^T-(x+1)I].
This follows by differentiating the radial kernel. Its radial eigenvalue is positive and proportional to (x^2+2x+2), while both tangential eigenvalues are negative and proportional to -(x+1). Triangle inequality, positivity of mass, and monotonicity of the radial kernel imply
||T||_op <= G_* alpha_Y M/R^3 exp(-mu R)[(mu R)^2+2mu R+2] <= 2 G_* alpha_Y M/R^3.
The last inequality follows by differentiating the bracket times the exponential: derivative -x^2 exp(-x). The fixed-mu bound is attained by a point mass at distance R; smooth sources can approach it without a density cap. No bound relative to the *net* Newtonian tidal tensor follows, because its contributions can cancel.

The trace is particularly useful. Outside sources, the Yukawa kernel solves the homogeneous modified Helmholtz equation, so
tr(T)=G_* alpha_Y mu^2 integral exp(-mu r)/r dM >=0.
At fixed mu and R, the trace is maximized by all mass at r=R. Maximizing over mu independently at fixed alpha_Y uses max_{x>=0} x^2 exp(-x)=4/e^2 at x=2:
tr(T)/3 <= 4 G_* alpha_Y M/(3 e^2 R^3).
The average eigenvalue tr(T)/3 is an isotropic expansion rate coefficient, not a bound on each eigenvalue. An ideal uniform spherical shell or four equal point masses at the vertices of a regular tetrahedron of circumradius R attain the isotropic bound at the center: sum m n=0, sum m nn^T=M I/3. Their Newtonian acceleration and tidal tensor vanish at the center; for the uniform shell the Newtonian field vanishes everywhere inside. This is a linear-theory source-design optimum, not negative mass, gravitational shielding, or propulsion. At mu=0 the trace is identically zero.

## 2. Sharp density-constrained bound
For an ordinary density field with 0<=rho<=rho_max and total mass M, the kernel exp(-mu r)/r is strictly decreasing. With fixed inner exclusion radius R, the integral is maximized by filling the complete nearest annular region at density rho_max. Proof: set B=(R^3+3M/(4 pi rho_max))^(1/3); subtract this saturated shell from any admissible density and multiply the difference by the kernel minus its value at B. The pointwise product is nonpositive, and the constant part integrates to zero by equal mass. The maximizing shell is isotropic, and
tr(T)/3 <= (4 pi G_* alpha_Y rho_max/3) [(1+mu R) exp(-mu R)-(1+mu B) exp(-mu B)].
In particular, for any finite M this is bounded above by (4 pi G_* alpha_Y rho_max/3)(1+mu R) exp(-mu R) <= 4 pi G_* alpha_Y rho_max/3. This last density-only bound is not generally attainable for finite mass. For mu=0 the exact finite-mass result is zero. The order of the infinite-mass and zero-mass-mediator limits cannot be interchanged.

## 3. Exact finite-baseline observable
For a measurement sphere of radius a<R centered on the observation point define F(a)=(1/4pi) integral a_Y(a n) dot n dOmega, the mean outward radial acceleration, and D(a)=3F(a)/a. The spherical mean of exp(-mu |r-a n|)/|r-a n| is exp(-mu r)/r times sinh(mu a)/(mu a); this follows by substituting the separation as the integration variable in the polar-angle integral. Differentiating with respect to a gives
D(a)=tr(T at center) * 3 [z cosh(z)-sinh(z)]/z^3, z=mu a,
where the factor tends to one as a tends to zero. This works for arbitrary exterior positive-mass distributions, not just spherical sources. For Newtonian gravity the flux is identically zero for any exterior mass geometry by Gauss's law. The exact finite-baseline observable therefore avoids cancellation between large modelled Newtonian terms in the continuous angular average. Finite angular sampling, displaced sensors, local masses within the surface, motion, tides in noninertial frames, and nonlinear relativistic corrections are experimental systematics, not removed by the theorem. The factor describes a static acceleration field, not a GW strain or a practical measured sensitivity.

## 4. Numerical cross-checks
Actual runs in isolated container with NumPy/SciPy. Random seed 20261214: 200 configurations of 20 point sources, r uniform [1,5], directions normalized Gaussian, individual masses uniform [.1,2], mu uniform [0,4], dimensionless G_* alpha_Y=1. Maximum absolute matrix-element discrepancy against central finite differences (step 1e-3) divided by total mass: 1.2378851258041104e-7. Maximum trace discrepancy divided by M: 9.609346103907902e-17. All operator and trace bounds satisfied. Tetrahedral optimum eigenvalue 0.1804470443154836, scalar minimization x=1.9999991649531421. 100 random finite-density shell integrals checked against analytic formula. Separate 100 finite-baseline flux quadratures (seed 7, 120-point Gauss-Legendre) maximum absolute errors Yukawa 3.377853552422039e-14 and Newtonian 4.816160586140271e-14.

Reproduction code for the flux (the most direct check of section 3):
```python
import numpy as np
from numpy.polynomial.legendre import leggauss
rng=np.random.default_rng(7); z,w=leggauss(120); mx=0; m0=0
for _ in range(100):
    r=rng.uniform(1,5); a=rng.uniform(.05,.9); mu=rng.uniform(.01,5)
    d=np.sqrt(r*r+a*a-2*r*a*z)
    mean=np.dot(w,np.exp(-mu*d)*(1+mu*d)*(r*z-a)/d**3)/2
    x=mu*a
    exact=np.exp(-mu*r)/r*mu*(x*np.cosh(x)-np.sinh(x))/x**2
    mx=max(mx,abs(mean-exact))
    m0=max(m0,abs(np.dot(w,(r*z-a)/d**3)/2))
assert mx<1e-12 and m0<1e-12
print(mx,m0)
```

## 5. Engineering scale (illustrative, not measured)
With G_*=6.67430e-11 SI, M=1000 kg, R=1 m, lambda=.5 m, the optimal isotropic tidal coefficient is 1.204357707874832e-8 alpha_Y s^-2. For illustrative alpha_Y=.001 it is 1.204357707874832e-11 s^-2. The Earth's approximate radial tidal coefficient 2g/R_E is 3.0795793439020565e-6 s^-2 (g=9.81, R_E=6.371e6 m). Reaching that magnitude with an ideal zero-thickness shell would require at least 2.5570304601082146e8 kg at illustrative coupling .001. This is not a proposal for a physical shell: finite material density imposes a much stronger restriction. For illustrative rho_max=19300 kg/m^3 and mu R=2, even dropping the mass limit yields tr(T)/3 <= 2.1907051685378586e-9 s^-2 at alpha_Y=.001. The Earth's vacuum tidal tensor is tracefree, so an isotropic positive trace cannot cancel the entire Earth tidal tensor. These are incremental local effects, not changes to Earth's field or uniform acceleration. The illustrative coupling .001 at .5 m has not been verified to be observationally allowed; no experimentally viable maximum is asserted.

## 6. Verified literature and decision
- Yukawa potential of a nonhomogeneous sphere, Phys. Rev. D (2025), https://doi.org/10.1103/17wc-xxjm, abstract: spherical form factors.
- Hyperbolic form factors for Yukawa interactions, and applications to the Earth (2026), https://doi.org/10.1140/epjc/s10052-026-15933-4, publisher HTML equation 36: interior/exterior shell decomposition. Shell potential is established, not novel.
- Hoskins et al., Phys. Rev. D 32, 3084 (1985), https://doi.org/10.1103/PhysRevD.32.3084: laboratory test at 2–105 cm, abstract verified. Exact exclusion envelope at .5 m remains to be extracted, not inferred from its torque-ratio residual.
- Lee et al., Phys. Rev. Lett. 124, 101101 (2020), https://doi.org/10.1103/PhysRevLett.124.101101: experimental gravitational-strength Yukawa range limit 38.6 micrometers at 95% confidence; do not turn this into a range-independent bound on alpha_Y.
- Inoue et al., https://arxiv.org/abs/2604.11167 (April 2026), projected CHRONOS sensitivity at 8 m of 2.4e-5, not a measured exclusion. Newtonian cancellation geometry is existing research.
- Bonanno and Glaviano, Fifth-Force Constraints from UV-Complete Scalar-Tensor Gravity, Phys. Rev. Lett. 136, 201501, 20 May 2026, https://doi.org/10.1103/q1gq-sgy3: authors derive model-dependent restrictions from an asymptotic scaling regime. Not an established UV completion of nature. This is a concrete quantum-gravity-to-experiment link worth examining.
- A massless scalar's PPN constraint cannot be transferred directly to a short-range Yukawa scalar. No independent human review, complete literature priority search, measured fifth force, stability analysis of supporting matter, or general nonlinear screening result.

Next: construct the range-dependent empirical envelope from actual experiments; compare the RG trajectories and assumptions of Bonanno/Glaviano against other asymptotic-safety truncations, and use the exact finite-baseline null observable to quantify sensor placement and density limits. Do not equate ideal continuous flux with an achievable experiment. No paid resources or user's computer used.
