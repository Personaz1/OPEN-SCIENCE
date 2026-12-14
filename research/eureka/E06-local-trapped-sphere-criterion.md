# E06 — A local trapped-sphere criterion for constant-compactness scalar initial data
2026-12-14. Base revision 7cfd0d1fffceacb4e7eded404f76d5e72768949d.
Status: conditional analytical derivation with numerical cross-check, not peer reviewed. No scientific novelty or universal gravity-engineering no-go claim.

## Statement
In the four-dimensional spherically symmetric Einstein-free-massless-scalar system, use G=c=1, psi=sqrt(8 pi) phi, Ric(g)=dpsi tensor dpsi, box_g psi=0. Let a smooth time-symmetric initial slice with zero scalar momentum contain an annulus r1<r<r2 of exactly constant Misner-Sharp compactness U=2m/r, with 1/2<U<1 and outward increasing areal radius. Then a sufficient condition for its local future Cauchy development to contain a strictly future-trapped round sphere is
    ln(r2/r1) > 2(1-U)/(2U-1).
The statement concerns an annulus embedded in regular asymptotically flat data if such an embedding is specified; no assumptions about later global event horizons or cosmic censorship are used.

## 1. Local homothetic solution
The E03 constraint gives (r psi_r)^2=2U/(1-U) on the plateau. Set p=sqrt(1-U), s=+sqrt(2U) (negative sign follows by scalar reflection), r0=sqrt(r1*r2), and x=ln(r/r0)/p on the initial slice. Its metric and scalar are
    dl^2=r0^2 exp(2px)(dx^2+dOmega^2),
    psi=psi0+s x.
The interval is |x|<D/2, D=ln(r2/r1)/p. Use a local ansatz, not an areal-coordinate evolution:
    g=r0^2 exp(2px)[exp(2 sigma(t))(-dt^2+dx^2)+b(t)^2 dOmega^2],
    psi=psi0+s x+F(t).
Time and x are dimensionless. Initially b=1, sigma=F=0, b'=sigma'=F'=0, so the induced data and second fundamental form match exactly. Areal radius at later times is r=r0 exp(px)b.
Let w=b'/b, h=sigma', z=exp(2 sigma)/b^2. The angular, xx and tx Einstein equations give
    w'=2p^2-2w^2-z,
    h'=2U-2wh,
    F'=2p h/s,
    z'=2(h-w)z.
Initial (w,h,z)=(0,0,1).
For verification, let g2 denote the t,x metric. Warped-product formulas are Ric_ab(g)=Ric_ab(g2)-2 r^-1 Hess_ab(r) and Ric_theta_theta=1-|grad r|^2-r box_g2 r. With conformal factor ln(r0)+px+sigma, the base Ric_tt=-h', Ric_xx=h', Ric_tx=0. The normalized Hessian entries are r^-1 Hess_tt=w'+w^2-hw-p^2, Hess_xx/r=-hw, Hess_tx/r=-ph. Thus Ric_xx=h'+2hw=s^2 and Ric_tx=2ph=s F'. The sphere equation is b b''+(b')^2=2p^2 b^2-exp(2 sigma). The scalar equation is F''+2wF'=2ps and follows from h'. The remaining tt equation has residual 2C, where
    C=z+w^2+2wh-1-(p^2/U)h^2.
Direct differentiation gives C'=-4wC and C(0)=0; hence all field equations hold. Integrating b'=wb, sigma'=h preserves the defining relation for z. No division by 1-2m/r(t,x) is required.

## 2. Finite-time focusing proof
Write d=2U-1>0. Initially w'=-d. Until w first reaches -p, w<0, h>=0, z>=1 by the ODEs (h'>0 when h=0, z'=2(h-w)z>=0). Therefore w'<=-d-2w^2<=-d. A first crossing w=-p occurs by t*=p/d: if it did not occur, w is bounded in [-p,0] on this interval, h is bounded by the linear equation with bounded coefficient, z by its linear equation with bounded coefficient, and regular ODE continuation is possible. Integrating w'<=-d would force the crossing, a contradiction. At crossing w'<0, so a strictly later nearby regular time has w<-p.

Future radial null directions are proportional to partial_t +/- partial_x. With k_±=(r0 exp(px+sigma))^-1(partial_t +/- partial_x), the null expansions are
    theta_±=2(w +/- p)/(r0 exp(px+sigma)).
Both are negative for w<-p. Equivalently, the invariant Misner-Sharp compactness there is
    2m/r=1+(w^2-p^2)/z > 1.
The initial annulus has no trapped round spheres since w=0 and p>0. This criterion does not equate an initial near-horizon slice to a trapped sphere.

## 3. Causal embedding
Radial coordinate light speed is |dx/dt|=1; angular motion cannot increase it. By finite propagation and local geometric uniqueness of the Einstein-scalar Cauchy problem, this local solution agrees (up to isometry) with the development of the annular data in its domain of dependence. The central sphere x=0 is inside this domain for t<D/2. If D/2>p/d, there is a regular strictly trapped central sphere before any signal from either edge can arrive. This is precisely the criterion in the statement. A fixed scalar sign is automatic on a smooth nonzero constant-U plateau; psi0 is irrelevant by shift symmetry.
This use of the local Cauchy theorem is standard; a formal verification or independent human mathematical review has not been performed.

## 4. Application to the E00 optimum
The recorded relaxed optimum for q=.001, coupling alpha=1, B/R=2 has U=.9118519993477685 and log-radius plateau length ell=ln(2)-.10778611913904831=.585361061420897. Required ell>2(1-U)/(2U-1) is approximately .21403. D/2=.9857972464864242 while t*=.3604417244612046; the sufficient inequality holds strictly.
The original relaxed E00 profile has endpoint derivative jumps; a global smooth Cauchy solution cannot simply be assumed for it. The annular data are smooth away from the joins. Smooth globally regular approximations can be made by smoothing the relaxed k=dpsi/dln(r/R) inside the shell and multiplying by a factor tending to one to match its integrated contrast exactly. The mass ODE from E03 then gives smooth regular initial geometry, u<1 everywhere, and convergence on any compact subannulus inside the plateau (k is constant there before rescaling and the ODE depends continuously on k^2 in L1). At a strictly trapped central sphere of the local solution, choose a smaller compact causal neighborhood still inside the annulus. By smooth local Cauchy stability, the strict negative-expansion inequalities persist for sufficiently close smooth approximations. This is an existence argument, not a proof for every smoothed profile or every configuration of the same contrast. No quantified smoothing tolerance is claimed.
A positive rescaling preserves the scalar sign; the exterior can remain Schwarzschild and the interior flat as in E03, with the scalar normalized at infinity. No extra matter sources or potential are present.

## 5. Executed numerical checks
The following script was executed in an isolated container using NumPy and SciPy. It independently checks the finite-dimensional equations, not the general Einstein-scalar PDE evolution. Symbolic differentiation with SymPy also confirmed C'+4wC=0 after substitution.
```python
import numpy as np
from scipy.integrate import solve_ivp
U=.9118519993477685
p=np.sqrt(1-U)
ell=np.log(2)-.10778611913904831
print("half width",ell/(2*p),"analytic crossing bound",p/(2*U-1))
def rhs(t,y):
    w,h,z,b,sigma,F,tau=y
    return [2*p*p-2*w*w-z,2*U-2*w*h,2*(h-w)*z,
            w*b,h,2*p*h/np.sqrt(2*U),np.exp(sigma)]
def event(t,y):
    return y[0]+p
event.direction=-1
for tol in [1e-8,1e-10,1e-12]:
    sol=solve_ivp(rhs,[0,.4],[0,0,1,1,0,0,0],
                  rtol=tol,atol=tol/100,events=event,dense_output=True)
    assert sol.success
    t=sol.t_events[0][0]
    w,h,z,b,sigma,F,tau=sol.sol(.4)
    W,H,Z=sol.y[:3]
    C=Z+W*W+2*W*H-1-p*p/U*H*H
    theta=2*np.exp(-sigma)*np.array([w+p,w-p])
    print(tol,t,sol.sol(t)[-1],theta,1+(w*w-p*p)/z,max(abs(C)))
    assert t<p/(2*U-1)<ell/(2*p)
    assert max(theta)<0 and max(abs(C))<1e-7
```
| relative tolerance | crossing t | proper time/r0 at crossing (x=0) | max constraint residual C |
|---:|---:|---:|---:|
|1e-8|.306807094781|.315969888308|1.762e-9|
|1e-10|.306807092679|.315969886069|7.203e-12|
|1e-12|.306807092697|.315969886088|2.644e-14|
At t=.4, dimensionless r0*theta_+=-.24284444, r0*theta_-=-1.26158774, 2m/r=1.06580336979. These are values in the local analytic reduction; they are not results of a horizon-penetrating full numerical-relativity solver.

## 6. Literature, status and next decision
The established framework includes Gundlach and Martin-Garcia, Critical Phenomena in Gravitational Collapse (2007), https://doi.org/10.12942/lrr-2007-5; Rendall, Local and Global Existence Theorems for the Einstein Equations, https://pmc.ncbi.nlm.nih.gov/articles/PMC5253797/ (Cauchy stability); and existing exact/self-similar scalar collapse solutions, e.g. https://doi.org/10.1103/PhysRevD.50.3783. Publisher/PMC pages inspected, not exhaustive priority analysis. A search also surfaced a recent secondary listing of a massive-scalar trapped-data construction, arXiv:2611.14315, whose primary arXiv page could not be opened; do not rely on it. The specific criterion above may be a special case of known self-similar solutions or trapped-surface theorems; no novelty claim.
E06 establishes a sufficient local collapse condition and applies it to the E00 plateau and a family of smooth approximations, not a general no-go theorem, a global event horizon, or a quantum gravity result. The full nonlinear Choptuik benchmark remains undone. Prioritize a literature comparison and an orthogonal test of the underlying engineering objective: whether observable changes in matter-frame tidal acceleration can be produced under experimentally viable couplings and explicit positive-energy sources, rather than optimizing an unphysical free-scalar contrast alone. No paid resources or user's computer used.
