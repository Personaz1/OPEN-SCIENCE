# E05 — Exact lapse identity and local compactness growth
2026-12-14. Base revision 2d1606a5b915fb15cd814461371c5eb2293a0c71.
Status: conditional analytical results and numerical cross-checks, no peer review or scientific novelty claim.

## 1. Setup and exact central lapse
Use E04 conventions: G=c=1, psi=sqrt(8 pi) phi, polar-areal metric ds^2=-alpha^2 dt^2+a^2 dr^2+r^2 dOmega^2, u=1-a^-2=2m/r, beta=alpha/a, P=psi_r, Q=psi_t/beta. Regular center, asymptotically flat, lapse normalized to 1 at infinity, no trapped spheres on the slice, free canonical massless scalar only. Assume sufficient regularity and falloff. The standard Einstein-scalar equations are given in Gundlach and Martin-Garcia, Critical Phenomena in Gravitational Collapse (2007), equations 20–26, https://doi.org/10.12942/lrr-2007-5 (publisher HTML checked). With the above scalar normalization, their equations 24 and 25 imply
(log a)_r = r(P^2+Q^2)/4 - (a^2-1)/(2r),
(log alpha)_r = r(P^2+Q^2)/4 + (a^2-1)/(2r).
Adding and integrating with alpha*a=1 at infinity and a(0)=1 yields the exact identity
alpha(0) = exp[-(1/2) integral_0^infty r(P^2+Q^2) dr].
For any 0<R<B, weighted Cauchy-Schwarz gives
|psi(B)-psi(R)|^2 <= log(B/R) integral_R^B r P^2 dr.
Therefore alpha(0) <= exp[-Delta psi^2/(2 log(B/R))].
Sharp as a supremum among smooth profiles with constant interior/exterior, Q=0: relaxed equality uses P=Delta psi/[r log(B/R)] inside the shell and zero elsewhere, with endpoint smoothing approaching the integral infimum. This is a different optimization objective from E00 (minimize maximum compactness). Both objectives cannot be assumed to have the same optimizer.

For A(psi)=exp(b psi), use b for the matter coupling to distinguish it from the lapse alpha. Normalize A(outside)=1; q=A(inside)^2. In a flat constant-scalar interior the Jordan-frame central lapse is A(inside)*alpha(0); at fixed q and nonzero b the bound becomes
alpha_J(0) <= sqrt(q) exp[-log(q)^2/(8 b^2 log(B/R))].
Example q=.001, b=1, B/R=2: Einstein-frame upper lapse 1.8316010897637e-4; Jordan-frame upper lapse 5.79203120850e-6. Polynomial E03 profile gives initial Einstein lapse 4.5833918740e-6, Jordan lapse 1.4493957731e-7. The local lapse is a clock rate relative to the specified polar slicing; it is not the measured frequency shift of a photon in a dynamical geometry. An initially flat constant-field interior has no local gravitational force or curvature due to the shell before causal influence arrives, by local uniqueness of the Einstein-scalar Cauchy problem. This does not address an interior containing Earth, matter sources, or nontrivial scalar coupling gradients.

## 2. Initial compactness acceleration (fixed areal radius)
The Einstein evolution equation (26) gives a_t/alpha=r P Q/2, hence u_t=(1-u) beta r P Q. At time symmetry Q=0, u_t=0, and Q_t=r^-2 (r^2 beta P)_r. In the shell put x=log(r/R), k=r P, so u_x=(1-u)k^2/2-u and beta_x/beta=u/(1-u).
Differentiate u_t once at t=0:
u_tt=(beta^2/r^2)[k^2+(1-u) k k_x].
At a stationary radial point u_x=0, u_xx=(1-u) k k_x and k^2=2u/(1-u). A fixed-r observer has d tau=alpha dt, and u_t=0 at this instant, so
d^2u/dtau^2 = [2u+(1-u)u_xx]/r^2.
In particular, on an open plateau of compactness u=U>0, the exact result is
d^2u/dtau^2 = 2U/r^2 > 0.
In SI time units multiply by c^2. The worldline is fixed at Einstein-frame areal radius, not assumed geodesic. This local result is not an invariant statement about arbitrary slicings or observers. On a smooth solution the compactness strictly increases at that radius for sufficiently small nonzero future time. A general isolated maximum with sufficiently negative curvature u_xx does not satisfy this sign criterion; no generic collapse theorem follows.

E00's relaxed optimal example has U=.9118519993, T=.1077861191 < L=ln(2), so its interior plateau locally satisfies these hypotheses. Its endpoint jumps are not globally smooth data; the statement applies directly to smooth configurations containing a plateau, not automatically to every smoothing of that extremizer. The numerical test below uses separately constructed plateau profiles, not the full E00 optimum. Extrapolating the Taylor expansion to u=1 is unjustified; polar-areal coordinates fail at a marginal sphere.

## 3. Executed cross-checks
Run python verify_e05.py (NumPy, SciPy). Executed in an isolated container, no user's machine or paid APIs. 40 random compactly supported profiles including nonzero Q: maximum absolute log-lapse identity error 4.600764214046649e-12. For the polynomial example error 1.8738610663149302e-10. These are ODE integrations and quadrature, not formal proofs. Separate numerical short-time evolution for the local acceleration with 2000 and 8000 radial intervals, initial plateau constructed by prescribing a cubic ramp in u and then k=sqrt(2(u_x+u)/(1-u)); k tapered outside. These test profiles have limited regularity at joins; the sampled plateau is smooth locally.
| U | relative acceleration error, n=2000 | n=8000 |
|---:|---:|---:|
| .2 | 9.2657074e-5 | 8.1385635e-6 |
| .5 | 2.1867707e-5 | 1.3590836e-6 |
| .75 | 2.1379089e-5 | 1.8265273e-6 |
Errors are numerical agreement over a short interval, not a long-time stability result or independent scientific replication.

## 4. Decision and outstanding work
No finite-time trapped-surface criterion has been proved in this iteration. Christodoulou's mass-concentration theorem uses characteristic data on an outgoing null cone, so it cannot be applied by merely substituting a spacelike-shell compactness. See the discussion of the characteristic framework in Costa et al., https://arxiv.org/abs/2005.03434 (abstract checked; full proof not reviewed), and the collapse overview cited above. Next: construct smooth plateau data matching E00's scalar excursion, convert to characteristic initial data or use an ingoing horizon-penetrating evolution, and assess mass concentration in a form that actually meets a known theorem's hypotheses. The nonlinear Choptuik critical benchmark, full prior-art audit, and quantum gravity research remain open. No static control mechanism has been established.
