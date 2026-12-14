# E04 — constrained Einstein–scalar evolution: first benchmark
2026-12-14. Status: numerical evidence, not a proof of collapse or dispersal. No novelty claim.
Implementation: verify_e04_evolution.py, NumPy 2.3.5, Numba 0.65.1. Executed locally in an isolated compute environment, not the user's machine.

## Equations and method
Use G=c=1, psi=sqrt(8 pi) phi, ds^2=-alpha^2 dt^2+a^2 dr^2+r^2 dOmega^2, u=1-a^-2=2m/r, beta=alpha/a, P=psi_r, Q=psi_t/beta. The standard polar-areal equations (Gundlach, Critical Phenomena in Gravitational Collapse, 1999, equations 5–9, https://doi.org/10.12942/lrr-1999-4) imply
P_t=(beta Q)_r,
Q_t=r^-2 (r^2 beta P)_r,
m_r=r^2(1-u)(P^2+Q^2)/4,
(log beta)_r=u/[r(1-u)].
For a vacuum exterior beta=1-u at the outer boundary, with Schwarzschild time normalization. At the center P=0 and Q_t=3 beta P_r. Integrate the linear mass ODE per radial cell with midpoint coefficients, integrate log beta backward by trapezoidal rule, then use centered second-order derivatives and RK4 with dt<=0.2 dr. Outer boundary P,Q held fixed. Domain 0<=r<=8; evolved only up to t=3 (strong shell initially supported in 1<r<2, so the boundary is outside the continuum causal domain). Weak Gaussian tails are exponentially small there. No adaptive mesh or horizon-penetrating coordinates. The remaining Einstein evolution equation is not yet independently checked.

## Weak-field benchmark
Initial psi=1e-5 exp(-r^2), Q=0. In the flat limit w=r psi obeys the odd-extension 1D wave equation; w(t,r)=[w(0,r-t)+w(0,r+t)]/2. Compare P against its analytic derivative at t=.5, with radial L2 weighting. Finite gravitational corrections are not included in this reference.
| intervals | relative L2 error | relative outer mass drift |
|---:|---:|---:|
|400|1.1372385903e-3|5.7353261327e-5|
|800|2.9245075878e-4|1.5751753999e-5|
|1600|7.4866296693e-5|4.1193733958e-6|
|3200|1.8887464342e-5|1.0514318912e-6|
Error ratios 3.89, 3.91, 3.96, consistent with second order. This validates only the weak-field limit at finite time, not the nonlinear collapse threshold.

## Strong-field test
Use the original E03 polynomial log-radius profile (not the optimal E00 control): L=ln 2, delta=ln(1000)/2, z=ln(r)/L, k=30 delta z^2(1-z)^2/L on 0<z<1, P=k/r, Q=0. Its exact integrated excursion is delta; extension by zero is C1 for P, not infinitely differentiable. At t=3:
| intervals | initial max u | final max u | relative outer mass drift | central beta |
|---:|---:|---:|---:|---:|
|400|.9760105731|.9760173846|-.0006457304|3.5697620e-6|
|800|.9765236368|.9765290117|-.0001846144|2.9650289e-6|
|1600|.9766616246|.9766682204|-.0000481580|2.8224360e-6|
|3200|.9766933677|.9766998618|-.0000121810|2.7872170e-6|
RMS differences in u on common grid: 2.92038e-4, 8.03630e-5, 2.07641e-5. These and the mass drift are consistent with approximately second-order spatial convergence. Change in maximum u is ~6.5e-6 at highest resolution, less than the last inter-resolution difference in maximum u (~3.16e-5); do not infer collapse from that change. At the regular center a=1, beta=alpha, so the instantaneous central proper-time rate relative to the exterior-normalized coordinate time at t=3 is ~2.8e-6. Gauge freezing is not evidence of physical equilibrium. The outer mass is only an approximation to the conserved ADM mass; its drift is a numerical diagnostic.
 
## Decision
This is a numerical infrastructure milestone, not new gravitational physics. No evidence yet deciding the eventual fate of this shell. Next: independently verify the momentum/evolution constraint, reproduce a published nonlinear collapse/dispersal benchmark (Choptuik, https://doi.org/10.1103/PhysRevLett.70.9), construct a smoothed E00 optimal profile with the same excursion, and use horizon-penetrating/characteristic methods or an appropriate lapse normalization before making late-time claims. Compare with Nicolis, https://arxiv.org/abs/0802.3923, for the scalar-excursion obstruction; priority review remains pending. No paid resources used.
