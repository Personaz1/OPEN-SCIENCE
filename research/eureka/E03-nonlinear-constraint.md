# E03 — Spherical Einstein-scalar initial data and compactness bound

Status: analytical derivation within a restricted classical model; numerical cross-check, not peer reviewed. No novelty claim.

Use G_*=c=1, a canonical free massless scalar phi, reduced Planck mass M=1/sqrt(8 pi), and psi=phi/M. Take a time-symmetric slice with K_ij=0 and normal derivative of phi zero. No ordinary matter or potential is included. In Einstein-frame areal coordinates,

dl^2 = dr^2/(1-u(r)) + r^2 dOmega^2, u(r)=2m(r)/r.

Hamiltonian constraint: spatial scalar curvature = 4 m'/r^2 = 16 pi rho, with rho=(1-u) phi'^2/2. Momentum constraint holds identically. Thus

m' = r^2 (1-u) psi'^2/4.

Let x=log(r/R), L=log(B/R), k=dpsi/dx. With a constant scalar and flat regular interior, u(0)=0. The exact constraint in the shell is

du/dx = k^2(1-u)/2-u.

For any smooth bounded k, the integrating-factor solution for v=1-u is positive: v'=1-(1+k^2/2)v, v(0)=1. Also u>=0. Hence 0<=u<1 on any finite shell. For smooth k supported in the shell the data extend to flat interior and Schwarzschild exterior, u=2m(B)/r. No round marginal or trapped sphere exists on the initial Einstein-frame slice (opposite nonzero null expansions). This is not a statement about global event horizons or future collapse.

For the analytic piecewise log-linear profile, let k=Delta psi/L and a=k^2/2. Then

u(x)=a/(1+a) [1-exp(-(1+a)x)].

The derivative jumps of psi at R and B make this profile a piecewise-smooth limiting example, not smooth classical data; smooth monotone profiles approximate it and the same ODE applies. For q=A_in^2/A_out^2, A=exp(alpha psi), Delta psi=psi_out-psi_in=-log(q)/(2 alpha). For alpha=1, q=0.001 and B/R=2, k=4.98289214233104, u(B)=0.925369641721137. At R=100 m, B=200 m this corresponds to ADM mass 1.24609435857349e29 kg in the asymptotically normalized Einstein frame (A_out=1). This is not the flat-space gradient energy from E02.

## Profile-independent lower bound on maximum compactness

Let U=max u in the shell. Rearranging the constraint and integrating,

(1/2) integral k^2 dx = -log(1-u(L)) + integral u/(1-u) dx
 <= -log(1-U)+L U/(1-U).

Cauchy-Schwarz gives the necessary bound

(Delta psi)^2 <= 2L [-log(1-U)+L U/(1-U)].

The right side increases strictly from zero to infinity. Thus a nonzero prescribed contrast implies a unique positive lower bound on U, valid for every smooth profile under these assumptions. For the above parameters U>=0.900803837758742. This bound is not claimed sharp. It gives a quantitative obstruction to weakly gravitating shells regardless of their shape.

## Physical interpretation and limitations

Initial data solve constraints, not the static evolution equations. In fact, for a globally regular static free massless scalar with positive lapse N, asymptotic constant phi and sufficiently decaying derivative, D_i(N D^i phi)=0. Multiply by phi-phi_infinity and integrate; with vanishing boundary term, integral N |D phi|^2=0, forcing a constant field. Maintaining a nontrivial static profile requires changing these hypotheses (sources, potentials, boundaries, etc.). No apparatus, controllability, stability or lift of matter has been demonstrated.

The coupling ratio q is not a prediction of local acceleration. It is the ratio of conformal factors squared. Matter acceleration also depends on scalar gradients and lapse. Jordan-frame geometry differs; for smooth monotone profiles with alpha*k>=0 its areal radius A r is strictly increasing, and K_J=0 here, so no round marginal sphere on that slice either. No assertion about global horizons. alpha=1 is an illustrative, observationally problematic unscreened constant coupling, not a viable model of our Solar System.

References for conventions and context:
- https://doi.org/10.1007/s41114-025-00059-y
- https://doi.org/10.1007/s41114-024-00054-9
- https://doi.org/10.12942/lrr-2014-4

Next: derive a bound on matter-frame acceleration or redshift under explicit source and stability assumptions. Consider screened couplings rather than simply increasing alpha.
