# E02 — A scalar-field gradient cost for local gravitational coupling control

Status: exact variational result for a flat-background toy model; not a self-consistent solution of gravitational field equations. Novelty not established.

## Motivation

Kip Thorne's interpretation of Interstellar considers temporarily changing
the strength of gravity to lift space colonies. This is fictional; no
experimental method for doing so is established.

Consider a canonical Einstein-frame scalar with reduced Planck mass
M^2=1/(8 pi G_*), natural units, and matter metric A(phi)^2 g_E, where
A=exp(alpha phi/M) and alpha is a nonzero constant. The tensor contribution
to the Jordan-frame gravitational coupling is proportional to A^2.
In a homogeneous unscreened massless local regime the scalar exchange
multiplies this by the constant factor 1+2 alpha^2, so the ratio is unchanged.
This does not establish that Earth's acceleration scales by this ratio
across a nonuniform shell. Matter feels scalar gradients too.

Set q=A_in^2/A_out^2, hence Delta phi=M log(q)/(2 alpha).
Prescribe phi=phi_in on the sphere of radius R, phi=phi_out on radius B>R.
In a static Euclidean shell the canonical gradient energy is
E_grad=(1/2) integral |grad phi|^2 dV.

For every angular ray, weighted Cauchy-Schwarz yields
(Delta phi)^2 <= (integral_R^B r^2 (partial_r phi)^2 dr)
                  (1/R-1/B).
Angular derivatives are nonnegative. Integrating over the sphere yields

E_grad >= 2 pi (Delta phi)^2 R B/(B-R).

Equality for the harmonic radial interpolant
phi(r)=phi_out+Delta phi (1/r-1/B)/(1/R-1/B).
Derivative jumps at the shell interfaces require boundary sources;
smooth profiles with the same boundary values can approach the infimum.
This is the Dirichlet energy principle, not a novel mathematical method.

In SI units the lower bound is

E_grad >= (c^4/G_*) [log(q)^2/(16 alpha^2)] R B/(B-R).

For R=100 m, B=200 m, q=0.001, alpha=1 and G_*=G_N, the flat model gives
E_grad >= 7.218733150980791e46 J (mass equivalent 8.031923845074891e29 kg).
The heuristic compactness 2 G_* E_grad/(c^4 B) is >=5.964635374288196.
It is NOT a computed ADM mass or a trapped-surface proof: the flat
background approximation is inconsistent with treating such a large
positive energy as a weak perturbation. A coupled relativistic treatment
is required. Additional sources, potential energy, gravitational binding,
screening, noncanonical kinetic terms and strong coupling can alter the
conclusion. This is not a general no-go theorem for gravity engineering.

## Next mathematical task

Solve the spherically symmetric Einstein-scalar constraint with explicit
matter and boundary sources; identify the parameter regime with regular
initial data, no trapped surfaces, and observationally acceptable forces.
Do not equate the local effective coupling with acceleration or propulsion.
