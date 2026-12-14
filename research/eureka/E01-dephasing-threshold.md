# E01 — Exact entanglement threshold with asymmetric local dephasing

Status: analytical derivation with numerical cross-check, not independently reviewed or formally verified. No novelty claim.

Consider two path qubits initially in |++>. In the stationary-branch Newtonian approximation, each path pair (i,j) acquires phase phi_ij = G m_A m_B t / (hbar r_ij). The invariant conditional phase is phi = phi_00 + phi_11 - phi_01 - phi_10. Local diagonal unitaries remove the other phases.

Assume independent phase damping in the path basis, multiplying the single-qubit off-diagonal entries by a,b in [0,1]. These channels commute with the diagonal interaction. The state is locally equivalent to

rho = U [(I+aX) tensor (I+bX)] U^dagger / 4,
U = exp(i phi Z tensor Z / 4).

Here X,Y,Z are the Pauli matrices.

## Exact partial-transpose spectrum

Write c=cos(phi/2), q=sin(phi/2). Transposing the second qubit gives

4 rho^T_B = I + ab XX + ac XI + bc IX - aq YZ + bq ZY.

All terms commute with XX. In the XX=s eigenspace (s=+1 or -1),
IX=s XI and ZY=s YZ. XI and YZ anticommute and each squares to I.
Consequently the four eigenvalues are

lambda_(s,+/-) = [1+s ab +/- sqrt(a^2+b^2+2s ab cos(phi))]/4.

The s=+1 sector is nonnegative because a+b <= 1+ab.
Thus the negativity is

N = max(0, [sqrt((a-b)^2+4ab sin^2(phi/2)) - (1-ab)]/4).

The two-qubit PPT criterion is necessary and sufficient for separability.
Squaring the nonnegative quantities gives the exact condition for entanglement:

4ab sin^2(phi/2) > (1-a^2)(1-b^2).

## Time-independent criterion for existence of an entanglement window

For constant conditional phase rate omega and Markovian local dephasing,
let phi=omega*t, a=exp(-gamma_A*t), b=exp(-gamma_B*t), with finite
nonnegative rates. For t>0 the criterion reduces to

sin^2(omega*t/2) > sinh(gamma_A*t) sinh(gamma_B*t).

There exists a positive time satisfying this inequality if and only if

omega^2 > 4 gamma_A gamma_B.

Necessity follows from |sin(x)| <= |x| and sinh(x) >= x for x>=0.
Sufficiency follows by dividing by t^2 and taking the limit t -> 0+.
If the strict inequality holds, all sufficiently small positive times work.
The equality case does not generate entanglement. This includes zero rates.

This existence criterion does not guarantee a measurable signal: initial
entanglement may be arbitrarily small. For equal positive rates the bound
is |omega|>2 gamma. For unequal rates the geometric mean controls the
existence of an early entanglement window.

## Validation

A direct 4x4 density-matrix calculation and Hermitian eigensolver were
compared with the closed-form spectrum for 10,000 random samples
(a,b uniform on [0,1], phi uniform on [-2*pi,2*pi], seed 42).
Maximum absolute eigenvalue discrepancy: 1.1934897514720433e-15.
See verify_e01.py (requires NumPy).

## Limitations

This is a fixed-branch, effective, two-qubit model. The derivation assumes
independent path dephasing, constant distances, no other interactions,
and a coherent conditional phase. It does not derive quantum gravity,
quantize spacetime, or establish that a gravitational mediator is quantum.
Nonlocal interactions, classical alternatives, correlated noise, and
experimental readout require separate analysis. A null result need not
rule out quantum gravity. Compare with https://arxiv.org/abs/2611.12229
before asserting any original contribution.
