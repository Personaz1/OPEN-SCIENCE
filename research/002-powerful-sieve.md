# 002 — Exact finite-range exclusions for Erdős 936 (+ variant)

**Status:** elementary proof of sieve correctness and computational results;
not a new theorem or a solution of the infinite problem.

Let p be an odd prime. If 2^n = -1 mod p but 2^n != -1 mod p^2,
then p divides 2^n+1 exactly once, so 2^n+1 is not powerful.

To enumerate certificates efficiently, let d be the multiplicative order
of 2 modulo p. When d is even, h=d/2 is the least positive exponent
giving -1 modulo p. All such exponents are n=h*t for odd t.
For odd t, the lifting-the-exponent lemma gives
v_p(2^(h*t)+1) = v_p(2^h+1) + v_p(t).
Consequently, when v_p(2^h+1)=1 and p does not divide t, n is excluded.
When d is odd there is no such exponent.

The implementation verifies every certificate independently by checking
primality and the two modular congruences, not by trusting the order calculation.

## Reproduction

Run from the repository root:

    python3 -m unittest discover -s experiments
    python3 experiments/powerful_sieve.py --nmax 100000 --pmax 1000000

Cloud Python results (exact integer arithmetic):

| n range | prime limit | excluded | unresolved | distinct witness primes |
|---|---:|---:|---:|---:|
| 1–10,000 | 20,000 | 9,411 | 589 | 217 |
| 1–100,000 | 1,000,000 | 97,489 | 2,511 | 1,908 |

Unresolved includes n=3, a genuine positive example (9).
Remaining cases are not claimed to be powerful. Larger prime witnesses,
algebraic arguments or factorization are needed. No completeness or novelty
claim is made. The independent arithmetic check is not independent human
review or Lean formalization.

Prior work: https://www.erdosproblemaday.com/report/936 ; see also
https://www.erdosproblems.com/936 and the source intake.
Next: compare coverage to existing computational records and use factorization
of cyclotomic factors to reduce remaining cases.
