# 001 — A conditional bound for powerful successors

**Status:** Conditional derivation; not a claim of novelty or a machine-checked proof.

Let rad(m) be the product of the distinct primes dividing a positive integer m. An integer x is powerful if every prime dividing x occurs to exponent at least two.

Assume the classical ABC conjecture with epsilon = 1/2: for coprime positive integers a, b with a+b=c, there is a uniform constant C>0 such that c <= C rad(abc)^(3/2).

Take a=1, b=N, c=N+1=x. Since x is powerful, rad(x) <= sqrt(x). Since gcd(N,x)=1,

x <= C rad(N)^(3/2) rad(x)^(3/2)
  <= C rad(N)^(3/2) x^(3/4).

Dividing by x^(3/4) and raising to the fourth power gives

x <= C^4 rad(N)^6.

In particular, for N=2^n with n>=1, x <= 64 C^4. Thus ABC implies there are only finitely many positive n for which 2^n+1 is powerful.

The same argument gives a uniform bound when the prime support of N is contained in a fixed finite set.

This is conditional on ABC and does not compute C or enumerate solutions. The derivation is elementary; novelty is not asserted. A potential related problem is https://www.erdosproblems.com/936 ; verify its exact current formulation and the existing literature before making any submission.

Next: check prior work, establish the exact formal statement, and seek independent verification.
