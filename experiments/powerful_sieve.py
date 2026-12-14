"""Exact modular exclusion certificates for 2**n + 1 (no ABC needed)."""
import argparse
import json
from math import isqrt


def primes(limit):
    s = bytearray(b'\x01') * (limit + 1)
    s[:2] = b'\x00\x00'
    for p in range(2, isqrt(limit) + 1):
        if s[p]:
            s[p*p:limit+1:p] = b'\x00' * ((limit-p*p)//p+1)
    return [p for p in range(3, limit+1) if s[p]]


def half_order(p, nmax):
    m = p-1
    order = m
    q = 2
    while q*q <= m:
        if m % q == 0:
            while m % q == 0:
                m //= q
            while order % q == 0 and pow(2,order//q,p) == 1:
                order //= q
        q = 3 if q == 2 else q+2
    if m > 1:
        while order % m == 0 and pow(2,order//m,p) == 1:
            order //= m
    if order % 2 == 0 and order//2 <= nmax:
        return order//2
    return None


def sieve(nmax, pmax):
    witness = [0] * (nmax+1)
    for p in primes(pmax):
        h = half_order(p, nmax)
        if h is None or pow(2,h,p*p) == p*p-1:
            continue
        for n in range(h,nmax+1,2*h):
            if not witness[n] and (n//h) % p:
                witness[n] = p
    return witness


def verify(witness):
    # Independent arithmetic check of every exclusion and witness primality.
    checked = set()
    for n,p in enumerate(witness):
        if not p:
            continue
        if p not in checked:
            if p < 2 or any(p % d == 0 for d in range(2,isqrt(p)+1)):
                raise ValueError(f'not prime: {p}')
            checked.add(p)
        if pow(2,n,p) != p-1 or pow(2,n,p*p) == p*p-1:
            raise ValueError(f'invalid witness: {n}, {p}')
    return len(checked)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--nmax',type=int,default=10000)
    ap.add_argument('--pmax',type=int,default=20000)
    args=ap.parse_args()
    if args.nmax<1 or args.pmax<3:
        ap.error('nmax >= 1 and pmax >= 3 required')
    w=sieve(args.nmax,args.pmax)
    count=verify(w)
    remaining=[n for n in range(1,len(w)) if not w[n]]
    print(json.dumps({'nmax':args.nmax,'pmax':args.pmax,'excluded':args.nmax-len(remaining),'distinct_witness_primes':count,'unresolved':remaining},indent=2))


if __name__=='__main__':
    main()
