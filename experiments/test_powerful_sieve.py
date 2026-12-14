import unittest
from powerful_sieve import primes, sieve, verify

class SieveTests(unittest.TestCase):
    def test_against_direct_modular_search(self):
        nmax, pmax = 200, 300
        ps = primes(pmax)
        w = sieve(nmax, pmax)
        verify(w)
        for n in range(1, nmax+1):
            direct = [p for p in ps if pow(2,n,p)==p-1 and pow(2,n,p*p)!=p*p-1]
            self.assertEqual(w[n], min(direct, default=0), n)
        self.assertEqual(w[3], 0) # 2^3+1=9 is powerful

    def test_invalid_certificates(self):
        with self.assertRaises(ValueError):
            verify([0, 9])
        with self.assertRaises(ValueError):
            verify([0, 5])

if __name__=='__main__':
    unittest.main()
