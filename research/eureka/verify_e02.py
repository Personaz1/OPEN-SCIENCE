"""E02 numerical checks; standard library only."""
import math
import unittest

G=6.67430e-11
C=299792458.

def energy_bound(r,b,q,alpha):
    if not (0<r<b and q>0 and alpha!=0):
        raise ValueError("invalid shell or coupling")
    return C**4/G*math.log(q)**2/(16*alpha**2)*r*b/(b-r)

def radial_integral(r,b,delta,n=20000):
    h=(b-r)/n
    return sum(h*(delta/(1/r-1/b))**2/(r+(i+.5)*h)**2
               for i in range(n))

class Checks(unittest.TestCase):
    def test_harmonic_saturates(self):
        for r,b,delta in [(1,2,1),(100,200,-3),(2,20,7)]:
            exact=delta**2*r*b/(b-r)
            self.assertAlmostEqual(radial_integral(r,b,delta)/exact,1,places=7)
    def test_example(self):
        e=energy_bound(100,200,.001,1)
        self.assertAlmostEqual(e/7.218733150980791e46,1,places=12)
        self.assertAlmostEqual(2*G*e/(C**4*200),5.964635374288196,places=12)
    def test_scaling(self):
        e=energy_bound(1,2,.1,1)
        self.assertAlmostEqual(energy_bound(2,4,.1,1)/e,2)
        self.assertAlmostEqual(energy_bound(1,2,.1,2)/e,.25)
        self.assertEqual(energy_bound(1,2,1,1),0)

if __name__=="__main__":
    unittest.main()
