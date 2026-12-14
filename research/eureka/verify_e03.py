"""Standard-library checks of E03, not formal verification."""
import math
import unittest

def bound_rhs(u,L):
    return 2*L*(-math.log1p(-u)+L*u/(1-u))

def lower_bound(delta,L):
    lo,hi=0.,1.
    for _ in range(60):
        m=(lo+hi)/2
        if m==lo or m==hi:
            break
        if bound_rhs(m,L)<delta*delta:
            lo=m
        else:
            hi=m
    return lo

def log_profile(delta,L):
    a=(delta/L)**2/2
    return a/(1+a)*(-math.expm1(-(1+a)*L))

def integrate(k,L,n):
    # RK4 independent of analytic constant-k solution.
    h=L/n
    u=0.
    peak=0.
    def f(x,y):
        return k(x)**2*(1-y)/2-y
    for i in range(n):
        x=i*h
        a=f(x,u); b=f(x+h/2,u+h*a/2)
        c=f(x+h/2,u+h*b/2); d=f(x+h,u+h*c)
        u+=h*(a+2*b+2*c+d)/6
        peak=max(peak,u)
        if not 0<=u<1:
            raise ValueError("integrator left admissible range")
    return u,peak

class Checks(unittest.TestCase):
    def test_constant(self):
        L=math.log(2)
        delta=math.log(1000)/2
        exact=log_profile(delta,L)
        self.assertAlmostEqual(exact,0.9253696417211373,places=13)
        self.assertAlmostEqual(integrate(lambda x:delta/L,L,2000)[0],exact,places=10)
        self.assertAlmostEqual(lower_bound(delta,L),.9008038377587424,places=13)
    def test_profiles(self):
        for L in (.4,math.log(2),2.):
            for delta in (.1,1.,3.45):
                # Smooth first derivative matching constant exterior/interior.
                f=lambda x: delta/L*30*(x/L)**2*(1-x/L)**2
                _,peak=integrate(f,L,8000)
                self.assertGreaterEqual(peak+1e-8,lower_bound(delta,L))
    def test_zero(self):
        self.assertEqual(log_profile(0,1),0)
        self.assertEqual(integrate(lambda x:0,1,100),(0,0))

if __name__=="__main__":
    unittest.main()
