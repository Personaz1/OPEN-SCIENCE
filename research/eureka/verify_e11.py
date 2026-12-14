"""E11: differential point-force bound; synthetic spectra, published summary check."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.stats import chi2

def L(x,a):
    # K_a/K_1 - 1; series-safe via expm1, with small-x expansion.
    x=np.asarray(x); d=1-a
    t=d*x; small=np.abs(x)<1e-4
    direct=np.expm1(t)-d*x*np.exp(t)/(1+x)
    series=(1-a*a)*x*x/2+(a**3/3-1/3)*x**3
    return np.where(small,series,direct)

def H(x):return x*x/(1+x)

def bound(eps,a):
    if eps==0:return 0.
    hi=1.
    while L(hi,a)<eps:hi*=2
    return H(brentq(lambda x:float(L(x,a))-eps,0,hi,xtol=1e-14))

def run():
    print('published rounded chi-square p',chi2.sf(275.,285))
    rng=np.random.default_rng(20261214); max_ratio=0.; cases=0
    for a in [.05,.25,.5,.75,.9,.99]:
        for _ in range(1000):
            x=rng.uniform(0,20,40); x[0]=0
            p=rng.dirichlet(np.ones(40)*.3)
            eps=p@L(x,a); val=p@H(x); upper=bound(eps,a)
            assert val<=upper*(1+1e-10)
            assert upper<=2*eps/(1-a*a)*(1+1e-10)
            max_ratio=max(max_ratio,val/upper); cases+=1
        # Sequence with positive Newtonian atom tending to zero.
        for eps in [1e-4,.01,.1,1.]:
            p0=1e-8; actual=(1-p0)*bound(eps/(1-p0),a)
            assert abs(actual/bound(eps,a)-1)<1e-7
    print('spectra',cases,'max ratio',max_ratio,'near-extremizers',24)
    for e in [1e-4,.01,.1,1.]:
        b=bound(e,.5); print('a=.5',e,b,2*e/.75,1-b/(2*e/.75))
    # independently integrate the identity K_a-K_1 = x^2 integral_a^1 s exp(-s*x) ds
    err=0.
    for _ in range(100):
        a=rng.uniform(.01,.99);x=rng.uniform(.01,20)
        q=x*x*quad(lambda s:s*np.exp((1-s)*x),a,1,epsabs=1e-10)[0]/(1+x)
        err=max(err,abs(float(L(x,a))/q-1))
    assert err<1e-10
    print('100 quadrature relative error',err)
if __name__=='__main__':run()
