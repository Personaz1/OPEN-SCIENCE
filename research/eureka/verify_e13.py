import numpy as np
from scipy.special import spherical_jn
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

def W(z):
    z=np.asarray(z,dtype=float)
    return np.divide(15*spherical_jn(2,z),z*z,out=np.ones_like(z),where=z!=0)

def pair(z):return np.hypot(W(z),W(2*z))

def run():
    rng=np.random.default_rng(20261214)
    err=0.
    for z in rng.uniform(0,100,100):
        q=7.5*quad(lambda r:r*r*(1-r*r)*np.sinc(z*r/np.pi),0,1,epsabs=1e-12)[0]
        err=max(err,abs(q-W(z)))
    assert err<1e-11
    print('quadrature 100 max absolute error',err)
    roots=np.array([brentq(lambda z:spherical_jn(2,z),n*np.pi,(n+1)*np.pi) for n in range(1,201)])
    actual=spherical_jn(2,2*roots); expected=np.sin(roots)**2/4
    print('200 roots max absolute error',np.max(abs(actual-expected)))
    assert np.max(abs(actual-expected))<1e-11
    print('last root z^4 pair',roots[-1]**4*pair(roots[-1]))
    for Z in [10,30,100,300]:
        z=np.linspace(0,Z,100001); v=pair(z); i=np.argmin(v)
        print('sampled band',Z,'minimum',v[i],'inverse gain',1/v[i])
    for n in [10,100,1000]:
        center=n*np.pi
        res=minimize_scalar(lambda z:z**4*pair(z),bounds=(center-5/center,center),method='bounded',options={'xatol':1e-12})
        print('asymptotic n',n,'min z^4 pair',res.fun)
    z=np.arange(0,51)*.7
    truth=rng.normal(size=len(z))+1j*rng.normal(size=len(z))
    w1,w2=W(z),W(2*z); den=w1*w1+w2*w2
    y1,y2=w1*truth,w2*truth
    recovered=(w1*y1+w2*y2)/den
    error=np.max(abs(recovered-truth));print('noiseless Fourier reconstruction',error)
    assert error<1e-12
    noise=1e-7*(rng.normal(size=(2,len(z)))+1j*rng.normal(size=(2,len(z))))
    rec=(w1*(y1+noise[0])+w2*(y2+noise[1]))/den
    actual=np.linalg.norm(rec-truth); upper=np.linalg.norm(noise)/np.sqrt(den.min())
    print('noise norm actual',actual,'upper',upper)
    assert actual<=upper
if __name__=='__main__':run()
