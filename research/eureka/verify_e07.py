"""E07 numerical cross-checks, independent of the analytic inequalities.
Run with Python 3 and NumPy/SciPy. Units SI for illustrative examples.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar

G=6.67430e-11
I=np.eye(3)

def tensor(pos, mass, mu):
    r=np.linalg.norm(pos,axis=1); n=pos/r[:,None]; x=mu*r
    nn=n[:,:,None]*n[:,None,:]
    return np.sum((mass*np.exp(-x)/r**3)[:,None,None]*((x*x+3*x+3)[:,None,None]*nn-(x+1)[:,None,None]*I),axis=0)

def potential(p,pos,mass,mu):
    r=np.linalg.norm(pos-p,axis=1)
    return -np.sum(mass*np.exp(-mu*r)/r)

def fd_tensor(pos,mass,mu,h):
    f=lambda p:potential(p,pos,mass,mu)
    t=np.zeros((3,3)); z=np.zeros(3); f0=f(z)
    for i in range(3):
        t[i,i]=-(f(h*I[i])+f(-h*I[i])-2*f0)/h**2
        for j in range(i):
            a=h*I[i];b=h*I[j]
            t[i,j]=t[j,i]=-(f(a+b)-f(a-b)-f(-a+b)+f(-a-b))/(4*h*h)
    return t

def run():
    rng=np.random.default_rng(20261214); max_fd=0.; max_trace=0.
    for _ in range(200):
        n=20; direction=rng.normal(size=(n,3));direction/=np.linalg.norm(direction,axis=1)[:,None]
        r=rng.uniform(1,5,n); pos=r[:,None]*direction
        mass=rng.uniform(.1,2,n); mu=rng.uniform(0,4); R=1.; M=mass.sum()
        T=tensor(pos,mass,mu); x=mu*R
        trace_exact=mu**2*np.sum(mass*np.exp(-mu*r)/r)
        max_trace=max(max_trace,abs(np.trace(T)-trace_exact)/M)
        assert np.linalg.norm(T,2)<=M*np.exp(-x)*(x*x+2*x+2)/R**3+1e-12
        assert np.trace(T)<=M*mu**2*np.exp(-x)/R+1e-12
        assert np.trace(T)<=4*M/np.e**2/R**3+1e-12
        max_fd=max(max_fd,np.max(np.abs(T-fd_tensor(pos,mass,mu,1e-3)))/M)
    assert max_fd<2e-6 and max_trace<1e-12
    print('200 random source sets: max finite-difference error / M =',max_fd,'max trace error / M =',max_trace)
    pos=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])/np.sqrt(3)
    mass=np.ones(4)/4
    assert np.max(np.abs(tensor(pos,mass,0)))<1e-15
    assert np.max(np.abs(tensor(pos,mass,2)-I*4/(3*np.e**2)))<1e-15
    opt=minimize_scalar(lambda x:-x*x*np.exp(-x),bounds=(0,10),method='bounded')
    assert abs(opt.x-2)<1e-5
    print('tetrahedral trace optimum x =',opt.x,'T eigenvalue =',4/(3*np.e**2))
    for _ in range(100):
        R=rng.uniform(.1,2); B=R+rng.uniform(.1,2); mu=rng.uniform(.1,5); rho=rng.uniform(1,10)
        M=4*np.pi*rho*(B**3-R**3)/3
        q=4*np.pi*rho*mu**2*quad(lambda r:r*np.exp(-mu*r),R,B)[0]
        formula=4*np.pi*rho*((1+mu*R)*np.exp(-mu*R)-(1+mu*B)*np.exp(-mu*B))
        assert abs(q-formula)<1e-10*max(1,q)
        assert q<=M*mu**2*np.exp(-mu*R)/R+1e-10
        assert q<=4*np.pi*rho*(1+mu*R)*np.exp(-mu*R)+1e-10
    print('100 finite-density shell integrals passed')
    tau=4*G*1000/(3*np.e**2)
    earth=2*9.81/6.371e6
    print('1 tonne, R=1 m, lambda=.5 m, alphaY=1 or .001:',tau,tau*.001)
    print('Earth radial tide:',earth,'required ideal M for alphaY=.001:',earth*1000/(tau*.001))
    print('rho=19300, alphaY=.001, R/lambda=2, unlimited mass density upper bound:',4*np.pi*G*.001*19300/np.e**2)

if __name__=='__main__':run()
