"""EUREKA: polar-areal Einstein-massless-scalar evolution, G=c=1, psi=sqrt(8pi)*phi.
Requires numpy, numba. Finite-time tests only; does not cross a horizon.
"""
import numpy as np
from numba import njit

@njit
def geometry(P,Q,h):
    n=len(P); m=np.zeros(n); u=np.zeros(n); b=np.zeros(n)
    for i in range(1,n):
        r=(i-.5)*h
        S=((P[i]+P[i-1])*.5)**2+((Q[i]+Q[i-1])*.5)**2
        # Integrate linear mass ODE with frozen midpoint coefficients.
        z=-r*S*h/2
        m[i]=m[i-1]*np.exp(z)-r/2*np.expm1(z)
        u[i]=2*m[i]/(i*h)
        if u[i]>=1: raise ValueError('polar gauge limit')
    # beta=alpha/a; (ln beta)'=u/[r(1-u)]; exterior Schwarzschild normalization.
    b[-1]=np.log1p(-u[-1])
    for i in range(n-2,-1,-1):
        left=0. if i==0 else u[i]/(i*h*(1-u[i]))
        right=u[i+1]/((i+1)*h*(1-u[i+1]))
        b[i]=b[i+1]-h*(left+right)/2
    return u,np.exp(b),m[-1]

@njit
def rhs(P,Q,h):
    u,b,M=geometry(P,Q,h)
    n=len(P); dP=np.zeros(n); dQ=np.zeros(n)
    for i in range(1,n-1):
        dP[i]=(b[i+1]*Q[i+1]-b[i-1]*Q[i-1])/(2*h)
        dQ[i]=((i+1)**2*b[i+1]*P[i+1]-(i-1)**2*b[i-1]*P[i-1])/(2*h*i*i)
    dQ[0]=3*b[1]*P[1]/h
    return dP,dQ

@njit
def evolve(P,Q,h,T):
    steps=int(np.ceil(T/(.2*h))); dt=T/steps
    for _ in range(steps):
        p1,q1=rhs(P,Q,h)
        p2,q2=rhs(P+dt/2*p1,Q+dt/2*q1,h)
        p3,q3=rhs(P+dt/2*p2,Q+dt/2*q2,h)
        p4,q4=rhs(P+dt*p3,Q+dt*q3,h)
        P=P+dt/6*(p1+2*p2+2*p3+p4)
        Q=Q+dt/6*(q1+2*q2+2*q3+q4)
    return P,Q

def run(n,T,kind):
    r=np.linspace(0,8,n+1); h=r[1]
    if kind=='weak':
        eps=1e-5; P=-2*eps*r*np.exp(-r*r)
    else:
        P=np.zeros_like(r); sel=(r>1)&(r<2); L=np.log(2); z=np.log(r[sel])/L
        P[sel]=np.log(1000)/2/L*30*z*z*(1-z)**2/r[sel]
    Q=np.zeros_like(P)
    u0,b0,M0=geometry(P,Q,h)
    P,Q=evolve(P,Q,h,T); u,b,M=geometry(P,Q,h)
    result={'n':n,'t':T,'u0':float(max(u0)),'u':float(max(u)), 'rpeak':float(r[np.argmax(u)]),'mass_rel':float((M-M0)/M0),'beta0':float(b[0])}
    if kind=='weak':
        # w=r*psi is an odd 1D wave with zero initial velocity.
        def w(x):return eps*x*np.exp(-x*x)
        def dw(x):return eps*(1-2*x*x)*np.exp(-x*x)
        rr=r[1:]; exact=(dw(rr-T)+dw(rr+T))/(2*rr)-(w(rr-T)+w(rr+T))/(2*rr**2)
        result['rel_L2']=float(np.linalg.norm((P[1:]-exact)*rr)/np.linalg.norm(exact*rr))
    return result,r,P,Q,u

if __name__=='__main__':
    for kind,T in [('weak',.5),('strong',1.),('strong',3.)]:
        previous=None
        for n in [400,800,1600,3200]:
            result,r,P,Q,u=run(n,T,kind)
            if previous is not None:
                result['u_L2_difference']=float(np.linalg.norm(u[::2]-previous)/np.sqrt(len(previous)))
            previous=u
            print(kind,result,flush=True)
