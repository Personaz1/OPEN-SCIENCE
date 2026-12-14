"""Independent checks of the exact polar-areal lapse identity.
Requires numpy, scipy. No evolution or collapse verdict.
"""
import numpy as np
from scipy.integrate import solve_ivp, quad
from math import log, exp


def check(L, k, j):
    # k=r*P, j=r*Q. Start at a flat interior; vacuum beyond x=L.
    def rhs(x, z):
        u, H = z
        return [(1-u)*(k(x)**2+j(x)**2)/2-u, u/(1-u)]
    z=solve_ivp(rhs, [0,L], [0,0], rtol=2e-11, atol=2e-13, max_step=L/150).y[:,-1]
    u,H=z
    # Integrate beta'/beta from exterior Schwarzschild boundary to center.
    log_lapse=np.log1p(-u)-H
    energy=quad(lambda x:(k(x)**2+j(x)**2)/2,0,L,epsabs=1e-11)[0]
    delta=quad(k,0,L,epsabs=1e-11)[0]
    assert abs(log_lapse+energy)<2e-7
    assert log_lapse <= -delta**2/(2*L)+2e-7
    return exp(log_lapse),abs(log_lapse+energy),u

if __name__=='__main__':
    rng=np.random.default_rng(20261214)
    errors=[]
    for _ in range(40):
        L=rng.uniform(.25,2); a,b,c,d=rng.uniform(-2,2,4)
        k=lambda x:a*np.sin(np.pi*x/L)+b*np.sin(2*np.pi*x/L)
        j=lambda x:c*np.sin(np.pi*x/L)+d*np.sin(3*np.pi*x/L)
        errors.append(check(L,k,j)[1])
    print('random profiles',len(errors),'max log-lapse error',max(errors))
    L=log(2); delta=log(1000)/2
    for name,k in [('constant',lambda x:delta/L),('polynomial',lambda x:30*delta/L*(x/L)**2*(1-x/L)**2)]:
        lapse,err,u=check(L,k,lambda x:0)
        print(name,'Einstein lapse',lapse,'Jordan lapse',lapse*10**(-1.5),'outer compactness',u,'log error',err)
    print('analytic upper Einstein',exp(-delta**2/(2*L)))
    print('analytic upper Jordan',exp(-delta**2/(2*L))*10**(-1.5))

# Independent finite-time check of the local acceleration on a plateau.
# Constrained RK4, midpoint mass update, trapezoidal lapse.
def geom(r,P,Q):
    h=r[1]; mid=(r[1:]+r[:-1])/2
    S=((P[1:]+P[:-1])/2)**2+((Q[1:]+Q[:-1])/2)**2
    z=-mid*S*h/2; fac=np.exp(z); src=-mid/2*np.expm1(z)
    m=np.zeros_like(r)
    for i in range(len(mid)):m[i+1]=fac[i]*m[i]+src[i]
    u=np.zeros_like(r); u[1:]=2*m[1:]/r[1:]
    g=np.zeros_like(r);g[1:]=u[1:]/(r[1:]*(1-u[1:]))
    b=np.empty_like(r); b[-1]=np.log1p(-u[-1]);b[:-1]=b[-1]-np.cumsum((h/2*(g[1:]+g[:-1]))[::-1])[::-1]
    return u,np.exp(b)

def acceleration(U,n):
    r=np.linspace(0,5,n+1);h=r[1]; x=np.log(np.maximum(r,1e-30)); k=np.zeros_like(r)
    sel=(x>0)&(x<.4);s=x[sel]/.4
    u=U*s*s*(3-2*s); ux=U*6*s*(1-s)/.4
    k[sel]=np.sqrt(2*(ux+u)/(1-u))
    k0=np.sqrt(2*U/(1-U));k[(x>=.4)&(x<=.9)]=k0
    sel=(x>.9)&(x<1.2);s=(x[sel]-.9)/.3;k[sel]=k0*(1-s*s*(3-2*s))
    P=np.zeros_like(r); P[1:]=k[1:]/r[1:];Q=np.zeros_like(P)
    i=np.argmin(abs(r-np.exp(.65)));u,b=geom(r,P,Q)
    pred=2*U/r[i]**2 # proper time acceleration, not coordinate acceleration
    def rhs(P,Q):
        _,beta=geom(r,P,Q); p=np.zeros_like(P);q=np.zeros_like(Q)
        p[1:-1]=(beta[2:]*Q[2:]-beta[:-2]*Q[:-2])/(2*h)
        flux=r*r*beta*P;q[1:-1]=(flux[2:]-flux[:-2])/(2*h*r[1:-1]**2)
        q[0]=3*beta[1]*P[1]/h
        return p,q
    dt=.002;steps=int(np.ceil(dt/(.2*h)));d=dt/steps
    for _ in range(steps):
        p1,q1=rhs(P,Q);p2,q2=rhs(P+d*p1/2,Q+d*q1/2);p3,q3=rhs(P+d*p2/2,Q+d*q2/2);p4,q4=rhs(P+d*p3,Q+d*q3)
        P+=d*(p1+2*p2+2*p3+p4)/6;Q+=d*(q1+2*q2+2*q3+q4)/6
    ut,_=geom(r,P,Q)
    actual=2*(ut[i]-u[i])/(dt*dt*b[i]**2/(1-u[i]))
    err=abs(actual/pred-1)
    print('plateau',U,n,'u_initial',u[i],'pred',pred,'actual',actual,'relative error',err)
    return err

if __name__=='__main__':
    for U in [.2,.5,.75]:
        for n in [2000,8000]:
            error=acceleration(U,n)
            assert error<.015
