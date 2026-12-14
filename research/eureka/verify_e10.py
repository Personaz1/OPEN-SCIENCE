"""E10: exact integer certificate for a synthetic two-force experiment.
No experimental observations are encoded. Python standard library only.
"""
from fractions import Fraction as F

S=10**24
N=10000  # x-grid spacing 1/N

def floor(q): return q.numerator//q.denominator
def ceil(q): return -floor(-q)

def step_bounds(t):
    # Alternating exponential series, 0<t<1: odd lower, even upper.
    term=F(1); total=term
    for k in range(1,8):
        term*= -t/k; total+=term
    return floor(S*total),ceil(S*(total+term*(-t/8)))

def verify():
    # H=x^2 exp(-3*x/4)/(1+x/4), g=(1+3*x/4)exp(-x/2)/(1+x/4)
    # certificate H<= y0+y1*g, y0=854/10000, y1=1162/1000.
    y0=F(854,10000); y1=F(1162,1000)
    _,eh_up=step_bounds(F(3,4*N)); eg_lo,_=step_bounds(F(1,2*N))
    hu=S; gl=S
    for j in range(20*N):
        # Enclose H on [j/N,(j+1)/N] from above; g is decreasing.
        gl=gl*eg_lo//S
        h=F(4*(j+1)**2*hu,N*(4*N+j)*S)
        g=F((4*N+3*(j+1))*gl,(4*N+j+1)*S)
        assert h<=y0+y1*g, j
        hu=(hu*eh_up+S-1)//S
    # H<=4*x*exp(-3*x/4), decreasing for x>=20.
    assert F(80*hu,S)<y0
    # Feasible atomic lower bound at x=3.764: weight one in normalized measure.
    # Bound g above and H below by the same directed integer recurrence.
    eh_lo,_=step_bounds(F(3,4*N)); _,eg_up=step_bounds(F(1,2*N))
    j=37640; hl=gu=S
    for _ in range(j):
        hl=hl*eh_lo//S; gu=(gu*eg_up+S-1)//S
    g_upper=F((4*N+3*j)*gu,(4*N+j)*S)
    h_lower=F(4*j*j*hl,N*(4*N+j)*S)
    assert g_upper<=F(3,10),float(g_upper)
    assert h_lower>=F(4337,10000),float(h_lower)
    print('200000 exact interval checks passed; tail certified')
    print('atomic g upper:',float(g_upper),'H lower:',float(h_lower))
    print('certified joint bracket:',float(F(4337,10000)),float(y0+y1*F(3,10)))
if __name__=='__main__':verify()
